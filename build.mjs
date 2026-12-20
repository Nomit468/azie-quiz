import fs from 'fs';
import {geoMiller} from 'd3-geo-projection';
const rd=f=>JSON.parse(fs.readFileSync('data/'+f,'utf8'));
const C=rd('ne_50m_admin_0_countries.geojson'), RIV=rd('ne_50m_rivers.geojson'), MAR=rd('ne_50m_marine.geojson');
const LON0=24,LON1=153,LAT0=-11.5,LAT1=79.5,W=760;
const proj=geoMiller().rotate([-90,0]).scale(1).translate([0,0]);
const [ax,ay]=proj([LON0,LAT1]),[bx,by]=proj([LON1,LAT0]);
const s=W/(bx-ax); const H=Math.round((by-ay)*s);
const P=([lon,lat])=>{const [x,y]=proj([lon,lat]);return [(x-ax)*s,(y-ay)*s]};
const r1=v=>Math.round(v*10)/10;
function dp(pts,tol){ if(pts.length<4)return pts;
  const f=pts[0],l=pts[pts.length-1]; if(f[0]===l[0]&&f[1]===l[1]){let mi=1,md=-1;for(let i=1;i<pts.length-1;i++){const d=Math.hypot(pts[i][0]-f[0],pts[i][1]-f[1]);if(d>md){md=d;mi=i}} return [...dp(pts.slice(0,mi+1),tol).slice(0,-1),...dp(pts.slice(mi),tol)];} const keep=new Uint8Array(pts.length);keep[0]=keep[pts.length-1]=1;
  const st=[[0,pts.length-1]]; while(st.length){const [a,b]=st.pop();let md=0,mi=-1;const [x1,y1]=pts[a],[x2,y2]=pts[b];const dx=x2-x1,dy=y2-y1,L=Math.hypot(dx,dy)||1;
   for(let i=a+1;i<b;i++){const d=Math.abs(dy*pts[i][0]-dx*pts[i][1]+x2*y1-y2*x1)/L;if(d>md){md=d;mi=i}}
   if(md>tol){keep[mi]=1;st.push([a,mi],[mi,b])}}
  return pts.filter((_,i)=>keep[i]);}
const area=p=>{let a=0;for(let i=0,j=p.length-1;i<p.length;j=i++)a+=(p[j][0]+p[i][0])*(p[j][1]-p[i][1]);return Math.abs(a/2)};
const inView=p=>p.some(([x,y])=>x>-40&&x<W+40&&y>-40&&y<H+40);
function ringPath(ring,{tol=.35,minA=1.2}={}){ if(ring.some(([lon])=>lon<-20))return ''; let p=ring.map(P); if(!inView(p))return ''; if(area(p)<minA)return '';
  p=dp(p,tol).map(([x,y])=>[r1(x),r1(y)]); const o=[];for(const q of p){const l=o[o.length-1];if(!l||l[0]!==q[0]||l[1]!==q[1])o.push(q)} if(o.length<3)return '';
  return 'M'+o.map(q=>q.join(',')).join('L')+'Z';}
const polys=g=>g.type==='Polygon'?[g.coordinates]:g.type==='MultiPolygon'?g.coordinates:[];
function geomPath(g,opt){return polys(g).map(pl=>pl.map(r=>ringPath(r,opt)).join('')).join('')}
function linePath(g,tol=.3){const ls=g.type==='LineString'?[g.coordinates]:g.coordinates;return ls.map(l=>{let p=dp(l.map(P),tol).map(([x,y])=>[r1(x),r1(y)]);return 'M'+p.map(q=>q.join(',')).join('L')}).join('')}
const iso=f=>f.properties.ADM0_A3||f.properties.ISO_A3;
let land='',ctx='';const byIso={};const countries={};
const cent=pts=>{let A=0,x=0,y=0;for(let i=0,j=pts.length-1;i<pts.length;j=i++){const c=pts[j][0]*pts[i][1]-pts[i][0]*pts[j][1];A+=c;x+=(pts[j][0]+pts[i][0])*c;y+=(pts[j][1]+pts[i][1])*c}return [r1(x/(3*A)),r1(y/(3*A))]};
for(const f of C.features){const a=iso(f);byIso[a]=f;const asian=f.properties.CONTINENT==='Asia'||a==='RUS'||a==='EGY';
  const d=geomPath(f.geometry,a==='SGP'?{tol:.1,minA:0}:undefined); if(!d)continue;
  if(!asian){ctx+=d;continue}
  land+=d;
  // label op het zwaartepunt van het grootste deel (binnen beeld)
  let best=null,ba=0,all=[];for(const pl of polys(f.geometry)){if(pl[0].some(([lon])=>lon<-20))continue;const pp=pl[0].map(P);all.push(...pp);const ar=area(pp);if(ar>ba){ba=ar;best=pp}}
  const xs=all.map(p=>p[0]),ys=all.map(p=>p[1]);
  countries[a]={d,c:best?cent(best):[0,0],b:[Math.min(...xs),Math.min(...ys),Math.max(...xs),Math.max(...ys)].map(r1),name:f.properties.NAME_NL||f.properties.NAME};}
const ME=['SAU','YEM','OMN','ARE','QAT','BHR','KWT','IRQ','IRN','SYR','JOR','ISR','PSX','PSE','LBN','TUR'];
const me=ME.filter(a=>byIso[a]).map(a=>geomPath(byIso[a].geometry)).join('');
console.error('ME found',ME.filter(a=>byIso[a]).length);
const rus=geomPath(byIso.RUS.geometry);
const chnmng=geomPath(byIso.CHN.geometry)+geomPath(byIso.MNG.geometry);
const chn=geomPath(byIso.CHN.geometry);
// Indonesia islands
const cen=r=>{let x=0,y=0;for(const [a,b] of r){x+=a;y+=b}return [x/r.length,y/r.length]};
let java='',mol='';const molPts=[];
for(const pl of polys(byIso.IDN.geometry)){const [lo,la]=cen(pl[0]);const n=pl[0].length;
  if(lo>105&&lo<115&&la<-5.5&&la>-9&&n>40)java+=pl.map(r=>ringPath(r,{tol:.25,minA:.3})).join('');
  if(lo>124.7&&lo<135&&la>-8.6&&la<3&&!(lo<127.5&&la<-8.3)){const d=pl.map(r=>ringPath(r,{tol:.25,minA:.15})).join('');if(d){mol+=d;molPts.push(...pl[0].map(P))}}}
const mb=[Math.min(...molPts.map(p=>p[0])),Math.min(...molPts.map(p=>p[1])),Math.max(...molPts.map(p=>p[0])),Math.max(...molPts.map(p=>p[1]))].map(r1);
// rivers
const riv=names=>RIV.features.filter(f=>names.includes(f.properties.name)).map(f=>linePath(f.geometry)).join('');
const ganges=riv(['Ganges']), yangtze=riv(['Jinsha','Yangtze','Chang Jiang']);
const marine=n=>{const f=MAR.features.find(f=>f.properties.name===n);return geomPath(f.geometry,{tol:.3,minA:0})};
const hand=pts=>'M'+pts.map(P).map(([x,y])=>r1(x)+','+r1(y)).join('L')+'Z';
const PL={a:[35.22,31.78],b:[32.86,39.93],c:[39.83,21.42],d:[44.36,33.31],e:[51.39,35.69],f:[72.88,19.08],g:[76.7,29.35],h:[77.45,28.3],i:[88.36,22.57],j:[100.5,13.75],k:[106.85,-6.2],l:[114.17,22.32],m:[121.47,31.23],n:[116.4,39.9],o:[126.98,37.57],p:[139.69,35.69]};
const out={W,H,
 countries,places:Object.fromEntries(Object.entries(PL).map(([k,v])=>[k,P(v).map(r1)])),ctx,
 me,rus,chnmng,chn,
 siberiaX:r1(P([60,60])[0]),
 gobi:hand([[94,42.4],[97,45.4],[103,45.6],[108,45.8],[113,45.6],[117.5,44.6],[117.5,42.4],[112,41.6],[107,40.6],[103,39.6],[99,40.6],[96,41.2]]),
 tibet:hand([[78.1,32.4],[79.3,35.9],[86,36.4],[90.5,36.2],[91.8,35.1],[94.2,34.2],[97.2,33.7],[99.3,33.1],[98.9,31.3],[98.8,29.4],[98.4,27.9],[96,26.5],[88,25.8],[82,27.2],[78.4,29.6],[77.3,31.5]]),
 himalaya:[[74.6,35.2],[76.2,34.2],[77.6,32.8],[79,31.2],[80.6,30.2],[82.4,29.4],[84.2,28.6],[86,28],[87.8,27.8],[89.6,27.9],[91.5,27.9],[93.4,28.2],[95,29.2]].map(P).map(p=>p.map(r1)),
 java,mol,molBox:mb,
 ganges,yangtze,
 red:marine('Red Sea'),pers:marine('Persian Gulf'),casp:marine('Caspian Sea'),
 ind:hand([[36,-14],[36,11.2],[51.5,11.6],[57,17],[61,22.5],[67,24.3],[72.5,21],[76.5,8],[80.5,11],[80.5,16],[87,21.8],[92,21.8],[94,16],[97.8,9],[100.5,4],[104.5,-1],[106,-6],[116,-9],[125,-11],[130,-14]]),
 pac:hand([[127.2,2],[127.2,12],[123,20],[122.3,25],[129,30],[135,33],[140,35],[142,40],[145,44],[155,48],[170,52],[170,2]]),
 suez:P([32.35,30.4]).map(r1),
 lbl:Object.fromEntries(Object.entries({A:[44.5,21],B:[105,64],C:[104,43.3],D:[87,32.3],E:[84,27.2],F:[110.5,-4.6],G:[133,-0.5],H:[32.35,30.4],I:[38.6,20.5],J:[51.5,27.3],K:[51,41.5],L:[83.5,24.2],M:[113,28.2],N:[75,-4],O:[142,24]}).map(([k,v])=>[k,P(v).map(r1)]))
};
fs.writeFileSync('map.json',JSON.stringify(out));
console.error('W',W,'H',H,'bytes',JSON.stringify(out).length,'land',land.length,'ctx',ctx.length,'java',java.length,'mol',mol.length,mb,'g',ganges.length,'y',yangtze.length);
