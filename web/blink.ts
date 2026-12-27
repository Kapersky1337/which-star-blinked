type Code = "A" | "C" | "D";
type Square = {dx:number;dy:number;pixels:string};
type Visit = {id:string;url:string;date:string;day:string;band:string;zp:number;psf:number;stars:Record<Code,Square>};
type Cut = {sky:number; data:number[]; flux:number[]};
const el = (id:string) => document.getElementById(id)!;
const data = JSON.parse(el("data").textContent!) as Visit[][];
const all:Code[]=["A","C","D"];

const order:Code[][]=[["D","C","A"],["C","A","D"],["A","D","C"],["C","D","A"],["D","A","C"]];
const idx=[1,2,3,4,0];
const median=(a:number[])=>{const s=[...a].sort((x,y)=>x-y); return .5*(s[s.length>>1]+s[(s.length-1)>>1]);};
function measure(q:Square):Cut{
 const bytes=Uint8Array.from(atob(q.pixels),c=>c.charCodeAt(0));
 const dv=new DataView(bytes.buffer);
 const grid=Array.from({length:729},(_,i)=>dv.getFloat32(i*4,true));
 const sky=median(grid.filter((_,i)=>{const d=(i%27-13-q.dx)**2+(Math.floor(i/27)-13-q.dy)**2;return d>=64&&d<144;}));
 const values=grid.map(z=>z-sky);
 const flux=[0,0,0,0];
 for(let y=-6;y<=6;y++)for(let x=-6;x<=6;x++){
   const v=values[(y+13)*27+x+13]/256;
   const parts=[0,0,0,0];
   for(let j=0;j<16;j++)for(let k=0;k<16;k++){
    const d=(x-q.dx+(j-7.5)/16)**2+(y-q.dy+(k-7.5)/16)**2;
    if(d<9)parts[0]++; if(d<16)parts[1]++; if(d<25)parts[2]++; if(d<36)parts[3]++;
   }
   for(let u=0;u<4;u++)flux[u]+=parts[u]*v;
 }
 return {sky,data:values,flux};
}
const cache=new Map<Square,Cut>();
for(const g of data)for(const v of g)for(const s of all)cache.set(v.stars[s],measure(v.stars[s]));
let group=1, rad=4, visit=2, choice:Code|null=null;
const F=(v:Visit,s:Code)=>cache.get(v.stars[s])!.flux[rad-3];
function loss(g:Visit[]):number{
 const z=g.map(v=>Math.log(F(v,"A")/Math.sqrt(F(v,"C")*F(v,"D"))));
 return 100*(1-Math.exp(z[2]-median(z.filter((_,i)=>i!==2))));
}
function heights(g:Visit[],s:Code):number[]{
 const a=g.map(v=>F(v,s)*10**(.4*(26-v.zp)));
 const mid=median(a.filter((_,i)=>i!==2));
 return a.map(v=>100*v/mid);
}
function graph(a:number[]){
 const X=(i:number)=>16+i*38;
 const Y=(v:number)=>8+(140-v)*.55;
 const points=a.map((v,i)=>X(i)+","+Y(v)).join(" ");
 return `<svg viewBox="0 0 184 72" class="w-full" aria-hidden="true"><line x1="5" x2="179" y1="${Y(100)}" y2="${Y(100)}" stroke="#657188" stroke-dasharray="4 5"/><polyline points="${points}" stroke="#a4b5ce" stroke-width="2" fill="none" stroke-linejoin="round"/>${a.map((v,i)=>`<circle cx="${X(i)}" cy="${Y(v)}" r="${i===2?5:3.3}" fill="${i===2?'#d5f59e':'#e4e8f4'}"/>`).join("")}<circle cx="${X(visit)}" cy="${Y(a[visit])}" r="8" stroke="#d5f59e" fill="none"/></svg>`;
}
function paint(canvas:HTMLCanvasElement,q:Square){
 const g=canvas.getContext('2d')!;
 const z=cache.get(q)!.data;
 for(let j=0;j<17;j++)for(let i=0;i<17;i++){
  const b=Math.sqrt(Math.min(1,Math.max(0,z[(21-j)*27+i+5])/2000));
  const c=(x:number,n:number)=>Math.round(x+(255-x)*Math.min(1,b*n));
  g.fillStyle='rgb('+c(10,1.07)+','+c(14,1.15)+','+c(22,1.34)+')';
  g.fillRect(i*20,j*20,20,20);
 }
 g.beginPath();g.arc((8.5+q.dx)*20,(8.5-q.dy)*20,rad*20,0,2*Math.PI);
 g.strokeStyle="rgba(215,245,158,.8)";g.lineWidth=2.5;g.stroke();
}
function keepFocus(fn:()=>void){
 const name=document.activeElement?.id;
 fn();if(name)document.getElementById(name)?.focus({preventScroll:true});
}
function button(parent:HTMLElement,id:string,cls:string,markup:string,fn:()=>void){
 const b=document.createElement('button');
 b.type='button';b.id=id;b.className=cls;b.innerHTML=markup;
 b.onclick=()=>keepFocus(()=>{fn();render();});parent.appendChild(b);return b;
}
function render(){
 const g=data[group];const t=g[2];const selected=g[visit];const red=t.band==='r';
 el('current').textContent=t.date+(red?" · Red":" · Green");
 el('radii').replaceChildren();
 for(const n of [3,4,5,6]){
  const b=button(el('radii'),'r'+n,'size-9 border rounded text-sm font-medium '+(n===rad?'bg-[#d5f59e] text-black border-transparent':'border-white/20 hover:bg-white/10'),String(n),()=>{rad=n;});
  b.setAttribute('aria-pressed',String(n===rad));b.setAttribute('aria-label',n+' pixel radius');
 }
 el('choices').replaceChildren();
 for(const [i,s] of order[group].entries()){
  const v=heights(g,s);
  const active=choice!==null&&s==="A";
  const b=button(el('choices'),'pick'+i,'rounded-lg text-left overflow-hidden border transition-colors duration-200 '+(active?'border-[#d5f59e] bg-[#1c2823]':'bg-[#111824] hover:bg-[#192336] border-white/15'),`
    <span class="block py-2 sm:py-3 text-center text-[12px] sm:text-base font-medium ${active?'text-[#d5f59e]':''}">${active?'✓ ':''}Star ${i+1}</span>
    <span class="block bg-[#0a0e16]"><canvas width="340" height="340" class="block w-full max-w-[184px] mx-auto" aria-hidden="true"></canvas></span>
    <span class="block px-0.5 sm:px-6 pt-2">${graph(v)}</span>
    <span class="block text-center tabular-nums font-medium text-[#d5f59e] text-base sm:text-xl pb-3">${Math.round(v[2])}%</span>`,()=>{choice=s;});
  b.setAttribute('aria-label',(active?'✓ ':'')+'Star '+(i+1)+' '+Math.round(v[2])+'%. Five visits at '+v.map(z=>Math.round(z)).join(', ')+' percent of baseline');
  b.setAttribute('aria-pressed',String(s===choice));
  paint(b.querySelector('canvas')!,selected.stars[s]);
 }
 const name='Star '+(order[group].indexOf('A')+1);
 el('answer').innerHTML=choice===null?'':`<div class="rounded-lg bg-[#d5f59e] text-[#101e1a] p-4 sm:p-5"><p class="font-semibold text-lg sm:text-xl leading-tight">${choice==='A'?'Yes. ':''}${name} lost ${loss(g).toFixed(1)}% of its ${red?'red':'green'} light relative to the other two.</p><p class="mt-2 text-sm leading-snug">TIC 232274475 measured ${Math.round(heights(g,"A")[2])}% of its usual light. The other two measured ${Math.round(heights(g,"C")[2])}% and ${Math.round(heights(g,"D")[2])}%. The loss above adjusts for the variation they share. Try another date or change the measuring circle.</p><div id="more" class="mt-3 flex gap-4 text-sm font-medium"></div></div>`;
 if(choice!==null){
  button(el('more'),'again','underline underline-offset-4','Next visit →',()=>step(1));
  const why=document.createElement('a');why.textContent='See all five';why.href='#story';
  why.onclick=()=>{(el('story') as HTMLDetailsElement).open=true;};el('more').append(why);
  const send=document.createElement('button');send.type='button';send.id='pass';send.textContent='Share';send.className='underline underline-offset-4';send.onclick=()=>share('inside');el('more').append(send);
  const note=document.createElement('span');note.setAttribute('role','status');note.className='block break-all mt-2 text-sm';note.id='inside';el('answer').firstElementChild!.append(note);
 }
 el('caption').textContent='Each number is light on the middle visit as a percentage of the other four visits’ median. The dotted line marks 100%. Images show '+selected.date+'.';
 el('visits').replaceChildren();
 g.forEach((v,i)=>{
  const b=button(el('visits'),'v'+i,'py-3 px-1 text-center rounded border text-xs sm:text-sm '+(i===visit?'text-[#d5f59e] border-[#d5f59e]':'border-white/20 hover:bg-white/10'),v.day,()=>{visit=i;});
  b.setAttribute('aria-pressed',String(i===visit));
 });
 el('info').textContent='Exposure '+selected.id+' · Seeing '+selected.psf.toFixed(2)+'″';(el('file') as HTMLAnchorElement).href=selected.url;
 el('table').innerHTML=`<table class="w-full text-left tabular-nums text-sm"><thead class="text-[#c3cfe0]"><tr><th>Middle visit</th><th>Band</th><th class="text-right">Relative loss</th></tr></thead><tbody>${data.map((a,i)=>`<tr class="border-t border-white/20 ${group===i?'text-[#d5f59e]':''}"><td class="py-2">${a[2].date}</td><td>${a[2].band==='r'?'Red':'Green'}</td><td class="text-right font-medium" data-value="${loss(a)}">${loss(a).toFixed(1)}%</td></tr>`).join('')}</tbody></table>`;
}
function step(n:number){group=idx[(idx.indexOf(group)+n+5)%5];choice=null;visit=2;}
el('prev').onclick=()=>{step(-1);render();};el('next').onclick=()=>{step(1);render();};
render();

async function share(id:string){
 const target=el(id);
 const url='https://kapersky1337.github.io/which-star-blinked/';
 const text='One star lost about a third of its red light. Can you find it in 25 real telescope exposures?';
 if(navigator.share)try{await navigator.share({url,title:'Which star blinked?',text});return;}catch(error){if(error instanceof DOMException&&error.name==='AbortError')return;}
 try{await navigator.clipboard.writeText(url);target.textContent='Link copied.';}catch{target.textContent=url;}
}
el('share').onclick=()=>share('share-status');
