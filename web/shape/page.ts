type Point = [number,number,number]
type Harmonic = [number,number,number]
type Sample = {points: Point[],fit:Harmonic}
const get=<T extends Element=HTMLElement>(k:string)=>document.querySelector<T>('#'+k)!
const {A}=JSON.parse(get('data').textContent!) as Record<'A',Sample>
const d=Math.PI/180
const fmt=(v:number)=>v.toFixed(4)
const mean=(values:number[])=>values.reduce((a,b)=>a+b,0)/values.length
const sd=(v:number[])=>{const m=mean(v);return Math.sqrt(mean(v.map(x=>(x-m)**2)))}
const sep=get<HTMLInputElement>('sep'), pa=get<HTMLInputElement>('angle'), fraction=get<HTMLSelectElement>('fraction')
const power=(angle:number,step:number,r:number,p:number,q:number)=>{
 const phi=r*Math.PI*Math.cos((angle-p)*d)/(18*step)
 const f=(k:number)=>1-4*q*(1-q)*Math.sin(k*phi)**2
 return 0.5*Math.log(f(1)/f(3))
}
const error=(p:number,r:number,q:number)=>A.points.map(([a,s,y])=>y-power(a,s,r,p,q))
const plot=(id:string,data:Sample,fn:(a:number)=>number,limit?:number)=>{
 const root=get<SVGSVGElement>(id)
 const w=Math.max(245,Math.round(root.clientWidth)),h=id==='chart'?(w>460?224:180):165
 const x=(a:number)=>42+(w-62)*a/180
 const curve=Array.from({length:361},(_,i)=>fn(i/2))
 const bound=limit??Math.max(.025,Math.ceil(Math.max(...curve.map(Math.abs),...data.points.map(p=>Math.abs(p[2])))*40)/40)
 const y=(v:number)=>(h-16)/2-v*(h-48)/(2*bound)
 const color=id==='x-plot'?'#ffd194':'#81ddd8'
 const ticks=[-bound,0,bound].map(v=>'<path d="M42 '+y(v)+'H'+(w-20)+'" stroke="#36454c"/><text x="36" y="'+(y(v)+4)+'" text-anchor="end">'+(v?v.toFixed(3).replace('-','−'):'0')+'</text>').join('')
 const axis=[0,45,90,135,180].map(v=>'<text x="'+x(v)+'" y="'+(h-6)+'" text-anchor="middle">'+v+'°</text>').join('')
 const line='<polyline points="'+curve.map((v,i)=>x(i/2)+','+y(v)).join(' ')+'" stroke="'+(limit?color:'#ffd194')+'" stroke-width="2.5" fill="none"/>'
 const pts=data.points.map(([a,s,z])=>'<circle cx="'+x(a)+'" cy="'+y(z)+'" r="3" fill="'+color+'" opacity=".76"><title>'+a.toFixed(1)+'° · '+fmt(z)+'</title></circle>').join('')
 root.setAttribute('viewBox','0 0 '+w+' '+h)
 root.innerHTML='<g fill="#bdcdd5" font-size="11">'+ticks+axis+'</g>'+line+pts
}
function render(){
 const p=pa.valueAsNumber,r=sep.valueAsNumber,q=Number(fraction.value)
 get('sepText').textContent=r+' mas'
 get('paText').textContent=p+'°'
 get('dial').setAttribute('transform','rotate('+(-p)+' 50 50)')
 get('bright').setAttribute('cy',String(50-r*.105))
 get('faint').setAttribute('cy',String(50+r*.105))
 get('faint').setAttribute('r',String(8*Math.sqrt(q/(1-q))))
 const e=error(p,r,q),c=mean(e)
 get('rms').textContent=fmt(sd(e))
 const medianStep=A.points.map(pt=>pt[1]).sort((a,b)=>a-b)
 const step=(medianStep[32]+medianStep[33])/2
 plot('chart',A,x=>power(x,step,r,p,q)+c)
}
for(const control of [sep,pa,fraction])control.addEventListener('input',render)
get('fit').addEventListener('click',()=>{
 const scores=Array.from({length:180},(_,p)=>sd(error(p,sep.valueAsNumber,Number(fraction.value))))
 pa.value=String(scores.indexOf(Math.min(...scores)));render()
})
get('reset').addEventListener('click',()=>{sep.value='100';pa.value='86';fraction.value='0.30';render()})
function draw(){render()}
window.addEventListener('resize',draw)
draw()
