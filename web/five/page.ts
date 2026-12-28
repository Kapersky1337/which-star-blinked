type Band='I'|'R'|'V'
type Star=Record<Band,string>&{label:string,x:number,y:number}
function get<T extends HTMLElement=HTMLElement>(id:string):T{
 const node=document.getElementById(id)
 if(!node)throw Error(id)
 return node as T
}
const data:{field:Star[],pixels:string}=JSON.parse(get('data').textContent??'')
const canvas=get<HTMLCanvasElement>('chart')
const ctx=canvas.getContext('2d')!
const im=document.createElement('canvas')
im.width=im.height=227
const raw=im.getContext('2d')!,pix=raw.createImageData(227,227)
const bytes=atob(data.pixels)
for(let i=0;i<bytes.length;i++){
 const n=bytes.charCodeAt(i)
 pix.data.set([4+n,9+n,15+n,255],4*i)
}
raw.putImageData(pix,0,0)
const input=(k:string)=>get<HTMLInputElement>(k)
const angle=input('angle'),labels=input('labels')
let mirror=false
const paint=()=>{
 const value=Number(angle.value),a=value*Math.PI/180
 get('deg').textContent=value+'°'
 get('mirror').setAttribute('aria-pressed',String(mirror))
 ctx.resetTransform()
 ctx.fillStyle='#04090f'
 ctx.fillRect(0,0,908,908)
 ctx.translate(454,454)
 ctx.scale(4,4)
 ctx.save()
 ctx.beginPath()
 ctx.arc(0,0,113.5,0,2*Math.PI)
 ctx.clip()
 ctx.rotate(a)
 if(mirror)ctx.scale(-1,1)
 ctx.drawImage(im,-113.5,-113.5)
 ctx.restore()
 const coords=(x:number,y:number)=>[(mirror?-x:x)*Math.cos(a)-y*Math.sin(a),(mirror?-x:x)*Math.sin(a)+y*Math.cos(a)]
 const line=(x:number,y:number,u:number,v:number,c:string,w:number)=>{
  ctx.lineWidth=w
  ctx.strokeStyle=c
  ctx.beginPath()
  ctx.moveTo(x,y)
  ctx.lineTo(u,v)
  ctx.stroke()
 }
 const caption=(x:number,y:number,text:string,c:string,size=8)=>{
  ctx.font='600 '+size+'px DM, sans-serif'
  ctx.textAlign='center'
  ctx.textBaseline='middle'
  ctx.lineWidth=2
  ctx.strokeStyle='#03090f'
  ctx.strokeText(text,x,y)
  ctx.fillStyle=c
  ctx.fillText(text,x,y)
 }
 if(labels.checked)for(const f of data.field){
  const [x,y]=coords(f.x,f.y)
  const col=({A:'#cafa91',B:'#ffba8d',E:'#81dcff'} as Record<string,string>)[f.label]??'#fff8ed'
  ctx.lineWidth=.75
  ctx.strokeStyle=col
  ctx.beginPath()
  ctx.arc(x,y,f.label==='B'?8:5.5,0,2*Math.PI)
  ctx.stroke()
  const v=Math.hypot(x,y)
  const labelDist=f.label==='B'?14.5:v>80?-12.5:12.5
  caption(v?x*(1+labelDist/v):0,v?y*(1+labelDist/v):12,f.label,col,8)
 }
 const ink='#ced9e3'
 const cx=-94,cy=-94
 for(const [x,y,name] of [[0,-1,'N'],[-1,0,'E']] as const){
  const [u,v]=coords(x,y)
  line(cx,cy,cx+9*u,cy+9*v,ink,.65)
  caption(cx+14*u,cy+14*v,name,ink,6)
 }
 line(76,104,106,104,ink,.75)
 for(const x of [76,106])line(x,102.5,x,105.5,ink,.75)
 caption(91,98,'30″',ink,6)
}
angle.oninput=labels.onchange=paint
get('reset').onclick=()=>{angle.value='0';mirror=false;paint()}
get('flip').onclick=()=>{angle.value=String((+angle.value+180)%360);paint()}
get('mirror').onclick=()=>{mirror=!mirror;paint()}
paint()
void document.fonts.ready.then(paint)
const sky=input('sky')
const band=get<HTMLSelectElement>('band')
function compute(s:number){
 const b=band.value as Band
 const flux=data.field.map(r=>r.label==='B'?1:10**(-.4*(+r[b]-(+data.field[0][b]))))
 const [a,,c,d,e]=flux.map(f=>-2.5*Math.log10(1+s/f))
 return {loss:100*(1-10**(-.4*(a-.5*(c+d)))),pairs:[a-c,a-d,c-d,a-e,d-e]}
}
const names=['A − C','A − D','C − D','A − E','D − E']
function update(){
 const s=Number(sky.value)/10000
 get('fraction').textContent=(s*100).toFixed(2)+'%'
 const {loss,pairs}=compute(s)
 get('loss').textContent=loss.toFixed(2)+'%'
 const box=get('pairs')
 box.replaceChildren()
 pairs.forEach((delta,i)=>{
  const row=document.createElement('div')
  row.className='grid grid-cols-[3rem_1fr_4rem] gap-2 text-sm py-1 items-center tabular-nums'
  const name=document.createElement('span'),slot=document.createElement('div'),bar=document.createElement('div'),zero=document.createElement('div'),value=document.createElement('span')
  name.textContent=names[i]
  slot.className='relative h-3 bg-[#243b51] rounded-sm'
  bar.className='absolute h-3 rounded-sm '+(i>=3?'bg-[#8ed9fc]':'bg-[#cafa91]')
  zero.className='absolute left-1/2 border-l h-3 border-white/75'
  const w=Math.abs(delta)*200
  bar.style.left=(delta>=0?50:50-w)+'%'
  bar.style.width=w+'%'
  slot.append(bar,zero)
  value.className='text-right'
  value.textContent=(delta>=.0005?'+':'')+delta.toFixed(3).replace('-','−')
  row.append(name,slot,value);box.append(row)
 })
}
function imitate(){
 let lo=0,hi=6000
 while(lo<hi){const mid=Math.floor((lo+hi)/2);if(compute(mid/10000).loss<10)lo=mid+1;else hi=mid}
 sky.value=String(Math.abs(compute(lo/10000).loss-10)<Math.abs(compute((lo-1)/10000).loss-10)?lo:lo-1)
 update()
}
sky.oninput=update
band.onchange=imitate
get('ten').onclick=imitate
get('zero').onclick=()=>{sky.value='0';update()}
imitate()
