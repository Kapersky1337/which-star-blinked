import {sources,side,edge,extract,read,median,type Frame,type Stamp,type Reading} from './fits'

const el=(id:string)=>document.getElementById(id)!
const button=(id:string)=>el(id) as HTMLButtonElement
const chooser=el('files') as HTMLInputElement
const radius=el('radius') as HTMLSelectElement
const sample=JSON.parse(el('sample').textContent!) as Frame[]
type Entry={frame:Frame,index:number}
let rows:Entry[]=[]
let selected=0
let demo=true
function measure(f:Frame,r:number){
  const values=f.stamps.map(s=>read(s,r,f.saturation))
  const [a,,c,d]=values.map(v=>v&&v.flux>0&&!v.saturated?v.flux:null)
  return {values,target:a&&c&&d?-2.5*Math.log10(a/Math.sqrt(c*d)):null,check:c&&d?-2.5*Math.log10(c/d):null}
}
function summary(v:Reading|null){
  if(!v)return 'Missing or masked'
  if(v.saturated)return 'Clipped'
  if(v.flux<=0)return 'No net signal'
  if(v.saturated===null)return 'Check peak'
  return 'Below limit'
}
function draw(s:Stamp|null,r:number,label:string){
  const canvas=document.createElement('canvas')
  canvas.width=canvas.height=348
  canvas.className='w-full rounded mt-2 bg-[#141e2d]'
  canvas.setAttribute('role','img')
  canvas.setAttribute('aria-label',s?'Detector view of '+label+' with fixed aperture':'No image of '+label)
  const ctx=canvas.getContext('2d')!
  if(!s)return canvas
  const sorted=s.pixels.filter(Number.isFinite).sort((a,b)=>a-b)
  const sky=sorted[Math.floor(sorted.length*.4)]
  const peak=Math.max(1,sorted[sorted.length-2]-sky)
  const pixel=canvas.width/side
  s.pixels.forEach((v,k)=>{
    const light=Math.asinh(20*Math.min(1,Math.max(0,(v-sky)/peak)))/Math.asinh(20)
    ctx.fillStyle=Number.isFinite(light)?'rgb('+[9+245*light,17+237*light,30+225*light].map(x=>Math.round(x)).join(',')+')':'#854f64'
    ctx.fillRect(k%side*pixel,(side-1-Math.floor(k/side))*pixel,pixel,pixel)
  })
  ctx.beginPath()
  ctx.arc((edge+.5+s.x)*pixel,(edge+.5-s.y)*pixel,r*pixel,0,2*Math.PI)
  ctx.strokeStyle='#111e29';ctx.lineWidth=6;ctx.stroke()
  ctx.strokeStyle='#d5f59e';ctx.lineWidth=3;ctx.stroke()
  return canvas
}
function div(cls:string,text?:string){
  const box=document.createElement('div')
  box.className=cls
  if(text)box.textContent=text
  return box
}
function trend(r:number){
  const plot=el('trend')
  plot.replaceChildren()
  if(rows.length<2)return
  const filter=rows[selected].frame.filter
  const entries=rows.map(({frame},i)=>({i,frame})).filter(e=>e.frame.filter===filter)
  if(entries.length<2)return
  const points=entries.map(({i,frame})=>({i,...measure(frame,r)}))
  const target=points.flatMap(v=>v.target===null?[]:[v.target])
  const check=points.flatMap(v=>v.check===null?[]:[v.check])
  if(target.length<2||check.length<2)return
  const t0=median(target),c0=median(check)
  const offset=Math.max(...target.map(t=>Math.abs(t-t0)),...check.map(t=>Math.abs(t-c0)))
  const bound=Math.max(.04,Math.ceil(offset/.02)*.02)
  const heading=div('flex gap-4 flex-wrap justify-between items-center')
  heading.append(div('text-base font-medium','Change from the series median'),div('text-[#c4cfdf] text-xs', (filter||'Unknown filter')+' · '+points.length+' frames'))
  plot.append(heading)
  const wide=plot.clientWidth>600
  const width=wide?760:350
  const left=64,span=width-left-16
  const x=(i:number)=>left+span*i/(points.length-1)
  const y=(delta:number)=>93+68*delta/bound
  const svg=document.createElementNS('http://www.w3.org/2000/svg','svg')
  svg.setAttribute('viewBox','0 0 '+width+' 203')
  svg.setAttribute('role','img')
  svg.setAttribute('aria-label','Relative changes in magnitude. The largest dimming from the median is '+(Math.max(...target)-t0).toFixed(3)+' mag.')
  let markup=''
  for(const d of [-bound,0,bound]){
    markup+='<path d="M'+left+' '+y(d)+'h'+span+'" stroke="#445669"/><text fill="#c5d3e6" font-size="13" text-anchor="end" x="54" y="'+(y(d)+4)+'">'+(d>0?'+':'')+d.toFixed(2)+'</text>'
  }
  const sel=points.findIndex(p=>p.i===selected)
  markup+='<path d="M'+x(sel)+' 9v166" stroke="#c6cfdb" stroke-dasharray="3 5"/><g font-size="13" fill="#c5d3e6"><text x="10" y="191">mag</text><text x="'+left+'" y="191">First</text><text text-anchor="end" x="'+(left+span)+'" y="191">Last</text></g>'
  const dot=points.length>100?2.1:4
  points.forEach((p,j)=>{
    if(p.check!==null)markup+='<path d="M '+x(j)+' '+y(p.check-c0)+' l '+dot+' '+dot+' -'+dot+' '+dot+' -'+dot+' -'+dot+' Z" transform="translate(0 -'+dot+')" fill="#94caff"/>'
    if(p.target!==null)markup+='<circle cx="'+x(j)+'" cy="'+y(p.target-t0)+'" r="'+dot+'" stroke="#09111c" stroke-width=".55" fill="#d5f59e"/>'
  })
  svg.innerHTML=markup
  const legend=div('flex gap-x-5 gap-y-1 mt-2 flex-wrap text-sm')
  legend.append(div('text-[#d5f59e]','●  A vs C and D'),div('text-[#94caff]','◆  C vs D'))
  const current=points[sel]
  const message=current.target===null?'No target magnitude for this frame.':'Selected frame '+((current.target-t0)>0?'+':'')+(current.target-t0).toFixed(3)+' mag relative to the target series median.'
  plot.append(legend,svg,div('text-sm text-[#cad6e4] leading-relaxed', message+' Down means fainter. Frames are evenly spaced in file order. The line marks the selected file.'))
}

function render(){
  el('panel').hidden=rows.length===0
  if(!rows.length)return
  const r=Number(radius.value),other=r===4?3:4
  const {frame:f,index}=rows[selected]
  const {values,target,check}=measure(f,r)
  el('source').textContent=demo?'Palomar example':'Local images'
  el('number').textContent=(selected+1)+' of '+rows.length
  el('stamp').textContent=[demo?'':'File '+index,f.midpoint?f.midpoint.replace('T',' ').slice(0,19)+' UTC':'Time unknown',f.filter,f.seconds?f.seconds+' s':''].filter(Boolean).join(' · ')
  button('prev').disabled=selected===0
  button('next').disabled=selected===rows.length-1
  el('stars').replaceChildren()
  for (const [i,[name,,,label]] of sources.entries()){
    const star=div('min-w-0')
    const v=values[i]
    const status=summary(v)
    const ok=status==='Below limit'
    const head=div('text-sm text-[#c8d5e5] font-medium',name+' · '+label)
    const msg=div(ok?'text-sm mt-2 text-[#d5f59e]':'text-sm mt-2 text-[#ffbc84]',status)
    const value=div('mt-1 text-xs sm:text-sm text-[#bdccdb] tabular-nums [overflow-wrap:anywhere]',v?'Peak '+Math.round(v.peak).toLocaleString('en-US'):'No measurement')
    star.append(head,draw(f.stamps[i],r,label),msg,value)
    el('stars').append(star)
  }
  const advice:string[]=[]
  if(values[1]?.saturated)advice.push('B reaches the saturation limit. Keep the long exposure for A if usable and take a shorter one for B.')
  if(f.saturation===null)advice.push('No SATURATE value. Compare the peaks with the camera’s linear range.')
  else advice.push('Header limit '+f.saturation.toLocaleString('en-US',{maximumFractionDigits:1})+'.')
  if(target===null)advice.push('A, C and D must all be present, positive and unclipped to calculate the target magnitude.')
  if(!values[1])advice.push('B cannot be checked on this frame.')
  if(!f.midpoint)advice.push('Supply a verified UTC midpoint separately.')
  if(f.stamps[0] && f.stamps[0].scale*r>5.36)advice.push('The nominal radius reaches a nearby faint star. Try a smaller aperture.')
  if(!f.filter)advice.push('No filter in header. Verify that frames use the same filter.')
  if(demo)advice.push('This example shows historical ZTF data.')
  el('advice').textContent=advice.join(' ')
  const field=el('numbers')
  field.replaceChildren()
  for(const [name,value] of [['A vs C and D · '+r+' px',target],['A vs C and D · '+other+' px',measure(f,other).target],['C vs D · '+r+' px',check]] as const){
    const line=div('')
    line.append(div('text-[#b6c6db]',name),div('text-lg mt-1',value===null?'Unavailable':value.toFixed(4)+' mag'))
    field.append(line)
  }
  trend(r)
  el('note').textContent='CSV · '+rows.length+(demo?' example':' local')+' frames · '+r+' and '+other+' px'
}
function loadExample(){
  demo=true
  rows=sample.map((frame,i)=>({frame,index:i+1}))
  el('progress').textContent=''
  selected=2
  render()
}
function csvCell(value:string|number|null){
  if(value===null)return ''
  if(typeof value==='number')return Number.isFinite(value)?String(value):''
  const clean=value.replace(/[\u0000-\u001f]/g,' ').trim()
  const prefix=/^[=+@-]/.test(clean)?"'":''
  return '"'+prefix+clean.replace(/"/g,'""')+'"'
}
function save(){
  const r=Number(radius.value)
  const out=['selection,file_index,utc_midpoint,utc_basis,exposure_seconds,filter,limit,radius_px,approx_radius_arcsec,a_relative_mag,c_minus_d_mag,'+sources.map(([label])=>['flux','peak','sky','status'].map(k=>label+'_'+k).join(',')).join(',')]
  for(const {frame:f,index} of rows)for(const rad of [r,r===4?3:4]){
    const q=measure(f,rad)
    out.push([demo?'ZTF example':'local',index,f.midpoint,f.timeKey,f.seconds,f.filter,f.saturation,rad,f.stamps[0]!.scale*rad,q.target,q.check,...q.values.flatMap(v=>[v?.flux??null,v?.peak??null,v?.sky??null,summary(v)])].map(csvCell).join(','))
  }
  const link=document.createElement('a')
  link.download=(demo?'ztf-example':'tic232274475-check')+'.csv'
  link.href=URL.createObjectURL(new Blob([out.join('\r\n')+'\r\n'],{type:'text/csv;charset=utf-8'}))
  link.click()
  setTimeout(()=>URL.revokeObjectURL(link.href),60000)
}
button('open').onclick=()=>chooser.click()
button('demo').onclick=loadExample
button('prev').onclick=()=>{selected=Math.max(0,selected-1);render()}
button('next').onclick=()=>{selected=Math.min(rows.length-1,selected+1);render()}
button('save').onclick=save
radius.onchange=render
chooser.onchange=async()=>{
  const files=Array.from(chooser.files??[])
  chooser.value=''
  if(!files.length)return
  const progress=el('progress')
  if(files.length>500){progress.textContent='Choose 500 images or fewer. The previous selection is unchanged.';return}
  button('open').disabled=button('demo').disabled=true
  el('panel').hidden=true
  const results:Entry[]=[]
  const skipped:string[]=[]
  try{
    for (const [i,file] of files.entries()){
      progress.textContent='Reading image '+(i+1)+' of '+files.length+' on this device.'
      try{
        if(file.size>128*1024*1024)throw new Error('File exceeds 128 MiB.')
        results.push({index:i+1,frame:extract(await file.arrayBuffer())})
      }catch(error){skipped.push('File '+(i+1)+'. '+(error instanceof Error?error.message:'Could not open.'))}
    }
    rows=results;demo=false;selected=0
    progress.textContent=skipped.length?'Skipped '+skipped.length+' of '+files.length+'. '+skipped.slice(0,3).join(' ')+(skipped.length>3?' More skipped files are omitted.':''):''
  }finally{
    button('open').disabled=button('demo').disabled=false
    render()
  }
}
loadExample()
