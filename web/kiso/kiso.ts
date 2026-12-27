type Mode = 'CD'|'C'|'D'|'wide'
type Run = {
  id:number
  utc:string[]
  model:number[]
  exposures:number[]
  curves:number[][]
  stars:string[]
  single:number[][]
  values:Record<Mode,number[]>
}
function node(id:string):HTMLElement {
  const item=document.getElementById(id)
  if(!item) throw new Error('Missing element '+id)
  return item
}
const nights:Run[]=JSON.parse(node('observations').textContent || '[]')
let mode:Mode='CD'
const nightsSelector=node('night') as HTMLSelectElement
const buttons=document.querySelectorAll<HTMLButtonElement>('button[data-mode]')
const mean=(a:number,b:number)=>(a+b)/2
const ref1=node('ref1') as HTMLSelectElement
const ref2=node('ref2') as HTMLSelectElement
function median(a:number[]){
 const z=a.slice().sort((x,y)=>x-y)
 return mean(z[Math.floor((z.length-1)/2)],z[Math.floor(z.length/2)])
}
function populate(){
 const refs=nights[Number(nightsSelector.value)-1].stars
 node('switches').textContent='Try any of '+(refs.length*(refs.length-1)/2).toLocaleString('en-US')+' pairs'
 ref1.replaceChildren(new Option('Default',''))
 ref2.replaceChildren(new Option('None',''))
 refs.forEach((id,i)=>{
   for(const select of [ref1,ref2]) select.add(new Option('Star '+(i+1),String(i)))
 })
}
function draw(){
  const n=nights[Number(nightsSelector.value)-1]
  const ids=[ref1,ref2].filter(el=>el.value!=='').map(el=>Number(el.value))
  const last=n.utc.length-1
  let y=n.values[mode]
  let desc=({CD:'C and D',wide:'the wider field',C:'C alone',D:'D alone'}[mode])
  if(ids.length){
    const flux=n.single[ids[0]].map((v,i)=>ids.length===2?Math.sqrt(v*n.single[ids[1]][i]):v)
    const base=median(flux.slice(last+1))
    y=flux.slice(0,last+1).map(v=>v/base)
    desc=ids.map(i=>'star '+(i+1)).join(' and ')
  }
  buttons.forEach(other=>other.setAttribute('aria-pressed',String(!ids.length&&other.dataset.mode===mode)))
  node('source').textContent=ids.length?'Gaia DR3 '+ids.map(i=>n.stars[i]).join(' and '):'Choose one star or two. The numbers identify stars in this field.'
  ref2.disabled=ref1.value===''
  for(let i=1;i<ref2.options.length;i++) ref2.options[i].disabled=ref1.value===ref2.options[i].value
  const firstPair=last===1?y[0]:mean(y[0],y[1])
  const lastPair=last===1?y[1]:mean(y[last],y[last-1])
  const pct=100*(lastPair/firstPair-1)
  const date=['11 Dec 2019','31 Dec 2019','5 Dec 2020'][n.id-1]
  node('date').textContent=date
  node('fields').textContent='◎  '+n.curves.length+' field stars'
  node('delta').textContent=Math.abs(pct).toFixed(1)+'% '+(pct<0?'less':'more')
  node('relation').textContent=last===1?'light in the second exposure than in the first. Only two usable measurements.':'light in the last two exposures on average than in the first two.'
  node('phase').textContent=[
    'The predicted low point was about 59 minutes before the first exposure. The recovery is uneven.',
    'The last exposure was about 31 minutes before the predicted low point.',
    'The last exposure was about 15 minutes before the predicted shallow minimum.'
  ][n.id-1]
  if(n.id===3&&!ids.length&&mode==='C') node('phase').textContent='Look at the last two dots. Their order reverses with C alone. The overall fade remains.'
  if(ids.length) node('phase').textContent='Using '+desc+'. '+(n.id===3?(y.slice(1).every((v,i)=>v<y[i])?'All five readings descend.':'At least one step goes up.'):'')
  const times=n.model
  const x=(i:number)=>62+399*(times[i]-times[0])/(times[last]-times[0])
  let [low,high,step]=n.id===3?[.80,1.20,.1]:n.id===2?[.4,1.2,.2]:[.6,1.4,.2]
  if(Math.min(...y)<low||Math.max(...y)>high){
    low=Math.floor(Math.min(...y,low)*10)/10
    high=Math.ceil(Math.max(...y,high)*10)/10
    step=(high-low)/4
  }
  const p=(v:number)=>236-206*(v-low)/(high-low)
  let body=''
  for(let j=0;j<=4;j++){
    const q=low+j*step, t=Math.round(100*q)
    body+='<line x1="56" x2="471" y1="'+p(q)+'" y2="'+p(q)+'" stroke="'+(t===100?'#8292a7':'#293545')+'"/><text font-size="17" fill="#b6c6db" x="49" y="'+(p(q)+6)+'" text-anchor="end">'+t+'%</text>'
  }
  const points=(a:number[])=>a.map((v,i)=>x(i).toFixed(2)+','+p(v).toFixed(2)).join(' ')
  body+='<g fill="none" stroke="#acbfd8" stroke-opacity=".25" stroke-width="1.15">'+n.curves.map(c=>'<polyline points="'+points(c)+'"/>').join('')+'</g>'
  body+='<polyline points="'+points(y)+'" stroke="#d5f59e" fill="none" stroke-width="3" stroke-dasharray="5 5"/>'
  y.forEach((v,i)=>{
    const cx=x(i),cy=p(v)
    body+='<circle cx="'+cx+'" cy="'+cy+'" r="14" fill="#d5f59e" fill-opacity=".16"/><circle cx="'+cx+'" cy="'+cy+'" r="7" fill="#d5f59e" stroke="#0a0e16" stroke-width="2"/>'
    if(i===0||i===last||i===2){
      body+='<text x="'+cx+'" y="270" fill="#c5d0df" text-anchor="middle" font-size="18">'+n.utc[i].slice(11,16)+'</text>'
    }
  })
  node('plot').innerHTML=body
  node('plot').setAttribute('aria-label',date+' relative light in order, as percentages. '+y.map(v=>(v*100).toFixed(1)).join(', ')+'.')
  node('caption').textContent=date+' compared with '+desc
  const tbody=node('measurements')
  tbody.replaceChildren()
  n.exposures.forEach((num,i)=>{
    const tr=document.createElement('tr')
    for(const val of [n.utc[i].slice(11,19),(y[i]*100).toFixed(1)+'%','']){
      const td=document.createElement('td')
      td.className='py-2 border-b border-white/15'
      if(val){td.textContent=val}
      else{
        const link=document.createElement('a')
        const d=n.utc[i].slice(0,10)
        const file='sTMQ1'+d.replaceAll('-','')+String(num).padStart(8,'0')+'21.fits'
        link.href='https://tomoe.mtk.ioa.s.u-tokyo.ac.jp/data/archive/'+d+'/'+num+'/'+file
        link.textContent=num+' ↗'
        link.className='text-[#d5f59e]'
        td.appendChild(link)
      }
      tr.appendChild(td)
    }
    tbody.appendChild(tr)
  })
}
nightsSelector.addEventListener('change',()=>{populate();draw()})
ref1.addEventListener('change',()=>{
 if(!ref1.value||ref1.value===ref2.value) ref2.value=''
 draw()
})
ref2.addEventListener('change',draw)
function show(preset:Mode){
 mode=preset
 ref1.value=''
 ref2.value=''
 draw()
}
buttons.forEach(button=>button.addEventListener('click',()=>show(button.dataset.mode as Mode)))
node('restore').addEventListener('click',()=>show('CD'))
populate()
draw()
