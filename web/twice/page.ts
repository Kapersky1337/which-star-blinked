type Visit = {
  id: string
  utc: string
  phase: number
  url: string
  fit: number
  distance: number
  tests: Record<string, number>
  controls: { id: string, url: string, utc: string }[]
  grids: string[]
}
function el<T extends HTMLElement = HTMLElement>(id: string): T {
  const found = document.getElementById(id)
  if (!found) throw Error(id)
  return found as T
}
const visits: Visit[] = JSON.parse(el('data').textContent ?? '[]')
const names = ['Nov 6, 2025','Nov 6, 2025','Feb 15, 2026','Dec 24, 2022']
const pics = Array.from(document.querySelectorAll('canvas'))
const marker = el<HTMLInputElement>('marker')
let selected = 0
let active = "Q"
const buttons = visits.map((v, i) => {
  const button = document.createElement('button')
  button.type = 'button'
  button.className = 'rounded-lg border border-[#657681] px-3 py-3 text-left sm:px-4 hover:bg-[#24323d] text-[#c6d2da] aria-pressed:bg-[#dcf4ac] aria-pressed:text-[#101820] aria-pressed:border-transparent focus-visible:outline-2 focus-visible:outline-offset-2 focus-visible:outline-white'
  const date = document.createElement('span')
  date.className = 'block text-sm font-semibold'
  date.textContent = names[i]
  const time = document.createElement('span')
  time.className = 'block text-xs sm:text-sm mt-0.5 tabular-nums'
  time.textContent = v.utc.slice(11,19)+' UTC · '+(i===3?'r':'g')
  button.append(date,time)
  button.onclick = () => show(i)
  el('dates').append(button)
  return button
})
function draw(canvas: HTMLCanvasElement, encoded: string, diff: boolean) {
  const ctx = canvas.getContext('2d')
  if (!ctx) return
  const decoded = new DataView(Uint8Array.from(atob(encoded), c => c.charCodeAt(0)).buffer)
  const data = Float64Array.from({length:49*49}, (_,i) => decoded.getInt16(i*2,true) / 1e6)
  const size=canvas.width
  const img=ctx.createImageData(size,size)
  for (let i=0;i<size;i++) {
    const y=(i+.5)*48/size
    const row=Math.floor(y)
    const fy=y-row
    for (let j=0;j<size;j++) {
      const x=(j+.5)*48/size
      const col=Math.floor(x)
      const fx=x-col
      const p=row*49+col
      const n=(1-fy)*((1-fx)*data[p]+fx*data[p+1])+fy*((1-fx)*data[p+49]+fx*data[p+50])
      const scale=Math.asinh(Math.abs(n)/.0012)/Math.asinh(.018/.0012)
      const loc=(i*size+j)*4
      const red=n<0 ? 70 : diff ? 213 : 234
      const green=n<0 ? 55 : diff ? 234 : 235
      const blue=n<0 ? 130 : diff ? 158 : 233
      img.data[loc]=7+scale*red
      img.data[loc+1]=14+scale*green
      img.data[loc+2]=19+scale*blue
      img.data[loc+3]=255
    }
  }
  ctx.putImageData(img,0,0)
  if (marker.checked) {
    ctx.save()
    ctx.translate(size/2,size/2)
    ctx.strokeStyle = '#dcf4ac'
    ctx.lineWidth = 2.4
    for(let n=0;n<4;n++) {
      ctx.rotate(Math.PI/2)
      ctx.beginPath()
      ctx.moveTo(84,0)
      ctx.lineTo(110,0)
      ctx.stroke()
    }
    ctx.restore()
  }
}
function line(pair: string, loss: number) {
  const row=document.createElement('div')
  row.className='grid grid-cols-[3.75rem_1fr_4.3rem] gap-3 text-sm items-center '+(pair===active?'font-semibold text-[#dcf4ac]':'')
  const label=document.createElement('span')
  label.textContent=pair[0]+' vs '+pair[1]
  const track=document.createElement('div')
  track.className='relative h-4 bg-[#202e38] rounded-sm'
  const tick=document.createElement('div')
  tick.className='absolute w-px h-6 -top-1 bg-[#99a7ae] left-1/2'
  const bar=document.createElement('div')
  bar.className='absolute inset-y-0 '+(pair.startsWith('A')?'bg-[#dcf4ac]':'bg-[#99c7f9]')
  bar.style.width=(Math.abs(loss)*1.25)+'%'
  bar.style.left=(50-1.25*Math.max(0,loss))+'%'
  track.append(bar,tick)
  track.setAttribute('aria-hidden','true')
  const pct=document.createElement('span')
  pct.className='text-right tabular-nums'
  pct.textContent=(loss>0?'−':'+')+Math.abs(loss).toFixed(1)+'%'
  row.append(label,track,pct)
  return row
}
function source(id: string, date: string, url: string) {
  const p=document.createElement('div')
  p.className='flex flex-wrap gap-x-4 gap-y-1 tabular-nums'
  const label=document.createElement('span')
  label.textContent=date
  const link=document.createElement('a')
  link.className='text-[#dcf4ac] underline underline-offset-4'
  link.href=url
  link.textContent='FITS '+id
  const mask=link.cloneNode(false) as HTMLAnchorElement
  mask.href=url.replace('_sciimg.', '_mskimg.')
  mask.textContent='Mask'
  mask.setAttribute('aria-label','Mask for '+id)
  p.append(label,link,mask)
  return p
}
function paint() {
  pics.forEach((c,n) => draw(c,visits[selected].grids[n], n===2))
}
function compare(key: string) {
  active = key
  const v=visits[selected]
  const keys=['Q','AC','AD','AE'].filter(k=>k in v.tests)
  el('number').textContent=v.tests[key].toFixed(1)+'%'
  el('kind').textContent=key==='Q'?'less light vs C, D and E':'less light vs '+key[1]
  const options = keys.map(k=>{
    const b=document.createElement('button')
    b.textContent=k==='Q'?'All three':'Star '+k[1]
    b.className='min-h-10 rounded border border-[#657681] px-3 text-sm text-[#dae3e8] hover:bg-[#24323d] aria-pressed:bg-[#dcf4ac] aria-pressed:border-transparent aria-pressed:text-[#101820] focus-visible:outline-2 focus-visible:outline-offset-2'
    b.type='button'
    b.setAttribute('aria-pressed',String(k===key))
    b.onclick=()=>{
      compare(k)
      el('choices').querySelector<HTMLButtonElement>('button[aria-pressed=true]')?.focus({preventScroll:true})
    }
    return b
  })
  el('choices').replaceChildren(...options)
  el('pairs').replaceChildren(...['AC','AD','AE','CD','CE','DE'].filter(k => k in v.tests).map(k=>line(k,v.tests[k])))
}
function show(i: number) {
  selected=i
  buttons.forEach((b,n) => b.setAttribute('aria-pressed',String(i===n)))
  const v=visits[i]
  const red=i===3
  compare(red?'AC':'Q')
  el('clock').textContent=v.utc.slice(11,19)+' UTC'
  el('phase').textContent=Math.round(Math.abs(v.phase)*60)+' min '+(v.phase<0?'before':'after')+' predicted center'
  el('caption').textContent=red?
    'Red filter · Separate check. Star D is too close to the detector edge. The loss is '+v.tests.AC.toFixed(1)+'% against C and '+v.tests.AE.toFixed(1)+'% against E.':
    'Green filter · '+names[i]+' · The star was '+v.tests.Q.toFixed(1)+'% fainter relative to the combined light of C, D and E than in the median of four comparison exposures.'
  el('explain').textContent=[
    'Palomar took this 30-second exposure shortly before the predicted center. The other exposure that night came two hours later.',
    'This was the second look that night. Both exposures fall inside the predicted window. They leave a gap of about two hours.',
    'Five cycles after November 6, Palomar returned to the field. The same star had faded again.',
    'This earlier image gives a separate check in a red band. It cannot pass the full three-star test because part of the aperture for D falls off the detector.'
  ][i]
  el('offset').textContent='A separate fit to the difference image puts the missing light within 0.1″ of the target and estimates a '+v.fit.toFixed(1)+'% drop. In tests with simulated dips, the position could shift by about 0.3″.'
  el('links').replaceChildren(source(v.id,v.utc.slice(0,10),v.url), ...v.controls.map(c=>source(c.id,c.utc,c.url)))
  paint()
}
marker.onchange=paint
show(0)
