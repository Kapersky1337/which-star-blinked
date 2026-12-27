type Trace = { peak: number, score: number, text: string, bins: number[] }
type Epoch = { date: string, label: number, loss: number, images: number }
type Payload = { traces: Record<string,Trace>, dates: Record<string,Epoch[]> }
const byId = (id: string) => document.getElementById(id)!
const payload = JSON.parse(byId('series').textContent!) as Payload
const controls = document.querySelectorAll<HTMLButtonElement>("button[data-value]")
let star="A", product="sub"
const tickIndex = (period: number) => Math.log(period/2)/Math.log(30)
const render = () => {
  const trace = payload.traces[product+star]
  controls.forEach(b=>b.setAttribute('aria-pressed',String([star,product].includes(b.dataset.value!))))
  byId('best').textContent=trace.peak.toFixed(3)
  byId('summary').textContent=trace.text
  byId('peak').setAttribute('cx',String(8+984*tickIndex(trace.peak)))
  byId('peak').setAttribute('cy',String(246-2.67*trace.score))
  byId('ticks').setAttribute('d',trace.bins.map((z,i)=>
    "M"+(8+(i+.5)/trace.bins.length*984).toFixed(1)+" 246v-"+(2.67*z).toFixed(2)).join(' '))
  const target = byId('bars')
  target.replaceChildren()
  payload.dates[product].forEach((q,i) => {
    const button = document.createElement('button')
    button.type = 'button'
    button.setAttribute('aria-label', q.date + ', cycle ' + q.label + ', flux loss ' + q.loss.toFixed(3) + ' millijanskys')
    button.className = 'relative h-full w-full rounded-sm focus-visible:outline hover:bg-white/10 aria-pressed:bg-white/10'
    const block = document.createElement('span')
    block.className = 'absolute inset-x-[16%] rounded-sm ' + (q.loss>=0?'bg-[#b6d6f7]':'bg-[#ffc178]')
    block.style.height = Math.abs(q.loss)*80+'%'
    block.style.bottom = (18+Math.min(0,q.loss)*80)+'%'
    button.append(block)
    button.addEventListener('click',()=>choose(i))
    target.append(button)
  })
  choose(Number(target.dataset.chosen??'0'))
}
const choose = (index: number) => {
  const target = byId('bars')
  target.dataset.chosen=String(index)
  Array.from(target.children).forEach((b,i)=>b.setAttribute("aria-pressed",String(i===index)))
  const q = payload.dates[product][index]
  byId('sample').textContent = q.date + '  ·  ' + q.images + ' frames  ·  ' + Math.abs(q.loss).toFixed(3) + ' mJy ' + (q.loss > 0?'fainter':'brighter')
}
controls.forEach(b=>b.addEventListener('click',()=>{
  if(b.dataset.type==='star') star=b.dataset.value!
  else product=b.dataset.value!
  render()
}))
byId('exception').addEventListener('click',()=>choose(9))
byId('first').addEventListener('click',()=>choose(0))
render()
