interface Signal { bins: (number | null)[], loss: number }
interface Report { events: {width: Signal, box: Signal}[], full: number[], omitted: number[] }
const get = <T extends HTMLElement = HTMLElement>(id: string) => {
  const el = document.getElementById(id)
  if (!el) throw new Error(id)
  return el as T
}
const report: Report = JSON.parse(get("numbers").textContent ?? "{}")
const simple = get<HTMLInputElement>("simple")
const omit = get<HTMLInputElement>("omit")
const delta = get<HTMLInputElement>("delta")
const signed = (n: number) => String(n).replace("-", "−")
const text = (x: number, y: number, label: string, fill: string, anchor = "middle") =>
  `<text x="${x}" y="${y}" text-anchor="${anchor}" fill="${fill}" font-size="12">${label}</text>`
const svg = (w: number, h: number, desc: string, markup: string) =>
  `<svg viewBox="0 0 ${w} ${h}" width="100%" role="img" aria-label="${desc}">${markup}</svg>`
const labels = ["04 Dec · Half-period test", "11 Dec · Shallow dip", "14 Dec · Deep dip"]
const field = get("observations")
function drawNights() {
  const w = Math.max(220, field.clientWidth), inset = 32
  const x = (hours: number) => inset + (hours+8)*(w-inset-15)/16
  const y = (loss: number) => 82-loss
  const pale = "#b8d4d4"
  field.innerHTML = report.events.map((event,i) => {
    const s = simple.checked ? event.box : event.width
    const loss = s.loss.toFixed(1)
    const bars = s.bins.map((a,j) => a === null ? "" :
      `<path d="M${x(j/2-7.966)} ${y(a)} H${x(j/2-7.534)}" stroke="#c8f397" stroke-width="3"/>`).join("")
    const grid = [60,30,0,-30].map(v =>
      text(24,y(v)+4,signed(v),pale,"end")+
      `<path d="M${x(-8)} ${y(v)} H${x(8)}" stroke="#aac9c7" stroke-opacity="${v===0?.6:.18}"/>`).join("")
    const ticks = [-8,-4,0,4,8].map(h => text(x(h),134,signed(h)+"h",pale)).join("")
    const band = `<rect x="${x(-2.0328)}" width="${x(2.0328)-x(-2.0328)}" height="116" fill="#93cbb9" opacity=".14"/>`
    return `<div><div class="flex flex-wrap justify-between gap-1 text-[15px] font-semibold"><h3>${labels[i]}</h3><span class="text-[#cdf58c] tabular-nums">${loss} e⁻/s</span></div>${svg(w,140,labels[i]+", loss "+loss+" electrons per second",band+grid+bars+ticks)}</div>`
  }).join("")
  get("detail").textContent = simple.checked
    ? "Square aperture. Count light in nine pixels around A and subtract a background estimated in each exposure. The nearby star also contributes."
    : "Two-star fit. Separate both stars and allow for small changes in the bright neighbour’s position and width."
}
function drawProfile() {
  const p = get("profile"), w = Math.max(210,p.clientWidth)
  const d = Number(delta.value), arr = omit.checked ? report.omitted : report.full
  const best = arr[Math.round(4*d)+100]
  get("difference").textContent = (d>0?"+":"")+signed(d)+" s"
  get("residual").textContent = best.toFixed(2)+" min"
  const x = (v: number) => 29+(w-48)*(v+25)/50
  const y = (v: number) => 159-v*7.5
  const line = arr.map((v,i)=>x(i/4-25)+","+y(v)).join(" ")
  const grid = [0,5,10,15,20].map(v =>
    text(22,y(v)+4,String(v),"#46636b","end")+
    `<path d="M29 ${y(v)} H${x(25)}" stroke="#d9e4df"/>`).join("")
  const ticks = [-25,-10,0,10,25].map(v => text(x(v),180,signed(v),"#46636b")).join("")
  p.innerHTML=svg(w,195,`A difference of ${d} seconds fits within ${best.toFixed(2)} minutes`,
    grid+ticks+`<polyline points="${line}" stroke="#173b3f" stroke-width="2.5" fill="none"/>
    <path d="M${x(d)} 159 V${y(best)}" stroke="#a3481b" stroke-dasharray="4 3"/>
    <circle cx="${x(d)}" cy="${y(best)}" r="6" fill="#a3481b" stroke="#fff" stroke-width="2"/>`)
}
simple.addEventListener("change",drawNights)
omit.addEventListener("change",drawProfile)
delta.addEventListener("input",drawProfile)
document.querySelectorAll<HTMLButtonElement>("[data-value]").forEach(b=>b.addEventListener("click",()=>{
  delta.value = b.dataset.value ?? "0"
  drawProfile()
}))
window.addEventListener("resize",()=>{drawNights(); drawProfile()})
drawNights()
drawProfile()
