type Visit = { angle: number; shift: number; ratio: number }
const data = JSON.parse(document.getElementById("observations")!.textContent!) as Visit[]
const el = (id: string) => document.getElementById(id)!
const slider = el("pa") as HTMLInputElement
const svg = document.querySelector<SVGSVGElement>("#sky")!
const xy = (degrees: number, radius: number) => {
  const angle = degrees * Math.PI / 180
  return [160 - radius * Math.sin(angle), 160 - radius * Math.cos(angle)]
}
const value = (n: number) => (n < -0.0005 ? "−" : n >= 0.0005 ? "+" : "") + Math.abs(n).toFixed(3)
const move = (raw: number) => {
  const phi = Math.round(raw)
  slider.value = String(phi)
  slider.setAttribute("aria-valuetext", String(phi) + " degrees east of north")
  el("bearing").textContent = String(phi) + "°"
  const [x,y] = xy(phi,112)
  el("arm").setAttribute("x2",String(x))
  el("arm").setAttribute("y2",String(y))
  el("point").setAttribute("transform", "translate(" + x + " " + y + ")")
  let error = 0
  data.forEach(({angle,shift,ratio},i) => {
    const model = -5 * ratio * Math.cos((phi - angle) * Math.PI/180)
    el("modeled"+i).textContent = value(model)
    el("mark"+i).style.left = (50 + model*48) + "%"
    error = Math.max(error, Math.abs(model - shift))
  })
  el("err").textContent = error.toFixed(3)
  el("explain").textContent = error <= 0.21657479651917633 ?
    "All three gaps fit inside the gray bands. A source here would be hard to spot." :
    "At least one gap reaches outside the gray band. The model looks different from the data."
  document.querySelectorAll<HTMLButtonElement>("button[data-angle]").forEach(b => {
    b.setAttribute("aria-pressed",String(Number(b.dataset.angle) === phi % 360))
  })
}
slider.addEventListener("input", () => move(Number(slider.value)))
document.querySelectorAll<HTMLButtonElement>("button[data-angle]").forEach(b => {
  b.addEventListener("click", () => move(Number(b.dataset.angle)))
})
const turn = (event: PointerEvent) => {
  const box = svg.getBoundingClientRect()
  const x = box.left + box.width/2 - event.clientX
  const y = box.top + box.height/2 - event.clientY
  if (Math.hypot(x,y)>12) move((Math.atan2(x,y)*180/Math.PI+360)%360)
}
svg.addEventListener("pointerdown", e => {
  if (!e.isPrimary || e.button !== 0) return
  svg.setPointerCapture(e.pointerId)
  turn(e)
})
svg.addEventListener("pointermove", e => {
  if(svg.hasPointerCapture(e.pointerId)) turn(e)
})
move(Number(slider.value))
