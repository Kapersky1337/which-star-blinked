type Assignment = [
  blockedShallow: number,
  blockedDeep: number,
  distanceShallow: number,
  distanceDeep: number,
  frontRadiusShallow: number,
  frontRadiusDeep: number,
]
interface Sector {
  cadence: number
  position: number
  loss: [number, number]
  groups: Record<string, Assignment[]>
}
interface Data {
  sectors: Record<string, Sector>
  apogee: [number, number]
  visits: number
  span: number
}
const get = <T extends HTMLElement = HTMLElement>(id: string): T => {
  const el = document.getElementById(id)
  if (!el) throw new Error(id)
  return el as T
}
const data: Data = JSON.parse(get("numbers").textContent ?? "{}")
const controls = get<HTMLFormElement>("controls")
const cap = get<HTMLInputElement>("limit")
const upper = (percentage: number) => (Math.ceil(percentage * 100) / 100).toFixed(2) + "%"
const lower = (percentage: number) => (Math.floor(percentage * 100) / 100).toFixed(2) + "%"
const share = ([s, d]: Assignment) => 1 / s + 1 / d

function disks(which: "shallow" | "deep" | "hero", distance: number, ratio: number): string {
  const hero = which === "hero"
  const back = 42 / Math.max(1, ratio)
  const front = back * ratio
  const separation = distance * back
  const cx = (160 + back - front - separation) / 2
  const fx = cx + separation
  const bright = which === "deep" ? "#81d8d4" : "#cdf58c"
  const label = hero
    ? 'aria-hidden="true"'
    : `role="img" aria-label="Geometric illustration of the ${which} eclipse. The hatched region is the hidden part of the star behind."`
  const colour = which === "deep" ? "#2c8d89" : "#8cb155"
  const frontDisc = `cx="${fx}" cy="51" r="${front}"`
  const backDisc = `cx="${cx}" cy="51" r="${back}"`
  const sky = hero ? "" : '<rect width="160" height="102" rx="6" fill="#0c3035"/>'
  const hidden = hero
    ? ""
    : `<circle clip-path="url(#disc-${which})" ${frontDisc} fill="url(#hatch-${which})"/>`
  return `<svg ${label} width="100%" viewBox="0 0 160 102" class="${hero ? "" : "mt-3 max-w-[18rem] mx-auto"}">
    <defs>
      <radialGradient id="sun-${which}" cx="48%" cy="46%" r="54%">
        <stop offset="0" stop-color="#feffdc"/>
        <stop offset=".75" stop-color="${bright}"/>
        <stop offset="1" stop-color="${colour}"/>
      </radialGradient>
      <clipPath id="disc-${which}"><circle ${backDisc}/></clipPath>
      <pattern id="hatch-${which}" patternUnits="userSpaceOnUse" width="4" height="4" patternTransform="rotate(35)">
        <path d="M0 0V4" stroke="${bright}" stroke-width="1.7"/>
      </pattern>
    </defs>
    ${sky}
    <circle ${backDisc} fill="url(#sun-${which})"/>
    <circle ${frontDisc} fill="${hero ? "#103a3e" : "#0c3035"}" stroke="#588685" stroke-width=".85"/>
    ${hidden}
  </svg>`
}

function render() {
  const options = new FormData(controls)
  const sector = data.sectors[String(options.get("sector"))]
  const group = sector.groups[String(options.get("minutes"))]
  const loss = cap.valueAsNumber / 100
  const best = group.reduce((largest, row) => (share(row) > share(largest) ? row : largest))
  const [s, d, ds, dd, rs, rd] = best
  const limit = loss * share(best)
  const label = upper(limit)
  const capText = loss.toFixed(2) + "%"
  cap.setAttribute("aria-valuetext", capText)
  get("cap").textContent = capText
  get("answer").textContent = label
  get("brief").textContent = "Pair limit " + label + ". "
  get("pair").textContent = label
  get("position").textContent = (100 * sector.position).toFixed(2) + "%"
  get("pair-bar").style.width = limit + "%"
  get("position-bar").style.width = 100 * sector.position + "%"
  get("measured").textContent =
    "The two samples lost " +
    (100 * sector.loss[0]).toFixed(3) +
    "% and " +
    (100 * sector.loss[1]).toFixed(3) +
    "% of the total light."
  get("cadence").textContent = sector.cadence + " minutes per sample"
  get("eclipses").innerHTML = disks("hero", ds, rs)
  get("shallow-sky").innerHTML = disks("shallow", ds, rs)
  get("deep-sky").innerHTML = disks("deep", dd, rd)
  get("shallow-loss").textContent = "At least " + lower(100 * s) + " of the rear star’s light is blocked"
  get("deep-loss").textContent = "At least " + lower(100 * d) + " of the rear star’s light is blocked"
  get("reverse").textContent =
    "If the pair supplied 90% of the total light, one dip would have blocked at least " +
    lower(90 / share(best)) +
    " of the total. The larger measured loss was " +
    (100 * sector.loss[1]).toFixed(3) +
    "%."
  get("sum").textContent =
    "With each dip capped at " +
    capText +
    ", the two stars together can supply at most " +
    label +
    " of the total light."
}
get("spectra").textContent =
  "Two infrared spectra of B nearly agree. SDSS measured radial velocities of +" +
  data.apogee[0].toFixed(2) +
  " km/s in 2021 and +" +
  data.apogee[1].toFixed(2) +
  " km/s in 2023. The first visit’s targeting flags are uncertain."
get("gaia").textContent =
  "Across " +
  data.visits +
  " visits, Gaia’s highest and lowest reported velocities for B differed by " +
  data.span.toFixed(2) +
  " km/s. That observed range includes measurement noise."
controls.addEventListener("input", render)
get("reset-defaults").addEventListener("click", () => {
  controls.reset()
  render()
})
window.addEventListener("pageshow", render)
render()
