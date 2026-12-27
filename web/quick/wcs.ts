// Sky to pixel for two-axis equatorial FITS images. Coordinates are in degrees.
// FITS projection conventions https://fits.gsfc.nasa.gov/registry/tpvwcs/tpv.html
// https://fits.gsfc.nasa.gov/registry/sip.html
type Header = Readonly<Record<string, string | number | boolean>>
type Point = { x: number, y: number }
type Term = { weight: number, i: number, j: number, radial?: number }
type Axes = [Term[], Term[]]
const rad = Math.PI / 180

function numeric(h: Header, key: string, fallback?: number): number {
  const v = h[key]
  if (v === undefined && fallback !== undefined) return fallback
  if (typeof v !== 'number' || !Number.isFinite(v)) throw new Error('Missing or invalid FITS value for ' + key + '.')
  return v
}

function word(h: Header, key: string, fallback = ''): string {
  const value = h[key]
  if (value === undefined) return fallback
  if (typeof value !== 'string') throw new Error('Invalid FITS value for ' + key + '.')
  return value.trim().toUpperCase()
}

function solve(a: number, b: number, c: number, d: number, x: number, y: number): Point {
  const det = a*d - b*c
  const scale = Math.max(Math.abs(a), Math.abs(b), Math.abs(c), Math.abs(d))
  if (!Number.isFinite(det) || Math.abs(det) <= 1e-12*scale*scale) throw new Error('Singular WCS transform.')
  return { x: (d*x-b*y)/det, y: (a*y-c*x)/det }
}

// One polynomial axis and its partial derivatives in the original x,y order.
function evaluate(terms: Term[], x: number, y: number) {
  let value = 0, dx = 0, dy = 0
  for (const { weight: w, i, j, radial } of terms) {
    if (radial) {
      const r = Math.hypot(x, y)
      value += w * r**radial
      const slope = r === 0 ? 0 : w * radial * r**(radial-2)
      dx += x*slope
      dy += y*slope
    } else {
      value += w * x**i * y**j
      if (i) dx += i * w * x**(i-1) * y**j
      if (j) dy += j * w * x**i * y**(j-1)
    }
  }
  return { value, dx, dy }
}

function invert([u,v]: Axes, target: Point, tolerance: number): Point {
  let {x,y} = target
  for (let k = 0; k < 16; k++) {
    const a = evaluate(u,x,y), b = evaluate(v,x,y)
    const rx = a.value - target.x, ry = b.value - target.y
    const step = solve(a.dx,a.dy,b.dx,b.dy,rx,ry)
    if (Math.max(Math.abs(rx),Math.abs(ry),Math.abs(step.x),Math.abs(step.y)) <= tolerance) return {x,y}
    x -= step.x
    y -= step.y
  }
  throw new Error('The image distortion correction did not converge.')
}

function tpv(h: Header): Axes {
  const axes: Axes = [[],[]]
  for (const axis of [0,1] as const) {
    let n = 0
    function term(i: number, j: number, radial = 0) {
      const weight = numeric(h, 'PV'+(axis+1)+'_'+n, n === 1 ? 1 : 0)
      if (weight) axes[axis].push({ weight, i: axis ? j : i, j: axis ? i : j, radial })
      n++
    }
    // The second axis uses eta before xi. Odd powers have an additional radius term.
    for (let degree = 0; degree <= 7; degree++) {
      for (let j = 0; j <= degree; j++) term(degree-j,j)
      if (degree%2) term(0,0,degree)
    }
  }
  return axes
}

function sip(h: Header, keys: string[]): Axes {
  const axes: Axes = [[{weight:1,i:1,j:0}],[{weight:1,i:0,j:1}]]
  for (const [axis, prefix] of [[0,'A'],[1,'B']] as const) {
    const order = numeric(h,prefix+'_ORDER')
    if (!Number.isInteger(order) || order < 2 || order > 9) throw new Error('Unsupported SIP polynomial order.')
    for (const key of keys) {
      if (!key.startsWith(prefix+'_') || key === prefix+'_ORDER' || key === prefix+'_DMAX') continue
      const match = /^[AB]_(\d)_(\d)$/.exec(key)
      if (!match) throw new Error('Malformed SIP coefficient.')
      const i = Number(match[1]), j = Number(match[2]), weight = numeric(h,key)
      if (i+j > order || (weight && i+j < 2)) throw new Error('Invalid SIP coefficient order.')
      if (weight) axes[axis].push({weight,i,j})
    }
  }
  // AP and BP are optional approximations. Invert the forward map itself.
  return axes
}

export function project(header: Header, ra: number, dec: number): Point {
  const h = header, keys = Object.keys(h)
  const u = word(h,'CTYPE1'), v = word(h,'CTYPE2')
  const kind = u.slice(5)
  if (u !== 'RA---'+kind || v !== 'DEC--'+kind || !['TAN','TPV','TAN-SIP'].includes(kind)) {
    throw new Error('Use an equatorial TAN, TAN-SIP or TPV plate solution with RA first.')
  }
  if (numeric(h,'NAXIS',2) !== 2 || numeric(h,'WCSAXES',2) !== 2 ||
      word(h,'CUNIT1','DEG') !== 'DEG' || word(h,'CUNIT2','DEG') !== 'DEG' ||
      !['ICRS','FK5'].includes(word(h,'RADESYS',word(h,'RADECSYS','ICRS'))) ||
      numeric(h,'EQUINOX',2000) !== 2000 || numeric(h,'LONPOLE',180) !== 180 ||
      numeric(h,'CROTA1',0) !== 0 || numeric(h,'CROTA2',0) !== 0) {
    throw new Error('Use a two-dimensional ICRS or J2000 image in degrees without legacy rotation.')
  }
  for (const key of keys) {
    if (/^(CPDIS|CQDIS|D2IM|DET2IM|DP[12]|DQ[12]|PS[12]_)/.test(key) ||
        (/^(A|B|AP|BP)_/.test(key) && kind !== 'TAN-SIP') ||
        (/^PV\d/.test(key) && (kind !== 'TPV' || !/^PV[12]_(\d|[1-3]\d)$/.test(key))) ||
        (/^(PC|CD)\d/.test(key) && !/^(PC|CD)[12]_[12]$/.test(key))) {
      throw new Error('Unsupported or conflicting FITS distortion or matrix keywords.')
    }
  }
  const cd = keys.some(k => /^CD[12]_[12]$/.test(k))
  const pc = keys.some(k => /^PC[12]_[12]$/.test(k))
  if (cd && (pc || numeric(h,'CDELT1',1) !== 1 || numeric(h,'CDELT2',1) !== 1)) {
    throw new Error('Ambiguous FITS scale or rotation.')
  }
  const sx = cd ? 1 : numeric(h,'CDELT1'), sy = cd ? 1 : numeric(h,'CDELT2')
  const name = cd ? 'CD' : 'PC'
  const a = sx*numeric(h,name+'1_1',cd ? 0 : 1), b = sx*numeric(h,name+'1_2',0)
  const c = sy*numeric(h,name+'2_1',0), d = sy*numeric(h,name+'2_2',cd ? 0 : 1)
  const ra0 = numeric(h,'CRVAL1'), dec0 = numeric(h,'CRVAL2')
  if (!Number.isFinite(ra) || !Number.isFinite(dec) || Math.abs(dec) > 90 || Math.abs(dec0) >= 90 ||
      Math.abs(numeric(h,'LATPOLE',90)) > 90) throw new Error('Invalid sky coordinate or unsupported pole.')
  const da = ((ra-ra0)%360)*rad, d0 = dec0*rad, ds = dec*rad
  const z = Math.sin(ds)*Math.sin(d0)+Math.cos(ds)*Math.cos(d0)*Math.cos(da)
  if (!(z > 1e-12)) throw new Error('The target falls outside this tangent hemisphere.')
  let plane: Point = {
    x: Math.cos(ds)*Math.sin(da)/(z*rad),
    y: (Math.sin(ds)*Math.cos(d0)-Math.cos(ds)*Math.sin(d0)*Math.cos(da))/(z*rad)
  }
  if (kind === 'TPV') plane = invert(tpv(h),plane,1e-12)
  let pixel = solve(a,b,c,d,plane.x,plane.y)
  if (kind === 'TAN-SIP') pixel = invert(sip(h,keys),pixel,1e-8)
  const x = pixel.x + numeric(h,'CRPIX1') - 1, y = pixel.y + numeric(h,'CRPIX2') - 1
  if (!Number.isFinite(x) || !Number.isFinite(y)) throw new Error('Invalid FITS pixel position.')
  return {x,y}
}
