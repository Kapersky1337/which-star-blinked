from pathlib import Path
import csv,json,math
base=Path('head.html').read_text()+Path('body.html').read_text()
def line(phi,r,s):
    t=math.radians(phi)
    return f'<line x1="{160-r*math.sin(t):.3f}" y1="{160-r*math.cos(t):.3f}" x2="{160-s*math.sin(t):.3f}" y2="{160-s*math.cos(t):.3f}"/>'
scans=''
data=[]
rows=''
for i,row in enumerate(list(csv.DictReader(Path('../../research/motion/trials.csv').open()))[:3]):
    assert row['star']=='A' and row['model']=='main'
    phi=float(row['angle'])
    loss=float(row['loss'])
    val=float(row['shift_mas'])
    assert 0<val<.15
    scatter=float(row['p95_abs'])
    data.append(dict(angle=phi,shift=val,ratio=loss/(1-loss)))
    scans+=line(phi,-126,126)
    rows+=f'''<div class="mt-3">
    <div class="relative h-8" aria-hidden="true">
    <span class="absolute w-[96%] left-[2%] h-px top-1/2 bg-[#8496aa]"></span>
    <span class="absolute top-1 bottom-1 bg-[#8896aa]/25" style="left:{50+48*(val-scatter):.5f}%;width:{96*scatter:.5f}%"></span>
    <span class="absolute h-6 w-px top-1 left-1/2 bg-white/40"></span>
    <span class="absolute rounded-full top-1/2 -translate-1/2 h-3 w-3 bg-[#d5f59e]" style="left:{50+48*val:.5f}%"></span>
    <span id="mark{i}" class="absolute top-1/2 -translate-1/2 rotate-45 h-3 w-3 bg-[#ffc178] border border-[#0a0e16]"></span>
    </div>
    <div class="text-sm tabular-nums mt-1 flex flex-wrap gap-2 justify-between">
    <span>Visit {i+1} · {loss*100:.1f}% loss</span>
    <div class="flex gap-3 font-medium">
    <span class="text-[#d5f59e]"><span class="sr-only">Measured </span>+{val:.3f}</span>
    <span class="text-[#ffc178]"><span class="sr-only">Model </span><span id="modeled{i}"></span></span>
    </div></div></div>'''
ticks=''.join(line(a,115,122 if a%30==0 else 118) for a in range(0,360,5))
out=base.replace('__SCANS__',scans).replace('__TICKS__',ticks).replace('__ROWS__',rows).replace('__DATA__',json.dumps(data))
assert chr(8212) not in out
Path('render.html').write_text(out)
