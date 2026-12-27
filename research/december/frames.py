import json
from pathlib import Path
d=json.loads(Path('panels.json').read_text())
ink='#f5f3ee'
lime='#d5f59e'
slate='#aebed1'
orange='#ffbc84'
def field(p,day):
 out=[f'<svg viewBox="0 0 440 184" role="img" aria-label="December {day}. The same four adjacent pixels near A fade. The strongest loss is at column 6, row 7.">']
 for i,row in enumerate(p['pix']):
  for j,val in enumerate(row):
   x=8+j*27;y=12+(5-i)*27
   bg=tuple(int(a+(b-a)*min(1,abs(val)/11)**.65) for a,b in zip((27,38,55),(213,245,158) if val>0 else (238,140,80)))
   fill='#%02x%02x%02x'%bg
   out.append(f'<rect x="{x}" y="{y}" width="26" height="26" rx="2" fill="{fill}"><title>Column {j+3}, row {i+4}. Loss {val:+.2f} e⁻/s</title></rect>')
 out.append('<rect x="88.5" y="65.5" width="54" height="54" fill="none" stroke="#ffffff" stroke-width="1.2"/>')
 for tag,tagx,tagy in [('B',38,56),('A',176,51)]:
  x=8+(d[tag][0]-2.5)*27;y=12+(9.5-d[tag][1])*27
  out.append(f'<path d="M {x:.2f} {y:.2f} L {tagx} {tagy}" stroke="#0a0e16" stroke-width="3"/>')
  out.append(f'<path d="M {x:.2f} {y:.2f} L {tagx} {tagy}" stroke="white" stroke-width="1.25"/><circle cx="{x:.2f}" cy="{y:.2f}" r="4.5" fill="#0a0e16" stroke="white" stroke-width="1.75"/><circle cx="{tagx}" cy="{tagy}" r="12" fill="#0a0e16"/><text x="{tagx}" y="{tagy+5}" font-weight="600" font-size="15" text-anchor="middle" fill="white">{tag}</text>')
 out.append(f'''<g transform="translate(226 35)" fill="{slate}" font-size="17">
<text>Four-pixel loss</text><text y="47" font-size="46" fill="{lime}" letter-spacing="-1.2">{p['loss']:.2f}<tspan dx="8" font-size="21" letter-spacing="0">e⁻/s</tspan></text>
<text y="84" fill="{ink}">{p['n']} of {p['total']} frames</text><text y="107">near the center</text></g></svg>''')
 return ''.join(out)
def plot(p,day):
 out=[f'<svg viewBox="0 0 440 238" role="img" aria-label="December {day}. A drop in relative flux spans the predicted center. See data download below.">']
 x=lambda t:234+28*t
 y=lambda v:87+v*2.37
 out.append('<g font-size="15" fill="#b5c4d6" text-anchor="end">')
 out.append(f'<rect fill="{lime}" opacity=".045" x="{x(-1.68):.2f}" width="{28*3.36:.2f}" y="23" height="170"/>')
 for val in [-20,0,20,40]:
  out.append(f'<path d="M 44 {y(val):.1f} h380" stroke="#8296a9" opacity="{.8 if val==0 else .26}"/><text x="37" y="{y(val)+5:.1f}">{-val:+d}</text>'.replace('>+0<','>0<'))
 out.append(f'<path d="M 234 23 v170" stroke="{orange}" stroke-dasharray="4 4"/><text x="234" y="16" fill="{orange}" text-anchor="middle">Predicted</text>')
 out.append('<text x="45" y="16" text-anchor="start">e⁻/s</text>')
 for t in range(-6,7,2):
  out.append(f'<text x="{x(t)}" y="214" text-anchor="middle">{t:+d}</text>'.replace('>+0<','>0<'))
 out.append('<text x="234" y="235" text-anchor="middle">Hours from prediction</text></g>')
 for t,v,n in p['pts']:
  out.append(f'<circle cx="{x(t):.2f}" cy="{y(v):.2f}" r="3.6" fill="{lime}"><title>{t:+.2f} hours. Change {-v:+.2f} e⁻/s, {n} frames</title></circle>')
 return ''.join(out)+'</svg>'
def mode(i):
 boxes=[];rows=['sample_selection,day_dec_2026,hours_from_prediction,flux_change_electrons_per_second,frames']
 for day,p in zip([11,14],d['panels'][i]):
  boxes.append(f'''<article class="pt-4 border-t border-white/20"><h3 class="text-lg tracking-tight font-medium">December {day}</h3>
{plot(p,day)}<div class="mt-5">{field(p,day)}</div></article>''')
  rows.extend(f"{'all' if i else 'quality_zero'},{day},{t},{-v},{n}" for t,v,n in p['pts'])
 Path('all.csv' if i else 'good.csv').write_text('\n'.join(rows)+'\n')
 return ''.join(boxes)
Path('render.html').write_text(Path('december.in').read_text().replace('__GOOD__',mode(0)).replace('__ALL__',mode(1)))
