from baseline import *
rows=list(csv.DictReader(open('prffits.csv')))
p=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1080 766" width="1080" height="766" role="img" aria-labelledby="title desc">','<title id="title">Which star dimmed in TESS sector 111?</title>','<desc id="desc">The shallow and deep difference images each place the center of missing flux much closer to TIC 232274475 than to the brighter star. Numerals below give fitted distances, not error bars.</desc>']
ink='#162e3e'; midc='#41576a';teal='#006960'
def box(x,y,w,h,c):p.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{c}"/>')
def text(x,y,s,size=19,c=ink,wt=400,font='Arial, sans-serif',right=False):
 anchor='end' if right else 'start'
 p.append(f'<text x="{x}" y="{y}" fill="{c}" font-size="{size}" font-weight="{wt}" font-family="{font}" text-anchor="{anchor}">{s}</text>')
def line(x0,y0,x,y,c,w=1):
 p.append(f'<path d="M{x0},{y0} L{x},{y}" stroke="{c}" stroke-width="{w}" fill="none"/>')
def color(z):
 stops=[(-.8,(57,93,131)),(0,(15,30,46)),(.5,(79,54,43)),(2,(193,96,57)),(5,(253,182,99)),(10,(255,246,201))]
 return '#'+''.join(f'{round(np.interp(z,[r[0] for r in stops],[r[1][k] for r in stops])):02x}' for k in range(3))
box(0,0,1080,766,'#f9f9f6'); text(54,43,'ZEEL PATEL    /    27 DEC 2026 UTC',16,midc,600)
text(1026,43,'TESS   /   SECTOR 111   /   CAMERA 1   /   CCD 4',16,midc,600,right=True);line(54,60,1026,60,'#bac8cd')
text(54,116,'Two dips, one patch of sky',47,ink,400,'Georgia, serif')
text(54,155,'The missing light falls closer to the fainter star in both windows. Each square is a detector pixel.',21)
for j,(name,c) in enumerate(events.items()):
 x=54+j*510
 y=220
 img=subtract(diff(c)[0])
 row=next(v for v in rows if v['label']==name and v['hw']=='0.0847' and v['r']=='3.0' and v['reg']=='True' and v['model']=='standard')
 text(x,201,name.capitalize()+' dip',22,teal,600)
 text(x+462,201,f'{c:.4f} BTJD',17,midc,right=True)
 # Rows 3 through 9 and columns 1 through 11 at 42 screen units per pixel
 for yy in range(3,10):
  for xx in range(1,12):box(x+42*(xx-1),y+42*(9-yy),42,42,color(img[yy,xx]))
 def xy(a):return x+42*(a[0]-.5),y+42*(9.5-a[1])
 for pos,label,sign in [(A,'A',1),(B,'B',-1)]:
  xi,yi=xy(pos)
  p.append(f'<circle cx="{xi}" cy="{yi}" r="16" stroke="#ffffff" stroke-width="2.1" fill="none"/>')
  line(xi+15*sign,yi-13,xi+51*sign,yi-48,'white',1.5)
  text(xi+61*sign-8,yi-49,label,21,'#ffffff',700)
 fx,fy=xy([float(row['x']),float(row['y'])])
 for u0,v0 in [(0,8),(8,0)]:
  for col,width in [('#102134',5),('#ffffff',2)]:line(fx-u0,fy-v0,fx+u0,fy+v0,col,width)
 text(x,548,'Fitted offset from A',17,midc)
 text(x+457,548,'From B',17,midc,right=True)
 text(x,582,'%.2f pixel'%float(row['offset_A']),25,teal,700)
 text(x+457,582,'%.2f pixels'%float(row['offset_B']),25,ink,700,right=True)
text(54,627,'A   TIC 232274475     /     B   TIC 232274485     /     +   fitted source of dimming',19,ink,600)
for i in range(179):box(55+i*2,653,2.1,14,color(-.8+i/178*10.8))
text(431,667,'−0.8 to 10 electrons per second, baseline minus event',18,midc)
text(54,706,'Offsets are fits, not error bounds. Other blends closer to A could still contribute. Both panels use detector axes.',17,midc)
text(54,739,'NASA TESS via MAST and TESSCut. Instrument response from the mission archive. Independent analysis with computational assistance.',15,midc)
Path('two-dips.svg').write_text(''.join(p)+'</svg>')
