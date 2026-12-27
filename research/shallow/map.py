"""Make two measured sky maps from the same cross-convolution procedure."""
from reduce import l,np,read,z,here
from pathlib import Path
import csv,sys
def stack(source,folder,red):
 l.FRAMES=folder
 fr=[l.frame(q) for q in read(source)]
 out=[]
 for a in fr:
  if a['event']!=a['id'] or (red and a['band']!='r'):continue
  refs=[b for b in fr if b['event']==a['id'] and b is not a]
  assert len(refs)==4
  out.append(np.mean([l.difference(a,b,'A','CD',5) for b in refs],axis=0))
 print('exposures',len(out),l.collect(out))
 return np.mean(out,axis=0)[0]
def tiles(m,x,heading,desc):
 # 33 cells, each half an arcsecond wide. North up and east left.
 sub=m[16:49,16:49][::-1,::-1]
 peak=np.max(np.abs(sub))
 print(heading,peak)
 a=[f'<g transform="translate({x} 0)"><text x="0" y="28" font-size="26" fill="#f6f5ef">{heading}</text><text x="0" y="54" font-size="22" fill="#bacee0">{desc}</text><g transform="translate(0 74)">']
 for i,row in enumerate(sub):
  for j,value in enumerate(row):
   w=min(1,abs(value)/peak)**.65
   rgb=[round((1-w)*p+w*q) for p,q in zip((12,21,33),(213,245,158) if value>=0 else (255,171,107))]
   a.append(f'<rect shape-rendering="crispEdges" x="{10*j}" y="{10*i}" width="10" height="10" fill="#{bytes(rgb).hex()}"/>')
 a+=['<circle cx="165" cy="165" r="36" stroke="#fff" stroke-dasharray="4 4" fill="none" stroke-width="1.6"/>','<g stroke="#fff" stroke-width="1.4" fill="none"><path d="M160 165h10 M165 160v10" stroke="#0a0e16" stroke-width="3"/><path d="M160 165h10 M165 160v10"/><circle cx="257.86" cy="111.52" r="9"/></g>', '<path d="M241 296h60" stroke="#fff" stroke-width="2"/><text x="270" y="285" text-anchor="middle" font-size="18" fill="#fff">3″</text></g></g>']
 return ''.join(a)
def main():
 deep=stack(z/'centroid/sources.csv',Path(sys.argv[1]) if len(sys.argv)>1 else z/'frames',True)
 shallow=stack(here/'sources.csv',here/'frames',False)
 rows=[]
 for i in range(16,49):
  for j in range(16,49):rows.append(dict(east_arcsec=l.X[i,j],north_arcsec=l.Y[i,j],deep=deep[i,j],shallow=shallow[i,j]))
 l.save('map.csv',rows)
 s='<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 700 404" font-family="Arial,sans-serif"><title>The center cross marks TIC 232274475. Both difference stacks peak near the cross.</title><rect width="700" height="404" fill="#0a0e16"/>'
 s+=tiles(deep,0,'Deeper window','3 red images')+tiles(shallow,370,'Shallower window','2 red and 3 green images')+'</svg>'
 Path('map.svg').write_text(s+'\n')
if __name__=='__main__':main()
