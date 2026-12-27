"""Equal weighting by night and tests on the four reference images of each event."""
from reduce import l,amplitude,np
from pick import read,z
from itertools import product
frames=[l.frame(r) for r in read('sources.csv')]
labels={v['expid']:v['filefracday'][:8] for v in read(z/'comparisons/archive/A.csv')}
signal=[];counter=[];night=[];records=[]
for a in frames:
 if a['id']!=a['event']:continue
 name=labels[a['id']];night.append(name)
 group=[b for b in frames if b['event']==a['id'] and b is not a]
 parts=[l.difference(a,b,'A','CD',5) for b in group]
 signal.append(np.mean(parts,axis=0))
 blank=[np.mean([l.difference(b,q,'A','CD',5) for q in group if q is not b],axis=0) for b in group]
 counter.append(blank)
 print(name,a['band'],np.round([amplitude(parts)]+[amplitude([p]) for p in blank],4))
 d=signal[-1][0]
 print('signal range',d[l.core].min(),d[l.core].max())
ids=sorted(set(night))
by=[np.mean([p for name,p in zip(night,signal) if name==dd],0) for dd in ids]
def add(name,items):
 row=dict(selection=name,fixed=amplitude(items),**l.collect(items));records.append(row);print(row)
add('equal nights',by)
for i,dd in enumerate(ids):
 add(dd,[by[i]])
 add('omit '+dd,by[:i]+by[i+1:])
l.save('nights.csv',records)
core=l.core
ss=np.array(counter)[:,:,:,core]
u=np.array([np.mean([ss[i,j] for i,j in enumerate(inds)],axis=0) for inds in product(range(4),repeat=5)])
amp=np.sum(u[:,0]*u[:,1],1)/np.sum(u[:,1]**2,1)
print('reference combinations',len(amp),'range',amp.min(),amp.max())
l.save('reference-mixes.csv',[dict(choice=''.join(map(str,ix)),fixed=x) for ix,x in zip(product(range(4),repeat=5),amp)])
