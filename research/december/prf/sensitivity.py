"""Exploratory stress tests. Fit nuisance templates for drift and seeing of the much brighter star B."""
from controls import *
def stress(img,ref,k,r=3.5):
 dlt=registration(ref)
 pos=B+dlt
 h=.01
 mask=rr<=r
 y=img[mask]
 bg=plane(mask)
 p=prf(pos)
 dx=prf(pos+[h,0])-prf(pos-[h,0])
 dy=prf(pos+[0,h])-prf(pos-[0,h])
 L=[p[mask],dx[mask],dy[mask],(prf(pos,blur)-p)[mask]]
 M=np.column_stack([bg]+L[:k])
 base=np.eye(len(y))-M@np.linalg.pinv(M)
 b=base@y
 q=prf(A+dlt)[mask];v=base@q
 scale=(v@b)/(v@v)
 fit=np.column_stack([M,q])
 z=np.linalg.lstsq(fit,y,rcond=None)[0]
 def cost(x):
  temp=base@prf(x+dlt)[mask]
  return b-temp*((temp@b)/(temp@temp))
 sol=least_squares(cost,A,bounds=(A-.9,A+.9))
 return dict(terms=k,lossA=scale,lossB=z[3],base_rms=np.mean(b*b)**.5,post_rms=np.mean((b-scale*v)**2)**.5,noise_scale=1/np.linalg.norm(v),**distance(sol.x))
if __name__=='__main__':
 rows=[]
 for n,c in events.items():
  for quality,mask in [('nominal',good),('all',valid)]:
   img,ref,_=diff(c,mask=mask)
   for k in [1,3,4]:
    z=stress(img,ref,k)
    rows.append(dict(label=n,quality=quality,**z))
    print(n,quality,k,np.round([z[m] for m in ['lossA','lossB','base_rms','post_rms','offset_A','offset_B']],3))
 save('sensitivity',rows)
 s=[]
 for c,img,ref,counts,sep in controls():
  for k in [1,3,4]:
   z=stress(img,ref,k)
   s.append(dict(center=c,separate=sep,**z))
 save('sensitivity_nulls',s)
 for k in [1,3,4]:
  print('A null loss',k,stats([r['lossA'] for r in s if r['terms']==k]))
