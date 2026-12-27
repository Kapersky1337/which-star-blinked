from model import *
def stats(v):return np.round(np.percentile(v,[0,5,50,95,100]),3)
def controls():
 prior=-1.e6
 for c in np.arange(4371.25,t.max()-.36,.125):
  if min(abs(c-cc) for cc in events.values())<=.60:continue
  test=diff(c)
  if test is None:continue
  img,ref,cnt=test
  if min(cnt[0],cnt[-1])<60 or cnt[1]<55:continue
  independent=c-prior>.72
  if independent:prior=c
  yield c,img,ref,cnt,independent
if __name__=='__main__':
 results=[];nulls=[]
 for c,img,ref,cnt,indep in controls():
  dlt=registration(ref)
  beta,res=fit_pair(img,dlt)
  nulls.append(dict(center=c,separate=indep,npre=cnt[0],n=cnt[1],npost=cnt[2],lossA=beta[0],lossB=beta[1],dx=dlt[0],dy=dlt[1]))
  for i,model in enumerate([primary,blur]):
   for s,loc in [('A',A),('B',B)]:
    for loss in [20.,45.]:
     stamp=img+loss*prf(loc+dlt,model)
     z=freefit(stamp,dlt)
     centroidpos,netloss=centroid(stamp)
     v=distance(centroidpos)
     fixed,_=fit_pair(stamp,dlt)
     alt='B' if s=='A' else 'A'
     results.append(dict(center=c,separate=indep,injected=s,broader=bool(i),loss=loss,free_dist=z['offset_'+s],wrong_free=int(z['offset_'+s]>z['offset_'+alt] or z['ampl']<0),mom_dist=v['offset_'+s],wrong_mom=int(v['offset_'+s]>v['offset_'+alt] or netloss<0),wrong_pair=int(fixed['AB'.index(s)]<=fixed['AB'.index(alt)]),lossA=fixed[0],lossB=fixed[1],**z))
 save('injections',results);save('nulls',nulls)
 for sep in [False,True]:
  tmp=[r for r in nulls if not sep or r['separate']]
  print('separate only',sep,len(tmp))
  for star in 'AB':
   print(star,stats([r['loss'+star] for r in tmp]))
  for loss in [20,45]:
   for s in "AB":
    a=[r for r in results if r['loss']==loss and r['injected']==s and (not sep or r['separate'])]
    print(s,loss,len(a),[sum(r[k] for r in a) for k in ['wrong_free','wrong_mom','wrong_pair']],stats([r['free_dist'] for r in a]))
