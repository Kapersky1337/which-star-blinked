from test import *
seed=np.random.default_rng(232274475)
t,f,ids=inp();g=model(t)
lines=line_data(f,20)
ab=sn(lines)
ref=fit(ab,g);print(ref,flush=True)
day=np.floor(t+.5);days,ix=np.unique(day,return_inverse=True)
print('distinct dates',len(days))
firsts=np.array([min(t[day==d]) for d in days])
def run(mode):
 rows=[]
 for j in range(999):
  if mode=='permuted':
   # Retain relative times of spectra from the same day. Exchange the day anchors between clusters.
   times=t-firsts[ix]+seed.permutation(firsts)[ix]
  elif mode=='shifted':
   times=t+seed.uniform(-.5,.5)*v.PERIOD
  r=fit(ab,model(times))
  rows.append(dict(trial=j,**r))
 store(mode,rows)
 print(mode,'equal or larger improvement',sum(z['delta']>=ref['delta'] for z in rows),'of',len(rows),'median',np.median([z['delta'] for z in rows]),flush=True)
print('observations',np.round(g,2),flush=True)
loo=[]
for d in days:
 mask=day!=d
 loo.append(dict(omit_date=int(d),count=sum(~mask),**fit([q[mask] for q in ab],g[mask])))
store('leave_day',loo)
for name in ['K','shift','delta']:print(name,np.percentile([q[name] for q in loo],[0,50,100]))
for i in range(3):
 s=grid(sn(lines[i:i+1]),g)[0]; print('line',i,s[K==ref['K'],G==ref['shift']],s[K==0,G==ref['null_shift']])
for label,k in [('fixed',0),('moving',70)]:
 fake=np.ones_like(f)+seed.normal(0,.035,f.shape)
 drift=-35+k*g
 for lam,w in zip(LAM,WEIGHTS):
  fake-=.45*w*np.exp(-.5*((SPEED*np.log(WAVE[None,:]/lam)-drift[:,None])/20)**2)
 r=fit(sn(line_data(fake,20)),g);print(label,r,flush=True)
 assert abs(r['K']-k)<=5 and abs(r['shift']+35)<=5
for kind in ['permuted','shifted']:run(kind)
