"""Independent measurement of Sector 111 for follow-up scheduling. Diagnostics only."""
import sys, os, csv
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
sys.dont_write_bytecode=True
here=Path.cwd()
os.chdir('../prf')
sys.path.insert(0,os.getcwd())
from model import t, a, good, events, registration, diff, prf, A,B, plane, rr, blur
os.chdir(here)

def fit(x,y,shape,loss="soft_l1",init=None):
    # x is measured in hours, zero at each preexisting prediction
    # Gaussian is generalized to fit both peaked and rounded bottoms.
    outside=y[abs(x)>3.6]
    typical=np.median(np.abs(outside-np.median(outside)))*1.4826
    if init is None:
        base=np.median(outside)
        depth=base-np.median(y[abs(x)<.75])
        init=[base,0.,max(0.1,depth),0.,2.8 if shape=='trapezoid' else 1.2,.85 if shape=='trapezoid' else 2.]
    def calc(p):
        level,slope,amp,shift,w,k=p
        r=np.abs(x-shift)/w
        dip=np.clip((1-r)/k,0,1) if shape=='trapezoid' else np.exp(-.5*r**k)
        return level+slope*x-amp*dip
    lo=[-np.inf,-np.inf,0.,-.75,1.5 if shape=='trapezoid' else .5,.1 if shape=='trapezoid' else 1.]
    hi=[np.inf,np.inf,np.inf,.75,4. if shape=='trapezoid' else 2.25,1. if shape=='trapezoid' else 5.]
    r=least_squares(lambda p:(calc(p)-y)/max(typical,.01),init,bounds=(lo,hi),loss=loss,max_nfev=250)
    assert r.success
    return r.x,calc(r.x)

def series(c):
    mask=rr<=3.5
    delta=registration(diff(c)[1])
    b=B+delta
    q=prf(A+delta)[mask]
    center=prf(b)[mask]
    dx,dy=[(prf(b+step)-prf(b-step))[mask]/.02 for step in (.01*np.eye(2))]
    seeing=prf(b,blur)[mask]-center
    m=good&(np.abs(t-c)<.46)
    for name,extra in (('pair',[]),('pointing',[dx,dy]),('pointing_width',[dx,dy,seeing])):
        cols=np.column_stack([plane(mask),center,*extra,q])
        z=a[m][:,mask]@np.linalg.pinv(cols)[-1]
        yield name,24*(t[m]-c),z
    y=a[m,6:8,6:8].sum(axis=(1,2))-4*np.median(a[m][:,rr>4.5],axis=1)
    yield 'square',24*(t[m]-c),y

def save(name,rows):
    with open(name,'w') as f:
        w=csv.DictWriter(f,list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def projections(name,shallow,deep):
    old=list(csv.DictReader(open('individual.csv')))
    E=np.array([{6:0,33:36,87:109}[int(z['sector'])] for z in old]+[144,144])
    D=np.array([z['label']=='deep' for z in old]+[False,True])
    Y=np.array([float(z['shift_min']) for z in old]+[shallow,deep])
    M=np.column_stack((D,~D,E))
    result={}
    for mode,m in [('joint',np.ones(len(E),bool)),('deep',D),('newdeep2x',(E==144)&D),('shallow_tied',~D|(E==144))]:
        weight=np.where(m,2.,1.) if mode=='newdeep2x' else m.astype(float)
        beta=np.linalg.lstsq(M*weight[:,None],Y*weight,rcond=None)[0]
        result[mode]=beta[0]+145*beta[2]
    return dict(test=name,shallow_min=shallow,deep_min=deep,**result)

rows=[]
limits=[]
projs=[]
for kind,c in events.items():
    for name,x,y in series(c):
        for shape in ['generalized','trapezoid']:
            for span in [.30,.38,.46]:
                m=np.abs(x)<24*span
                for loss in ['linear','soft_l1']:
                    p,expected=fit(x[m],y[m],shape,loss)
                    _,_,amp,mid,w,k=p
                    label=f'{name}_{shape}_{span}_{loss}'
                    rows.append(dict(event=kind,test=label,offset_min=60*mid,depth=amp,total_hours=2*w if shape=='trapezoid' else '',halfdepth_hours=w*(2-k) if shape=='trapezoid' else 2*w*(2*np.log(2))**(1/k),index=k))
                    if span==.38 and loss=='soft_l1':
                        print(kind,label,round(60*mid,1),round(amp,1),round(w,2),round(k,2),flush=True)
                    if kind=='deep':
                        shallow=next(z for z in rows if z['event']=='shallow' and z['test']==label)
                        projs.append(projections(label,shallow['offset_min'],60*mid))
                    if name=='pointing_width' and span==.38 and shape=='generalized' and loss=='soft_l1':
                        for i in range(len(expected)):
                            zz=fit(x[m],expected+np.roll(y[m]-expected,i),shape,loss,p)[0]
                            limits.append(dict(kind=kind,step=i,offset_min=60*zz[3]))
save('newcenters.csv',rows)
save('shiftcheck.csv',limits)
save('projects.csv',projs)
for label in ['shallow','deep']:
    for what,v in [('fit choices',[z['offset_min'] for z in rows if z['event']==label]),('residuals',[z['offset_min'] for z in limits if z['kind']==label])]:
        print(label,what,np.percentile(v,[0,2.5,50,97.5,100]))
for key in ('joint','deep','newdeep2x','shallow_tied'):
    print(key,np.percentile([z[key] for z in projs],[0,50,100]))
