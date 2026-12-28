"""Continuous position/orientation check for Gaia projected ideal point-pair transfer.
Zeel Patel, a researcher
Input visits.csv of the January 3 target analysis. Pure NumPy.
This stress test permits a distinct 30% to 70% flux split per visit, even per mode.
Bounds rely on the equal-shape, shift-invariant, static two-source model.
This uses floating point with conservative padding, without directed rounding.
"""
from pathlib import Path
import csv
import numpy as np

def load(file):
    with Path(file).open() as f:
        rows = list(csv.DictReader(f))
    return np.array([[float(r[k]) for k in 'theta step_mas log12 log13 log14'.split()] for r in rows])

def sin2bounds(a,b):
    # Extrema occur at interval endpoints or integer multiples of pi/2.
    x,y=np.sin(a)**2,np.sin(b)**2
    lo,hi=np.minimum(x,y),np.maximum(x,y)
    lo=np.where(np.ceil(a/np.pi)<=np.floor(b/np.pi),0,lo)
    hi=np.where(np.ceil(a/np.pi-.5)<=np.floor(b/np.pi-.5),1,hi)
    return np.maximum(0,lo-1e-11),np.minimum(1,hi+1e-11)

def bound(data,boxes,modes,frac=.3,upper=.5):
    # Each box spans [r1,r2] in mas and [u,v] in degrees.
    t,step=data[:,:2].T
    r1,r2,u,v=boxes.T[:,:,None]
    alpha=np.abs((.5*(u+v)-t+90)%180-90)
    low=np.cos(np.deg2rad(np.minimum(90,alpha+.5*(v-u))))
    high=np.cos(np.deg2rad(np.maximum(0,alpha-.5*(v-u))))
    a=np.maximum(0,np.pi*r1*low/(18*step)-1e-11)
    b=np.pi*r2*high/(18*step)+1e-11
    nlo,nhi=sin2bounds(a,b)
    vals=[]
    with np.errstate(divide='ignore'):
        for m in modes:
            dlo,dhi=sin2bounds(m*a,m*b)
            # The ratio has derivative in c with sign independent of c.
            # Therefore for fixed numerator/denominator sine bounds, use endpoints.
            cs=[4*frac*(1-frac),4*upper*(1-upper)]
            xlo=.5*np.minimum(*[np.log1p(-c*nhi)-np.log1p(-c*dlo) for c in cs])-data[:,m]
            xhi=.5*np.maximum(*[np.log1p(-c*nlo)-np.log1p(-c*dhi) for c in cs])-data[:,m]
            # For interval-valued measurements, minimising variance over all
            # choices and intercepts is the same as minimising mean square
            # distance from an intercept to these intervals. This convex function
            # has a root of its derivative between min and max of lower bounds.
            # Enclose the root by bisection. Distances to that enclosure are
            # lower bounds on distances to the common optimising intercept.
            left=xlo.min(axis=1,keepdims=True)
            right=xlo.max(axis=1,keepdims=True)
            for _ in range(24):
                mid=(left+right)*.5
                increase=(np.clip(mid,xlo,xhi)-mid).sum(axis=1,keepdims=True)>0
                left,right=np.where(increase,mid,left),np.where(increase,right,mid)
            dist=np.maximum(np.maximum(xlo-right,left-xhi),0)
            vals.append(np.mean(dist*dist,axis=1)**.5)
    return np.array(vals).T

def audit(data,r1,r2,modes,threshold=.05,frac=.3,upper=.5,depth=9):
    boxes=np.array([(r,r+10,pa,pa+10) for r in np.arange(r1,r2,10.) for pa in np.arange(0,180,10.)])
    assert boxes[:,1].max()==r2
    passed=[]
    for _ in range(depth+1):
        vals=np.vstack([bound(data,b,modes,frac,upper) for b in np.array_split(boxes,max(1,len(boxes)//128))])
        scores=vals.max(axis=1)
        ok=scores>threshold
        passed.append(np.column_stack([boxes[ok],np.array(modes)[vals.argmax(1)[ok]],scores[ok]]))
        if np.all(ok):
            break
        bad=boxes[~ok]
        if len(bad)>1500 or _==depth:
            return None,bad[np.argmin(scores[~ok])],scores.min()
        l,h,a,b=bad.T
        m=(l+h)/2
        c=(a+b)/2
        boxes=np.vstack([np.column_stack([i,j,k,w]) for i,j in [(l,m),(m,h)] for k,w in [(a,c),(c,b)]])
    passed=np.vstack(passed)
    assert np.isclose(np.sum((passed[:,1]-passed[:,0])*(passed[:,3]-passed[:,2])), 180*(r2-r1))
    return passed,None,None

def replay(path):
    data=load(path)
    print('N and observed RMS for modes 2, 3, 4',len(data),data[:,2:].std(axis=0))
    # Post hoc sensitivity checks. Each band's q can vary independently
    # across modes and visits within that band. The union covers all
    # static q values. No assumption of independent modes or scans.
    bands=[
      ([3,2],.05,[.3,.5]),
      ([3,2,4],.075,[.3,.5]),
      ([3,2],.025,[.15,.165,.195,.225,.255,.285,.30]),
      ([3,2],.02,[.12,.13,.14,.15]),
      ([3,2,4],.035,[.15,.15375,.16125,.16875,.18375,.21375,.24375,.27375,.30]),
      ([3,2,4],.025,[.12,.12375,.1303125,.14015625,.15])]
    for modes,threshold,edges in bands:
        sections=[]
        for low,high in zip(edges[:-1],edges[1:]):
            block,bad,val=audit(data,100,300,modes,threshold,low,high)
            if block is None:
                raise ValueError('Coverage unresolved',modes,low,high,bad,val)
            sections.append(block)
        passed=np.vstack(sections)
        print('Modes',modes,'q',edges[0],edges[-1],'RMS above',threshold,
              'boxes',len(passed),'lowest bound',passed[:,5].min())

if __name__=='__main__':
    import sys
    replay(sys.argv[1] if len(sys.argv)>1 else 'visits.csv')
