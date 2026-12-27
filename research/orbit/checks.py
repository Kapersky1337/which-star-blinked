"""Stress checks for a conditional geometric eccentricity bound."""
from bound import *
from scipy.optimize import minimize_scalar
from scipy.integrate import quad
def overlap(b):return 2*(acos(b)-b*sqrt(1-b*b))/pi
def conditional(hours,depth):
    b=brentq(lambda x:overlap(x)-depth,1/sqrt(2),.999999)
    e0=edge(q)
    R=pi*(hours/24)/period*sqrt((1+e0)/(1-e0))/sqrt(1-b*b)
    return dict(hours=hours,min_loss=depth,b_limit=b,R_limit=R,e_limit=lower(R))
def direct(e,i,w):
    inc=radians(i);ang=radians(w)
    def z2(f):
        r=(1-e*e)/(1+e*cos(f))
        return r*r*(cos(ang+f)**2+cos(inc)**2*sin(ang+f)**2)
    minima=[]
    grid=np.linspace(-pi,pi,721)[:-1]
    y=np.array([z2(v) for v in grid]);step=2*pi/len(y)
    for j in np.where((y<np.roll(y,1))&(y<np.roll(y,-1)))[0]:
        t=grid[j]
        sol=minimize_scalar(z2,bounds=(t-step,t+step),method='bounded',options={'xatol':1e-13})
        minima.append(sol.x)
    if len(minima)!=2:return None
    a,b=minima
    if sin(ang+a)*sin(ang+b)>0:return None
    frac1=quad(lambda f:(1-e*e)**1.5/(1+e*cos(f))**2/(2*pi),a,b,epsabs=1e-12)[0]
    return min(frac1,1-frac1),sqrt(max(z2(a),z2(b)))
def test():
    # Compare projected-ellipse quartic results with a direct true anomaly grid and quadrature.
    rng=np.random.default_rng(27012027)
    n=0;trials=0;err=[];slack=[]
    while n<1000:
        e=rng.uniform(.02,.9);i=rng.uniform(35,90);w=rng.uniform(0,360)
        trials+=1;z=minima(e,i,w)
        if z is None or z[1]>=1-e-.00001:continue
        yy=direct(e,i,w);assert yy is not None
        err.append([abs(z[0]-yy[0]),abs(z[1]-yy[1])])
        slack.append(yy[0]-frac(e,pi/2-max_angle(e,yy[1])))
        n+=1
    y=np.max(err,axis=0)
    print('tested',n,'of',trials,'max phase/size residuals',y,'minimum slack',min(slack))
    assert np.all(y<1e-6) and min(slack)>-1e-7
if __name__=='__main__':
    save('conditional.csv',[conditional(t,d) for t in (6.1,6.5,7,8) for d in (.05,.08,.1)])
    test()
