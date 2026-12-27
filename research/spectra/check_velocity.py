"""Independent checks against geometry.py. Run with NumPy and SciPy."""
import csv
import numpy as np
from scipy.optimize import brentq
import geometry
import velocity as v

# Evaluate one full 20.15665 day cycle at 901 interior times plus both nominal conjunctions.
dt=np.r_[np.linspace(-8,12,901),0.,geometry.gap]
model=v.relative_rv(v.EPOCH+145*geometry.period+dt)
report=[]
for row,rv in zip(v.ROWS,model):
    e,w,c=float(row['e']),np.radians(float(row['omega_deg'])),np.cos(np.radians(float(row['inc_deg'])))
    p=[float(row['short_shift']),float(row['gap_shift']),e*np.sin(w),float(row['sum_r_over_a']),c]
    # Reconstruct the unrounded geometric parameters and compare the branch.
    en,wn,m,r,cn=geometry.parameters(p)
    assert max(abs(e-en),abs(w-wn))<1.e-10
    def xy(t):
        M=m+(t-p[0])*(2*np.pi/geometry.period)
        # Bisection brackets of one radian on either side always cover e < 1.
        E=np.array([brentq(lambda z:z-en*np.sin(z)-u,u-1,u+1,xtol=1.e-14) for u in np.atleast_1d(M)])
        a=np.cos(E)-en
        b=np.sqrt(1-en*en)*np.sin(E)
        return a*np.cos(wn)-b*np.sin(wn),a*np.sin(wn)+b*np.cos(wn)
    x,y=xy(dt)
    err_rho=max(abs(np.hypot(x,c*y)/r-geometry.rho(dt,p)))
    x0,y0=xy(np.array([p[0],p[0]+geometry.gap+p[1]]))
    assert y0[0]<0<y0[1] and np.max(abs(x0))<1e-10
    chord=np.hypot(x0,c*y0)/r
    assert np.all(chord<1)
    # Differentiate z = a sqrt(1-c²) Y at ±10 seconds in relative orbit time.
    a_km=(1.3271244e11*(geometry.period*86400/(2*np.pi))**2)**(1/3)
    def z(t):return a_km*np.sqrt(1-c*c)*xy(t)[1]
    dz=(z(dt+10/86400)-z(dt-10/86400))/20
    err=max(abs(dz-rv))
    assert err_rho<1e-8 and err<2.e-6
    report.append(dict(series=row['series'],radius_ratio=row['radius_ratio'],rho_error=err_rho,
        shallow_y_over_a=y0[0],deep_y_over_a=y0[1],max_dv_km_s=err))
with open('check.csv','w',newline='') as f:
    out=csv.DictWriter(f,fieldnames=report[0]);out.writeheader();out.writerows(report)
print('Geometry and finite differences pass. Max error (km/s)',max(r['max_dv_km_s'] for r in report))
