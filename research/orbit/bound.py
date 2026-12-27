from math import sin,cos,acos,pi,atan,tan,sqrt,radians,degrees
from scipy.optimize import brentq
from pathlib import Path
import numpy as np,csv
short=1486.45488281-1483.80941343
period=20.15665269
q=short/period
def save(name,rows):
 with open(name,'w') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def frac(e,f=pi/2):
 E=2*atan(sqrt((1-e)/(1+e))*tan(.5*f))
 return (E-e*sin(E))/pi
def edge(q):
 return brentq(lambda e:frac(e)-q,0,.999999999)
def sym(e,i):
 C=(1-e*e)*cos(radians(i))**2
 E=acos(min(1,e/(1-C)))
 r=sqrt(max(0.,C*(1-e*e/(1-C))))
 return (E-e*sin(E))/pi,r,E
def sym_e(i):
 return brentq(lambda e:sym(e,i)[0]-q,0,.999999)
def max_angle(e,R):
 # Stationary projected distance and impact <= R in units of semimajor axis.
 if e==0 or R==0:return 0.
 t=2*e/(1+sqrt(1+8*e*e))
 top=e*R*R*sqrt(1-t*t)*(1+e*t)
 bot=(1-e*e)**2-R*R*(1+e)**2
 return atan(top/bot)
def lower(R):
 return brentq(lambda e:frac(e,pi/2-max_angle(e,R))-q,0,1-R-1e-8)
def constructive(R):
 i=brentq(lambda i:sym(sym_e(i),i)[1]-R,2,90)
 return i,sym_e(i)
def minima(e,i,w):
 # Elliptic orbit parameterized by eccentric anomaly E. One half of the
 # derivative of projected separation squared is a second-order trigonometric polynomial.
 c,s=cos(radians(w)),sin(radians(w));u=cos(radians(i))**2;k=sqrt(1-e*e)
 A=c*c+u*s*s;B=k*k*(s*s+u*c*c);C=k*c*s*(u-1)
 poly=[C*(1+e),2*(A-B+A*e),-6*C,2*(B-A+A*e),C*(1-e)]
 roots=np.roots(poly);E=[2*atan(z.real) for z in roots if abs(z.imag)<1.e-8]
 if abs(C)<1e-14:E.append(pi)
 out=[]
 for x in E:
  second=(B-A)*cos(2*x)+A*e*cos(x)+C*(-2*sin(2*x)+e*sin(x))
  if second<=1e-9:continue
  X=(cos(x)-e)*c-k*sin(x)*s
  Z=(cos(x)-e)*s+k*sin(x)*c
  R=sqrt(X*X+u*Z*Z)
  if all(abs((x-old[-1]+pi)%(2*pi)-pi)>1e-8 for old in out):out.append((x-e*sin(x),R,Z,x))
 if len(out)!=2 or out[0][2]*out[1][2]>=0:return None
 t=abs(out[1][0]-out[0][0])/(2*pi)
 return min(t,1-t),max(d[1] for d in out)
if __name__=='__main__':
 print('q',q,'e',edge(q))
 L=[]
 for R in [0,.025,.05,.075,.1,.125,.15,.2,.25,.3]:
  i=90;e=edge(q)
  if R:i,e=constructive(R)
  L.append(dict(max_R=R,rigorous_lower=lower(R),sym_grazing_e=e,sym_grazing_i=i))
  print('R',R,'lower',round(lower(R),6),'sym',round(e,6))
 save('size.csv',L)
 Y=[]
 for i in (90,89,88,87,86,85,82,80,75,70,60,50,40,30):
  e=sym_e(i);f,r,E=sym(e,i)
  v=minima(e,i,0);assert abs(v[0]-q)<1e-8 and abs(v[1]-r)<1.e-8
  a=[]
  for w in np.arange(0,90.01,.1):
   g=minima(e,i,w)
   if g is not None and g[1]<(1-e):a.append((g[0],w,g[1]))
  best=min(a)
  Y.append(dict(inclination=i,symmetric_e=e,min_R=r,min_periastron_fill=r/(1-e),n_feasible=len(a),sample_best_q=best[0],sample_best_omega=best[1]))
  print(i,round(e,6),'n',len(a),'min',round(best[0],6),best[1])
 save('orientations.csv',Y)
 T=[]
 for minutes in [-120,-60,-30,-15,-5,0,5,15,30,60,120]:
  a=(short+minutes/1440)/period
  T.append(dict(interval_shift_min=minutes,edge_e= edge(a)))
 save('timing.csv',T)
