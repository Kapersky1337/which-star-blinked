"""Conditional timing limits, allowing all model-choice shifts for the two new centers."""
import csv
from datetime import datetime, timedelta
import numpy as np
from scipy.optimize import linprog
old=list(csv.DictReader(open('individual.csv')))
measure=list(csv.DictReader(open('newcenters.csv')))
tc=datetime.fromisoformat('2027-01-03T15:55:34.731')
data=[]
for row in old:
    E={6:0,33:36,87:109}[int(row['sector'])]
    y=float(row['shift_min'])
    data.append((row['label'],E,y,y))
for label in ['shallow','deep']:
    y=[float(r['offset_min']) for r in measure if r['event']==label]
    data.append((label,144,min(y),max(y)))
    h=np.array([float(r['total_hours']) for r in measure if r['event']==label and r['total_hours']])
    print(label,'trapezoid duration min median max',np.percentile(h,[0,50,100]))
def limits(mode,error):
    rows=[r for r in data if mode!='historical' or r[1]<144]
    if mode=='deep':rows=[r for r in rows if r[0]=='deep']
    X=np.array([[int(kind=='deep'),int(kind=='shallow'),e] for kind,e,_,_ in rows])
    bound=np.array([[low-error,high+error] for _,_,low,high in rows])
    delta=[]
    for v in [np.array([1,0,145]),np.array([0,0,1])]:
        for sign in [1,-1]:
            r=linprog(v*sign,A_ub=np.vstack((X,-X)),b_ub=np.r_[bound[:,1],-bound[:,0]],bounds=(None,None))
            assert r.success
            delta.append(sign*r.fun)
    return delta
def fmt(m):
    return (tc+timedelta(minutes=m)).strftime('%H:%M:%S')
rows=[]
for err in [7.2,14.4,28.8,43.2,72]:
    for mode in ['historical','updated','deep']:
        lo,hi,plo,phi=limits(mode,err)
        if mode=='updated':
            assert lo>=-5.94-err-(2*err+5.2)/144
            assert hi<=1.65+err+(2*err+2.5)/144
        row=dict(mode=mode,assumed_error_min=err,earliest=fmt(lo),latest=fmt(hi),delta_early_min=lo,delta_late_min=hi,period_low_sec=plo*60,period_high_sec=phi*60)
        rows.append(row)
        print(mode,err,fmt(lo),fmt(hi),round(lo,2),round(hi,2),round(plo*60,2),round(phi*60,2))
with open('constraints.csv','w') as f:
    w=csv.DictWriter(f,list(rows[0]))
    w.writeheader()
    w.writerows(rows)
