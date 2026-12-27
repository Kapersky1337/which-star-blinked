from baseline import *
from scipy.ndimage import map_coordinates,gaussian_filter,spline_filter
from scipy.optimize import least_squares
assert hashlib.sha256(Path('controls.md').read_bytes()).hexdigest() in Path('control-freeze.txt').read_text()
for row in csv.DictReader(open('source.csv')):
 assert hashlib.sha256(Path('inputs',row['path']).read_bytes()).hexdigest()==row['sha256']
def getmodel(x,y,spread=0.):
 fx=(x-557)/512; fy=(y-513)/512
 image=np.zeros((117,117))
 for row in csv.DictReader(open('source.csv')):
  z,h=fits.getdata(Path('inputs',row['path']),header=True)
  assert h['CAM']==1 and h['CCD']==4
  image+=z*(fx if h['CCD_CREF']==1069 else 1.-fx)*(fy if h['CCD_RREF']==1025 else 1.-fy)
 if spread:image=gaussian_filter(image,9*spread)
 return spline_filter(image,order=3)
primary=getmodel(*(mid+[581,882]))
blur=getmodel(*(mid+[581,882]),.15)
def prf(pos,model=primary):
 return map_coordinates(model,[58+9*(Y-pos[1]),58+9*(X-pos[0])],order=3,prefilter=False)
def plane(mask):
 return np.column_stack([np.ones(mask.sum()),X[mask]-mid[0],Y[mask]-mid[1]])
def fit_pair(img,delta,mask=rr<=3.,model=primary):
 y=img[mask]
 m=np.column_stack([prf(A+delta,model)[mask],prf(B+delta,model)[mask],plane(mask)])
 beta=np.linalg.lstsq(m,y,rcond=None)[0]
 res=y-m@beta
 return beta[:2],res
def registration(ref,mask=rr<=3.,model=primary):
 return least_squares(lambda z:fit_pair(ref,z,mask,model)[1],np.zeros(2),bounds=(-.45,.45),ftol=1.e-8,xtol=1.e-8).x
def freefit(img,delta,mask=rr<=3.,model=primary):
 y=img[mask];basis=plane(mask)
 def fun(p):
  m=np.column_stack([prf(p,model)[mask],basis])
  beta=np.linalg.lstsq(m,y,rcond=None)[0]
  return y-m@beta,beta[0]
 fit=least_squares(lambda z:fun(z)[0],mid,bounds=(mid-1.9,mid+1.9))
 res,ampl=fun(fit.x)
 return dict(**distance(fit.x-delta),ampl=ampl,free_rms=np.mean(res**2)**.5)
def rowfit(img,ref,r=3.,reg=True,model=primary):
 mask=rr<=r;dlt=registration(ref,mask,model) if reg else np.zeros(2)
 beta,res=fit_pair(img,dlt,mask,model)
 return dict(shiftx=dlt[0],shifty=dlt[1],lossA=beta[0],lossB=beta[1],fixed_rms=np.mean(res**2)**.5,**freefit(img,dlt,mask,model))
if __name__=='__main__':
 print('PRF central sum and peak',prf(mid).sum(),prf(mid).max())
 rows=[]
 for label,c in events.items():
  for hw in [.0847,.055]:
   img,ref,counts=diff(c,hw)
   for r in [3.,2.5,3.5]:
    for reg in [True,False]:
     for k,model in enumerate([primary,blur,getmodel(*(mid+[625,882]))]):
      row=rowfit(img,ref,r,reg,model)
      rows.append(dict(label=label,hw=hw,r=r,reg=reg,model=['standard','broader','physical_col_plus_44'][k],**row))
      if r==3. and k==0:print(label,hw,reg,{x:round(float(y),4) for x,y in row.items()})
 save('prffits',rows)
