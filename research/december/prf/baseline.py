from data import *
def save(fn,rows):
 with open(fn+'.csv','w') as f:
  wri=csv.DictWriter(f,list(rows[0]));wri.writeheader();wri.writerows(rows)
def diff(c,hw=.0847,mask=good):
 z=t-c
 obs=mask&(abs(z)<=hw)
 pre=mask&(z>=-.36)&(z<=-.16)
 post=mask&(z>=.16)&(z<=.36)
 base=pre|post
 if min(obs.sum(),pre.sum(),post.sum())==0:return None
 x=z[base];v=x-x.mean()
 beta=1./len(x)+(z[obs].mean()-x.mean())*v/(v@v)
 model=(a[base]*beta[:,None,None]).sum(axis=0)
 return model-a[obs].mean(axis=0),model,[pre.sum(),obs.sum(),post.sum()]
def distance(pos):
 return dict(x=pos[0],y=pos[1],offset_A=np.linalg.norm(pos-A),offset_B=np.linalg.norm(pos-B),fraction_AB=np.dot(pos-A,u)/(u@u))
def subtract(image):return image-np.median(image[rr>=4.5])
def centroid(image,radius=3.,const=True,positive=False):
 v=subtract(image) if const else image.copy()
 if positive:v=np.maximum(0,v)
 v[rr>radius]=0.
 return np.array([(v*xx).sum()/v.sum() for xx in (X,Y)]),v.sum()
if __name__=='__main__':
 rows=[]
 for name,c in events.items():
  for hw in [.0847,.055]:
   img,ref,coverage=diff(c,hw)
   print(name,hw,coverage,'outer',np.median(img[rr>=4.5]),'stdev',np.std(img[rr>=4.5]))
   if hw==.0847: print(subtract(img)[4:10,3:10].round(2))
   for rad in [3.,2.5,3.5]:
    for pos in (False,True):
     cent,loss=centroid(img,rad,True,pos)
     p=distance(cent)
     rows.append(dict(event=name,half_width=hw,pre=coverage[0],inside=coverage[1],post=coverage[2],r=rad,positive=pos,loss=loss,**p))
     if rad==3.:print(pos,round(loss,2),np.round(list(p.values()),3))
 save('moments',rows)
