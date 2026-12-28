"""Independent Gaia window audit for the January 3 target.

Zeel Patel, a researcher

Run on the directory containing inputs/, visits.csv and strict_A.csv.
The Fourier coefficients are computed directly from sines and cosines.
The second central moment uses the pipeline background and the gate 0
integration time. This explores sensitivity to the diagnostic only.
"""
from pathlib import Path
import csv
import sys
import numpy as np

DIPS={37602977353233257,91104105295790861,91108197548619110}
FIELDS='af19_samples ccd_proc_flags ccd_acq_flags scan_pos_angle gates sample_size_al n_samp_al n_samp_ac shape_af background'.split()
KERNEL=np.exp(-2j*np.pi*np.outer(np.arange(1,5),np.arange(18))/18.)

def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))

def decode(s):
    return np.array([float(v) if v.strip() else np.nan for v in s[1:-1].split(',')])

def observe(path,require):
    visits={}
    for r in read(path):
        ident=int(r['transit_id'])
        t=(ident>>17)*0.0002048+int(r['res_ref_time'])*5e-8
        focus=(ident>>15)%4
        row=int(r['ccd_row'])
        x={k:decode(r[k]) for k in FIELDS}
        theta=np.nanmedian(x['scan_pos_angle']) if np.isfinite(x['scan_pos_angle']).any() else np.nan
        assert ident not in visits
        strips={}
        visits[ident]=(t,focus,row,theta,strips)
        if int(r['g_class'])!=2 or not np.all(x['shape_af']==11):
            continue
        assert len(x['af19_samples'])==12+18*(8-(row==4))
        for j in range(2,10-(row==4)):
            if x['ccd_acq_flags'][j]!=64 or x['gates'][j]!=0:
                continue
            if require>=1 and x['ccd_proc_flags'][j]!=0:
                continue
            if require>=2 and x['ccd_proc_flags'][j+10]!=0:
                continue
            if x['n_samp_al'][j]!=18 or x['n_samp_ac'][j]!=1:
                continue
            pix=x['sample_size_al'][j]
            pa=x['scan_pos_angle'][j]
            y=x['af19_samples'][12+(j-2)*18:12+(j-1)*18]
            if not (58<pix<60 and np.isfinite(pa) and np.isfinite(y).all()):
                continue
            amp=np.abs(KERNEL@y)
            logs=np.log(amp[0]/amp[1:])
            z=y-x['background'][j]*12*(4494*0.0009828)
            m=np.average(np.arange(18),weights=z)
            var=np.average((np.arange(18)-m)**2,weights=z)*pix**2
            strips[j]=np.array([pa,pix,*logs,var])
    return visits

def build(target,refs,exclude=True):
    rows={}
    for tid,(t,f,row,theta,profiles) in target.items():
        if exclude and tid in DIPS:
            continue
        matches=[c for b in refs for s,g,r,a,c in b.values() if f==g and row==r and abs(s-t)<3 and len(c)>=4]
        d=[]
        for j,v in profiles.items():
            paired=[c[j][2:] for c in matches if j in c]
            if paired:
                d.append([*v[:2],*np.median(v[2:]-np.array(paired),axis=0)])
        if len(d)>=4:
            rows[tid]=np.array([len(d),*np.median(d,axis=0)])
    return rows

def coverage(ang):
    pa=np.sort(np.array(ang)[np.isfinite(ang)]%180)
    gap=np.diff(np.r_[pa,pa[0]+180])
    print('scans, max gap, weakest guaranteed maximum projection, bins of 15 degrees',
          len(pa),round(gap.max(),3),round(np.cos(np.radians(gap.max()/2)),4),np.histogram(pa,np.arange(13)*15)[0])

def check(rows,path):
    reference={int(r['tid']):np.array([float(r[c]) for c in 'n theta step_mas log12 log13 log14'.split()]) for r in read(path)}
    assert rows.keys()==reference.keys()
    err=np.max([abs(v[:-1]-reference[k]) for k,v in rows.items()])
    print('Maximum error',path.name,err)
    assert err<1e-10

def report(rows):
    x=np.array(list(rows.values()))
    az=np.deg2rad(x[:,1])*2
    design=np.column_stack([np.cos(az),np.sin(az),np.ones(len(az))])
    coeff=np.linalg.lstsq(design,x[:,3:],rcond=None)[0]
    print('Visits, strips',len(rows),int(x[:,0].sum()))
    print('RMS log12, log13, log14 and real space variance',x[:,3:].std(0))
    print('2-angle harmonic amplitudes',np.hypot(*coeff[:2]))
    print('Axes',np.rad2deg(np.arctan2(coeff[1],coeff[0])/2)%180)

if __name__=='__main__':
    root=Path(sys.argv[1] if len(sys.argv)>1 else '.')
    for level in [1,2,0]:
        print('Processing flag words required clear',level)
        fields={k:observe(root/'inputs'/f'{k}.csv',level) for k in 'ACDE'}
        A=fields['A']
        refs=[fields[k] for k in 'CDE']
        select=build(A,refs)
        if level:
            check(select,root/('visits.csv' if level==1 else 'strict_A.csv'))
        report(select)
        if level==1:
            coverage([v[3] for v in A.values()])
            coverage([v[1] for v in select.values()])
            print('A before removing dips',sum(len(v[4])>=4 for v in A.values()))
            print('A plus dips')
            report(build(A,refs,False))
            print('A minus E')
            report(build(A,[fields['E']]))
            print('A minus CD')
            report(build(A,refs[:2]))
    from envelope import audit
    fields={k:observe(root/'inputs'/f'{k}.csv',1) for k in 'ACDE'}
    unusual=120049935593029689
    profile=next(r for r in read(root/'inputs/E.csv') if int(r['transit_id'])==unusual)
    y=decode(profile['af19_samples'])[12:].reshape(-1,18)
    print('E edge sample 1 in AF6 and AF7',y[4:6,1])
    del fields['E'][unusual]
    print('Omit E at this visit, keep any independent references')
    amended=build(fields['A'],[fields[k] for k in 'CDE'])
    report(amended)
    print('Omit E at this visit in E-only comparison')
    report(build(fields['A'],[fields['E']]))
    for name,d in [('CDE with amended E',amended),('CD alone',build(fields['A'],[fields['C'],fields['D']])),('E without atypical visit',build(fields['A'],[fields['E']]))]:
        matrix=np.array(list(d.values()))[:,1:-1]
        for low,threshold,edges in [(.3,.05,[.3,.5]),(.15,.025,[.15,.165,.195,.225,.255,.285,.30]),(.12,.02,[.12,.13,.14,.15])]:
            bounds=[]
            for f,g in zip(edges,edges[1:]):
                block,bad,val=audit(matrix,100,300,[3,2],threshold,f,g)
                if block is None:
                    print(name,'unresolved for q in',f,g,'box',bad)
                    break
                bounds.append(block[:,5].min())
            else:
                print(name,'q range',low,edges[-1],'lower bound',min(bounds))
