"""Replay the locked analysis and labeled descriptive checks from verified inputs."""
from astropy.table import Table
from astropy.constants import au,c
import erfa
import numpy as np
from astropy.time import Time
import astropy.units as u
from astropy.coordinates import EarthLocation
from collections import Counter
from statistics import median
from source import cache
from extract import point,START,PERIOD,HALF,BASE,write,data
from test import run

origin=EarthLocation.from_geocentric(0,0,0,unit='m')

def time_utc(btjd):
    tb=Time(2457000.,btjd,format='jd',scale='tdb',location=origin)
    t=tb
    for _ in range(4):
        t=tb-t.light_travel_time(point,kind='barycentric')
    assert abs((t.tdb+t.light_travel_time(point,kind='barycentric')-tb).sec)<.001
    return t.utc.isot

def check_timing_and_ranks(rows):
    # Reparse with Astropy's own table reader and project Earth's ERFA barycentric vector.
    correct=[]
    times=[]
    for key in ('w4','w3','w2','neo'):
        t=Table.read(cache/(key+'_A.tbl'),format='ascii.ipac')
        for r in t:
            if point.separation(type(point)(r['ra'],r['dec'],unit='deg')).arcsec>2:continue
            frame=str(r['scan_id'])+'_'+str(int(r['frame_num']))
            mjd=r['mjd']
            offset=(1.57 if mjd<57196.47882488 else .57) if key=='neo' else 0
            times.append((frame,mjd-offset/86400))
            if (r['qual_frame']>0 and r['qi_fact']>0 and r['saa_sep']>5 and
                str(r['cc_flags']).startswith('0') and str(r['moon_masked']).startswith('0')
                and r['w1sat']==0 and str(r['ph_qual'])[0] in 'ABC' and
                np.isfinite(r['w1mpro']) and 0<r['w1sigmpro']<np.inf and 0<r['w1rchi2']<=3):
                correct.append((r['w1mpro'],frame))
    common=[x for x in rows if x['star']=='A' and x['band']=='W1' and x['release']!='mep']
    expected=sorted([(x['mag'],x['frame']) for x in common if x['passed']],reverse=True)
    assert sorted(correct,reverse=True)==expected
    t=Time([m for f,m in times],format='mjd',scale='utc').tdb
    _,pv=erfa.epv00(t.jd1,t.jd2)
    lightdays=(pv['p']@point.cartesian.xyz.value)*(au/c).to_value(u.day)
    alternate=t.jd1-2457000.+t.jd2+lightdays
    by_id={r['frame']:r for r in common}
    assert len(by_id)==len(times)
    differences=[]
    for (key,_),bt in zip(times,alternate):
        r=by_id[key]
        differences.append(abs(r['btjd']-bt)*86400)
        d,cycle,name=min((abs(bt-s-k*PERIOD),k,n) for k in range(-200,201)
                        for n,s in zip(('shallow','deep'),START))
        assert (cycle,name)==(r['cycle'],r['nearest'])
        assert abs(24*d-abs(r['hours']))<1e-6
    assert max(differences)<.01
    print('Independent timing check, maximum difference in seconds',max(differences))
    return expected

def main():
    rows,events=run()
    order=check_timing_and_ranks(rows)
    rank={f:i+1 for i,(_,f) in enumerate(order)}
    print('All accepted W1 measurements',len(order))
    raw={r['scan_id']+'_'+r['frame_num']:r for r in data('neo_A')}
    initial=[r for r in events if r['star']=='A' and r['release']!='mep']
    table=[]
    for r in sorted(initial,key=lambda x:(x['mjd'],x['band'])):
        if r['window']=='guard':continue
        k=r['frame']
        t0=START[int(r['window']=='deep')]+r['cycle']*PERIOD
        def residual(s):
            return round(s['residual'],5) if s['residual'] is not None else ''
        controls={q['star']:q for q in events if q['frame']==k and q['band']==r['band']}
        table.append(dict(frame=k,stream=r['window'],cycle=r['cycle'],utc=r['utc']+'Z',
            predicted_utc=time_utc(t0)+'Z',offset_min=round(60*r['hours'],3),band=r['band'],
            W1_faint_rank=rank.get(k,'') if r['band']=='W1' else '',accepted=r['passed'],
            rejection=r['rejected'],mag=r['mag'],catalog_error_mag=r['err'],off_count=r['n_base'],
            off_median=round(r['base'],5),delta_mag=residual(r),
            **{s+'_change_mag':residual(controls[s]) for s in 'BCD'},
            **{s+'_rejected':controls[s]['rejected'] for s in 'BCD'},
            offset_arcsec=r['sep_arcsec'],fit=r['rchi2'],flag=r['cc'],moon=r['moon'],
            quality=raw[k]['ph_qual'],frame_quality=raw[k]['qual_frame'],image=raw[k]['qi_fact']))
    write('visits',table)
    sample=[r for r in rows if r['star']=='A' and r['band']=='W1' and r['release']!='mep']
    ranked=sorted(sample,key=lambda r:-r['mag'])
    write('rankcheck',[dict(raw_rank=i+1,clean_rank=rank.get(r['frame'],''),
            frame=r['frame'],utc=r['utc']+'Z',window=r['window'],
            offset_minutes=round(60*r['hours'],3),mag=r['mag'],sigma=r['err'],
            rejected=r['rejected']) for i,r in enumerate(ranked) if i<12])
    write('clock',[dict(cycle=k,shallow_utc=time_utc(START[0]+k*PERIOD)+'Z',
                       deep_utc=time_utc(START[1]+k*PERIOD)+'Z') for k in (-69,-60,-59,-51,-41,-33,3,145)])
    # Descriptive quality sensitivity, chosen after examining the frozen test.
    report=[]
    for name,keep in [('primary',lambda r:r['passed']),
                      ('NEOWISE only',lambda r:r['passed'] and r['release']=='neo'),
                      ('match within 0.5 arcsec',lambda r:r['passed'] and r['sep_arcsec']<=.5),
                      ('profile chi2 <= 2',lambda r:r['passed'] and r['rchi2']<=2),
                      ('no quality cuts',lambda r:np.isfinite(r['mag']))]:
        selected=[r for r in ranked if keep(r)]
        report.append(dict(selection=name,n=len(selected),three_faintest_frames=' '.join(r['frame'] for r in selected[:3]),
            largest_abs_offset_min=round(max(abs(r['hours']) for r in selected[:3])*60,3)))
    write('sensitivity',report)
    print('W1 counts including exclusions',Counter(r['rejected'] for r in sample))
    print('Top three accepted W1 points',order[:3])
if __name__=='__main__':
    main()
