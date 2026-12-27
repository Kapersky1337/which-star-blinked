"""Timing, smearing, illustrative photon counts and sky positions. No spectra needed."""
import csv
import numpy as np
import astropy.units as u
from astropy.constants import h
from astropy.coordinates import SkyCoord,EarthLocation,AltAz,get_sun
from astropy.time import Time
from astropy.utils import iers
from velocity import relative_rv, K, ECC, OMEGA

iers.conf.auto_download=False
iers.conf.auto_max_age=None
target=SkyCoord(92.030116525,.70344011,unit='deg')
bright=SkyCoord(92.035716691,.710427106,unit='deg')
earth=EarthLocation.from_geocentric(0.,0.,0.,unit='m')
print('Bright neighbor separation, PA east of north',target.separation(bright).arcsec,target.position_angle(bright).deg)
midpoints=['01 00:26','02 04:50','03 15:56','04 04:50','05 04:50','05 16:00','13 04:50','13 18:07','14 04:50']
t=Time(['2027-01-'+s+':00' for s in midpoints],scale='utc',location=earth)
bt=(t.tdb+t.light_travel_time(target,kind='barycentric')).jd-2457000
v=relative_rv(bt)
peak=K*(1+ECC*np.cos(OMEGA))
trough=K*(-1+ECC*np.cos(OMEGA))
def write(path,rows):
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)
def rounded(value):
    return round(float(value),4)

# Illustrations of sky accessibility, independent of instrument schedules.
height={}
for site,lat,lon,elevation in [('Chile',-29.015,-70.692,2380),('New_Mexico',32.78,-105.82,2788)]:
    loc=EarthLocation.from_geodetic(lon*u.deg,lat*u.deg,elevation*u.m)
    frame=AltAz(obstime=Time(t.isot,scale='utc'),location=loc,pressure=0*u.hPa)
    height[site+'_target_deg']=target.transform_to(frame).alt.deg
    height[site+'_sun_deg']=get_sun(frame.obstime).transform_to(frame).alt.deg
visits=[]
smear=[]
for j,dt in enumerate(bt):
    x=v[:,j]
    difference=v[:,1]-x
    visits.append(dict(UTC=t.isot[j][:16]+'Z',btjd=round(float(dt),8),
        min_kms=rounded(min(x)),median_kms=rounded(np.median(x)),max_kms=rounded(max(x)),
        min_change_from_Jan2_kms=rounded(min(difference)),max_change_from_Jan2_kms=rounded(max(difference)),
        **{key:round(float(a[j]),1) for key,a in height.items()}))
    for minutes in (15,30,60):
        # Average one-minute subintervals by trapezoid. Drift is the range along one curve.
        for margin in (0,120):
            offsets=np.arange(-margin,margin+1,1)
            samples=np.arange(-minutes/2,minutes/2+1,1)
            grid=dt+(offsets[:,None]+samples[None,:])/1440
            grid_vel=relative_rv(grid.ravel()).reshape(len(x),*grid.shape)
            mean_v=(grid_vel[:,:,1:]+grid_vel[:,:,:-1]).mean(axis=2)/2
            floor=np.min(mean_v/peak[:,None]) if j==1 else np.min(mean_v/trough[:,None]) if j>=6 else ''
            smear.append(dict(UTC=t.isot[j][:16]+'Z',exposure_min=minutes,clock_margin_min=margin,
                mean_min_kms=rounded(mean_v.min()),mean_max_kms=rounded(mean_v.max()),
                max_integration_span_kms=rounded(np.max(np.ptp(grid_vel,axis=2))),
                min_fraction_of_same_sign_extremum=rounded(floor) if floor!='' else ''))
write('visits.csv',visits)
write('exposures.csv',smear)
counts=[]
# Assume an unresolved source continuum of AB 15.5 at the wavelength in question.
# Flat f_nu across one resolution element. N_e = F_nu / h * area * time * throughput / R.
flux=(15.5*u.ABmag).to_value(u.W/u.m**2/u.Hz)
for d in (1,2,4):
    for throughput in (.03,.10):
        n=flux/h.value*np.pi*(d/2)**2*1800*throughput/22000
        counts.append(dict(diameter_m=d,efficiency=throughput,R=22000,seconds=1800,
                     electrons_per_res_element=round(n,1),source_only_SNR=round(float(np.sqrt(n)),1)))
write('photons.csv',counts)
