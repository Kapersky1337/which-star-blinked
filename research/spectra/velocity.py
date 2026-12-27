"""Relative line-of-sight velocities in file order. No velocity data are read."""
import csv
from pathlib import Path
import numpy as np

PERIOD = 20.15665269
EPOCH = 1483.80941343
GM_SUN = 1.3271244e20  # IAU nominal solar mass parameter, SI
CIRCULAR = (2*np.pi*GM_SUN/(PERIOD*86400))**(1/3)/1000
with Path(__file__).with_name('shape.csv').open() as f:
    ROWS = list(csv.DictReader(f))
assert len(ROWS) == 24 and all(r['success']=='True' for r in ROWS)
def column(key):
    return np.array([float(row[key]) for row in ROWS])

ECC = column('e')
OMEGA = np.deg2rad(column('omega_deg'))
INC = np.deg2rad(column('inc_deg'))
START = EPOCH + column('short_shift')
BETA = np.sqrt(1-ECC**2)
K = CIRCULAR * np.sin(INC) / BETA

def mean_anomaly(u):
    """u = true anomaly + omega. Principal branch of mean anomaly in radians."""
    f = u - OMEGA
    E = np.arctan2(BETA*np.sin(f), ECC+np.cos(f))
    return E-ECC*np.sin(E)

M0 = mean_anomaly(-np.pi/2)

def eccentric_anomaly(btjd):
    t = np.atleast_1d(np.asarray(btjd,dtype=float)).reshape(1,-1)
    m = M0[:,None]+((t-START[:,None])/PERIOD)*2*np.pi
    m = (m+np.pi)%(2*np.pi)-np.pi
    E = m.copy()
    e = ECC[:,None]
    for _ in range(10):
        E -= (E-e*np.sin(E)-m)/(1-e*np.cos(E))
    if not np.all(np.abs(E-e*np.sin(E)-m)<1e-12):
        raise ValueError('Kepler equation failed. Check input timestamps.')
    return E

def relative_rv(btjd):
    """Return shape (24, N) in km/s for BTJD = BJD_TDB minus 2457000.

    These are signed relative velocities v2 minus v1, with +z away from us,
    z2 minus z1 = r sin(i) sin(true anomaly + omega). Body 2 is in front
    at the modeled shallow conjunction. The labels do not assign luminosity.
    Row order exactly follows shape.csv. A scalar yields (24, 1).
    Scale by (M_total / M_sun)**(1/3) for another system mass.
    A single lined velocity is gamma plus an unknown signed fraction of this
    curve, not the full line separation. Light blending may invalidate that model.
    """
    E = eccentric_anomaly(btjd)
    f = np.arctan2(BETA[:,None]*np.sin(E),np.cos(E)-ECC[:,None])
    return K[:,None]*(np.cos(f+OMEGA[:,None])+(ECC*np.cos(OMEGA))[:,None])
