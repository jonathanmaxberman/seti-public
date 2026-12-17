"""Fetch VLASS quick-look cutouts (2' box) around candidate A from CADC. Writes radio/vlass_*.fits."""
from astroquery.cadc import Cadc
from astropy.coordinates import SkyCoord
import astropy.units as u, requests, os
c=SkyCoord(191.30392,-26.86758,unit='deg')
cadc=Cadc()
r=cadc.query_region(c,radius=0.01*u.deg,collection='VLASS')
r=r[[('image' in str(x).lower()) or True for x in r['productID']]]
print(r['observationID','productID','time_bounds_lower','calibrationLevel'])
urls=cadc.get_image_list(r,c,radius=1*u.arcmin)
os.makedirs('hephaistos_v2/radio',exist_ok=True)
for u_ in urls:
    print(u_)
