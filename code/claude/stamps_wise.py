import sys,numpy as np,os
sys.path.insert(0,'/Users/piousvir/Documents/math/space/front/ydwarf/src');os.chdir('/Users/piousvir/Documents/math/space/front/ydwarf/src')
from vet import cubecut;from unw import REL,MID,tiles,get
from astropy.wcs import WCS
ra,dec=106.70008,-50.96389;T=tiles();k=T.tile[np.hypot((T.ra-ra)*np.cos(np.radians(dec)),T.dec-dec).idxmin()];h=get('neo11',k,2,'n-m')[1];x,y=[float(v) for v in WCS(h).all_world2pix(ra,dec,0)]
C,x0,y0=cubecut(k,x,y,30);np.savez('/Users/piousvir/Documents/math/space/front/dyson/j0706/wise_yearly.npz',W1=C[1][0],W2=C[2][0],N1=C[1][1],N2=C[2][1],t=[MID[r] for r in REL],x=x-x0,y=y-y0);print('saved',C[2][0].shape)
