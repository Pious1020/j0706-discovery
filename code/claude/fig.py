import numpy as np,pandas as pd,os
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
from scipy import ndimage as nd
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'font.family':'DejaVu Sans'})
INK,MUT,B1,R1='#1f2328','#6b7280','#2563eb','#d9480f'
V=pd.read_csv('ir_visits.csv');Z=np.load('wise_yearly.npz');yr=lambda m:2000+(np.asarray(m)-51544.5)/365.25
fig=plt.figure(figsize=(12,8.4));gs=fig.add_gridspec(2,4,height_ratios=[1,1.25],hspace=.38,wspace=.35)
# before / after
t=Z['t'];im=Z['W2'];x,y=float(Z['x']),float(Z['y']);v=np.percentile(im[t<2019].mean(0),99.6)
for i,(lab,k) in enumerate((('2010',[0]),('2016-2018',[3,4,5]),('2021',[8]),('2023-24',[10]))):
    a=fig.add_subplot(gs[0,i]);m=im[k].mean(0);m=m-np.median(m);a.imshow(np.arcsinh(m/60),origin='lower',cmap='inferno',vmin=-.3,vmax=np.arcsinh(3200/60));a.add_patch(plt.Circle((x,y),4.2,fc='none',ec='w',lw=1.1));a.set_xticks([]);a.set_yticks([]);a.set_xlim(x-24,x+24);a.set_ylim(y-24,y+24);a.set_title(lab,color=INK);[s.set_visible(False) for s in a.spines.values()]
    if i==0:a.plot([x-21,x-21+30/2.75],[y-21,y-21],c='w',lw=2);a.text(x-21,y-19.5,'30"',color='w',fontsize=8)
a=fig.add_subplot(gs[1,:2]);
for b,c,o in(('1',B1,0),('2',R1,0)):
    a.errorbar(yr(V.mjd),V['W'+b],V['e'+b],fmt='o-',ms=4.5,lw=1,c=c)
a.plot([2010.27,2010.77],[12.275,12.275],'o',ms=4.5,c=B1);a.plot([2010.27,2010.77],[12.125,12.125],'o',ms=4.5,c=R1)
if os.path.exists('spherex_wise_equiv.csv'):
    q=pd.read_csv('spherex_wise_equiv.csv');a.errorbar(q.year,q.W1,q.e1,fmt='s',ms=6,mfc='w',c=B1);a.errorbar(q.year,q.W2,q.e2,fmt='s',ms=6,mfc='w',c=R1);a.annotate('SPHEREx',(q.year.iloc[-1],q.W2.iloc[-1]),xytext=(-4,14),textcoords='offset points',ha='right',color=MUT,fontsize=9)
a.invert_yaxis();a.set_ylabel('infrared magnitude (brighter upward)');a.set_title('Constant for nine years, then a jump inside one 2019 gap',loc='left',fontsize=11,color=INK);a.text(2012.2,12.36,'3.4 µm',color=B1);a.text(2012.2,12.0,'4.6 µm',color=R1);a.axvspan(2019.26,2019.83,color='#e5e7eb',zorder=0)
a=fig.add_subplot(gs[1,2:]);wl=np.array([.673,.777,1.235,1.662,2.159,3.353,4.603,12.]);star=dict(l=[1.235,1.662,2.159,3.353,4.603],f=[z*10**(-.4*m)*1e3 for z,m in zip((1594,1024,666.7,309.54,171.79),(13.27,12.603,12.347,12.282,12.132))])
a.plot(star['l'],star['f'],'-',c=MUT,lw=1.5);a.text(1.25,5.6,'star alone',color=MUT)
if os.path.exists('spectrum_2025.csv'):
    s=pd.read_csv('spectrum_2025.csv');a.errorbar(s.wave,s.F,s.e,fmt='s',ms=5,c='#0f766e');a.text(3.0,s.F[s.wave>3].max()*1.06,'SPHEREx 2025-26',color='#0f766e',ha='center')
pk=V.loc[V.W2.idxmin()];a.plot([3.353,4.603],[309.54*10**(-.4*pk.W1)*1e3,171.79*10**(-.4*pk.W2)*1e3],'D',c=R1,ms=7);a.text(4.62,171.79*10**(-.4*pk.W2)*1e3*1.04,'WISE, Oct 2021',color=R1,ha='right')
a.set_xlabel('wavelength (µm)');a.set_ylabel('flux density (mJy)');a.set_title('The extra light is ~900 K dust',loc='left',fontsize=11,color=INK);a.set_ylim(0,None)
fig.suptitle('J0706-5057: a red dwarf 540 light years away grew a cloud of hot dust in 2019',x=.125,ha='left',fontsize=13,color=INK,fontweight='bold');plt.savefig('j0706_discovery.png',dpi=110,bbox_inches='tight');print('ok')
