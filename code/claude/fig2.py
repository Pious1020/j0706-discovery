import numpy as np,pandas as pd,pickle,io,contextlib
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#9ca3af','xtick.color':'#4b5563','ytick.color':'#4b5563','axes.labelcolor':'#374151'})
INK,MUT,C1,C2,TEAL='#111827','#6b7280','#2a78d6','#d9480f','#0f766e'
yr=lambda m:2000+(np.asarray(m,float)-51544.5)/365.25
V=pd.read_csv('ir_visits.csv');G=pd.read_csv('out/gaia_epoch_clean.csv');T=pd.read_csv('target_cal.csv');S=pd.read_csv('spectrum_2025.csv')
# SPHEREx in WISE-like bands, by season
T=T.sort_values('mjd');T['s']=(T.mjd.diff()>25).cumsum();Q=[]
for _,q in T.groupby('s'):
    a=q[(q.wave>3.0)&(q.wave<3.75)];b=q[(q.wave>4.2)&(q.wave<5.0)]
    if len(a)>3 and len(b)>3:Q.append((yr(q.mjd.mean()),2.5*np.log10(309540/a.F.median()),2.5*np.log10(171790/b.F.median()),len(a),len(b)))
Q=pd.DataFrame(Q,columns='year W1 W2 n1 n2'.split());Q.to_csv('spherex_wise_equiv.csv',index=False);print(Q.round(2))
fig=plt.figure(figsize=(14.5,10.2));gs=fig.add_gridspec(3,8,height_ratios=[1.25,.62,1.1],hspace=.46,wspace=1.25)
a=fig.add_subplot(gs[0,:])
for b,c in(('1',C1),('2',C2)):
    a.plot(yr(V.mjd),V['W'+b],'-',c=c,lw=1.2);a.errorbar(yr(V.mjd),V['W'+b],V['e'+b],fmt='o',ms=5,c=c);a.plot([2010.27,2010.77],[{'1':12.275,'2':12.125}[b]]*2,'o',ms=5,c=c);a.plot(Q.year,Q['W'+b],'s',ms=7,mfc='w',mew=1.6,c=c)
a.axvspan(2019.334,2019.515,color='#e5e7eb',lw=0,zorder=0);a.set_ylim(12.72,10.28);a.set_xlim(2009.8,2027.2);a.set_ylabel('infrared magnitude\n(up = brighter)');a.text(2011.2,12.40,'3.4 µm',color=C1,fontweight='bold');a.text(2011.2,12.02,'4.6 µm',color=C2,fontweight='bold');a.text(2015.6,11.45,'flat for nine years:\na bare star, no disc',color=MUT,ha='center');a.annotate('begins between 2 May\nand 7 July 2019',(2019.42,11.6),xytext=(2017.0,10.95),color=INK,ha='center',arrowprops=dict(arrowstyle='-',color=MUT,lw=.8));a.text(2026.3,10.68,'SPHEREx',color=MUT,ha='center');a.text(2021.85,10.53,'WISE',color=MUT,ha='center')
a.set_title('Infrared: hot dust appears around the star and is still there',loc='left',color=INK,fontsize=11.5)
a=fig.add_subplot(gs[1,:]);a.plot(yr(G.g_mjd),G.g_mag,'o',ms=3.8,c='#374151');a.axvspan(2019.334,2019.515,color='#e5e7eb',lw=0,zorder=0);a.set_ylim(16.13,15.82);a.set_xlim(2009.8,2027.2);a.set_ylabel('visible (Gaia G)');a.set_title('Visible light: the star itself brightens at the same moment, most in blue light',loc='left',color=INK,fontsize=11.5);a.text(2020.15,15.87,'Gaia DR4 data end Jan 2020',color=MUT,va='center')
a=fig.add_subplot(gs[2,:2]);l=[1.235,1.662,2.159,3.353,4.603];f=[z*10**(-.4*m)*1e3 for z,m in zip((1594,1024,666.7,309.54,171.79),(13.27,12.603,12.347,12.282,12.132))];a.plot(l,f,'-',c=MUT,lw=1.6);a.text(1.3,2.7,'star alone',color=MUT);a.errorbar(S.wave,S.F,S.e,fmt='s',ms=5,c=TEAL);a.text(2.75,8.2,'SPHEREx 2025-26',color=TEAL)
h,k,c0=6.626e-34,1.381e-23,2.998e8;x=np.linspace(2.2,5,60);B=lambda l,T:(1/l)**3/(np.exp(h*c0/(l*1e-6)/k/T)-1);a.plot(x,np.interp(x,l,f)+4.6*B(x,882)/B(4.5,882),'-',c=TEAL,lw=.9,alpha=.7);a.set_ylim(0,11);a.set_xlabel('wavelength (µm)');a.set_ylabel('flux density (mJy)');a.set_title('Extra light = 880 K dust',loc='left',color=INK,fontsize=11.5)
with contextlib.redirect_stdout(io.StringIO()):exec(open('period.py').read().split("P=1/np.arange")[0])
g=[q for v,q in post.groupby('v') if '2020-10' in str((pd.Timestamp('1858-11-17')+pd.Timedelta(days=q.mjd.mean())).date())][0];a=fig.add_subplot(gs[2,2:4]);t=g.mjd-g.mjd.min();a.errorbar(t,g.r1*100,g.q1*100,fmt='o',ms=4,c=C1,lw=.8);a.errorbar(t,g.r2*100,g.q2*100,fmt='o',ms=4,c=C2,lw=.8);a.axhline(0,c='#d1d5db',lw=.8,zorder=0);a.set_xlabel('days (29-31 Oct 2020)');a.set_ylabel('dust brightness change (%)');a.set_title('Dust pulses every ~2.5 days',loc='left',color=INK,fontsize=11.5)
L=pickle.load(open('tess2.pkl','rb'));a=fig.add_subplot(gs[2,4:6])
for s,off,c,lab in((7,9,MUT,'Jan 2019: before'),(35,-2,INK,'Feb 2021: after')):
    T_,r=L[s];t=T_-T_[0];y=r*100;br=np.where(np.diff(t)>.7)[0];y=np.where(abs(y)<15,y,np.nan);tt=np.insert(t,br+1,np.nan);yy=np.insert(y,br+1,np.nan);a.plot(tt,yy+off,'-',c=c,lw=.9);a.text(.2,off+(1.6 if s==7 else 6.6),lab,color=c)
a.set_xlabel('days');a.set_ylabel('visible brightness (%), offset');a.set_ylim(-8.5,12.6);a.set_yticks([-7,-2,3,9]);a.set_yticklabels(['-5','0','+5','0']);a.set_title('Starlight turns restless',loc='left',color=INK,fontsize=11.5)
X=pd.read_csv('out/xp_bp.csv');X=X[(X.wl_nm>376)&(X.wl_nm<680)&(X.quiet>2)];a=fig.add_subplot(gs[2,6:]);r=(X.after/X.quiet-1)*100;a.errorbar(X.wl_nm,r,X.err/X.quiet*100,fmt='o-',ms=3.2,lw=.9,c='#6d28d9',elinewidth=.7);a.axhline(0,c='#d1d5db',lw=.8,zorder=0);a.set_ylim(-15,190);a.text(403,158,'calcium and\nhydrogen lines',color=MUT);a.set_xlabel('wavelength (nm)');a.set_ylabel('extra light, Jul-Nov 2019 (%)');a.set_title('Hot gas hits the star',loc='left',color=INK,fontsize=11.5)
fig.suptitle('A quiet red dwarf 544 light years away lit up in mid-2019 and has not settled since',x=.125,y=.945,ha='left',fontsize=14.5,color=INK,fontweight='bold');plt.savefig('j0706_discovery.png',dpi=105,bbox_inches='tight');print('ok')
