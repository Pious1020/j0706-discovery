import requests
q="SELECT TOP 50 object,ra,dec,prog_id,instrument,exp_start,dp_cat,dp_type FROM dbo.raw WHERE ra BETWEEN 106.68 AND 106.72 AND dec BETWEEN -50.975 AND -50.953"
for u in ('http://archive.eso.org/tap_obs/sync','https://archive.eso.org/tap_obs/sync'):
    try:
        r=requests.get(u,params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=600);print(u,r.status_code,r.text[:3000],flush=True);break
    except Exception as e:print(u,repr(e)[:120],flush=True)
q="SELECT TOP 50 target_name,s_ra,s_dec,obs_id,instrument_name,t_min,dataproduct_type FROM ivoa.ObsCore WHERE s_ra BETWEEN 106.68 AND 106.72 AND s_dec BETWEEN -50.975 AND -50.953"
try:r=requests.get('https://archive.eso.org/tap_obs/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=600);print('phase3',r.status_code,r.text[:2500])
except Exception as e:print('phase3',repr(e)[:120])
for t in ('chanmaster','xmmmaster','swiftmastr','numaster','nicermastr'):
    r=requests.post('https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync',data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='votable',QUERY=f"SELECT name,ra,dec FROM {t} WHERE ra BETWEEN 106.4 AND 107.0 AND dec BETWEEN -51.15 AND -50.78"),timeout=120);import re;print(t,r.status_code,'rows',len(re.findall('<TR>',r.text)),re.findall('value="ERROR">?([^<]*)',r.text)[:1])
