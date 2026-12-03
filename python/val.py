import numpy as np, pandas as pd, json
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
LAT=45.07; LON=-83.56
P=dict(tau=4.0,eps=0.08,F_low=70.,F_high=200.,Nm_low=8e11,Nm_high=2.4e12)
dt=0.25; hours=np.arange(0,24+dt/2,dt)
def Nm0(F): return P['Nm_low']+(P['Nm_high']-P['Nm_low'])*(F-P['F_low'])/(P['F_high']-P['F_low'])
def cosc(doy,h):
    dec=23.44*np.sin(np.radians(360*(284+doy)/365)); return np.sin(np.radians(LAT))*np.sin(np.radians(dec))+np.cos(np.radians(LAT))*np.cos(np.radians(dec))*np.cos(np.radians(15*(h-12)))
def fo_model(F,doy):
    n0=Nm0(F); beta=1/P['tau']; a=np.exp(-beta*dt); hh=hours[:-1]+dt/2
    q=n0*(np.maximum(cosc(doy,hh),0)+P['eps']); N=n0*P['eps']
    for _ in range(20):
        out=[]
        for k in range(len(hh)): out.append(N); N=N*a+q[k]*(1-a)
    out=np.append(out,out[0]); return 8.98e-6*np.sqrt(out)
F107=json.load(open('f107_months.json')); pass
d=pd.read_pickle('alpena.pkl')
import sys
CS=int(sys.argv[1]) if len(sys.argv)>1 else 50
APT=int(sys.argv[2]) if len(sys.argv)>2 else 999
MINC=int(sys.argv[3]) if len(sys.argv)>3 else 15
d=d[(d.cs>=CS)|(d.cs==999)].copy()
AP=json.load(open('ap_daily.json')) if APT>=0 else json.load(open('kp_max.json'))
THR=APT if APT>=0 else -APT
QUIET=(APT<999)
if QUIET:
    ud=d.t.dt.strftime('%Y-%m-%d'); pd_=(d.t-pd.Timedelta(days=1)).dt.strftime('%Y-%m-%d')
    ok=ud.map(lambda x:AP.get(x,999)<=THR)&pd_.map(lambda x:AP.get(x,999)<=THR)
    d=d[ok].copy()
d['lst']=((d.t.dt.hour+d.t.dt.minute/60+LON/15)%24)
d['lh']=np.floor(d.lst).astype(int)
# local date for month grouping (shift by LST offset)
d['ld']=(d.t+pd.Timedelta(hours=LON/15))
d['ym']=d.ld.dt.strftime('%Y-%m')
res=[];curves={}
for ym,g in d.groupby('ym'):
    cnt=g.groupby('lh').fo.size().reindex(range(24)).fillna(0)
    if (cnt<MINC).any(): continue
    obs=g.groupby('lh').fo.median().reindex(range(24)).values
    mid=pd.Period(ym).to_timestamp()+pd.Timedelta(days=14); doy=mid.dayofyear
    hb=np.arange(24)+0.5
    def interp(c): return np.interp(hb,hours,c)
    r=dict(ym=ym,doy=doy,n=int(cnt.sum()),obs_max=obs.max(),obs_min=obs.min(),obs_pk=float(hb[np.argmax(obs)]))
    def m(sim,tag):
        e=sim-obs; r[tag+'_bias']=e.mean(); r[tag+'_rmse']=np.sqrt((e**2).mean()); r[tag+'_mae']=abs(e).mean(); r[tag+'_r']=np.corrcoef(sim,obs)[0,1]; r[tag+'_pk']=hb[np.argmax(sim)]-r['obs_pk']
    for F,tag in [(70,'lo'),(200,'hi')]: m(interp(fo_model(F,doy)),tag)
    Ft=F107[ym]; r['Ftrue']=Ft; m(interp(fo_model(Ft,doy)),'tr')
    best=min(np.arange(40,301,5),key=lambda F:np.sqrt(((interp(fo_model(F,doy))-obs)**2).mean()))
    r['Feff']=best; m(interp(fo_model(best,doy)),'fit')
    res.append(r); curves[ym]=(obs,interp(fo_model(70,doy)),interp(fo_model(200,doy)),interp(fo_model(best,doy)),best,interp(fo_model(Ft,doy)),Ft)
R=pd.DataFrame(res); R.to_csv('val_monthly_cs%d_ap%d.csv'%(CS,APT),index=False)
pd.set_option('display.width',250); pd.set_option('display.max_columns',30)
print('months used',len(R),'of 41 possible; CS>=%d'%CS, 'points',R.n.sum())
print(R[['ym','obs_max','Ftrue','Feff','tr_bias','tr_rmse','tr_r','tr_pk','fit_rmse']].round(2).to_string())
mon=pd.to_datetime(R.ym+'-01').dt.month
seas=mon.map(lambda x:'winter(Dec-Feb)' if x in(12,1,2) else 'spring(Mar-May)' if x in(3,4,5) else 'summer(Jun-Aug)' if x in(6,7,8) else 'autumn(Sep-Nov)')
R['seas']=seas
print(R.groupby('seas')[['Ftrue','Feff','tr_bias','tr_rmse','tr_mae','tr_r','tr_pk','fit_rmse']].mean().round(2)); print(R.groupby('seas').size())
print('overall mean: ',R[['tr_bias','tr_rmse','tr_mae','tr_r','tr_pk','Ftrue','lo_bias','lo_rmse','hi_bias','hi_rmse','fit_bias','fit_rmse','fit_mae','fit_r','fit_pk','Feff']].mean().round(2).to_dict())
print('obs peak hr mean',R.obs_pk.mean(), 'model peak hr',14.75)
import pickle; pickle.dump((curves,R),open('val.pkl' if APT==999 else 'val_ap%d.pkl'%APT,'wb'))
