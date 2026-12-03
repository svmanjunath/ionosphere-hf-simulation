import pickle,json,numpy as np,pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
curves,R=pickle.load(open('val_ap-3.pkl','rb'))
mon=pd.to_datetime(R.ym+'-01').dt.month
R['seas']=mon.map(lambda x:'Winter (Dec–Feb)' if x in(12,1,2) else 'Spring (Mar–May)' if x in(3,4,5) else 'Summer (Jun–Aug)' if x in(6,7,8) else 'Autumn (Sep–Nov)')
g=R.groupby('seas').agg(n=('ym','size'),bias=('tr_bias','mean'),rmse=('tr_rmse','mean'),mae=('tr_mae','mean'),r=('tr_r','mean'),pk=('tr_pk','mean'),Ft=('Ftrue','mean'),Fe=('Feff','mean'),Femin=('Feff','min'),Femax=('Feff','max'),fitrm=('fit_rmse','mean'))
out=dict(seas=g.round(2).reset_index().to_dict('records'),n=len(R),pts=int(R.n.sum()),
 overall={k:float(R[k].mean()) for k in ['tr_bias','tr_rmse','tr_mae','tr_r','tr_pk','Ftrue','lo_bias','hi_bias','fit_rmse','Feff']},
 absbias=float(R.tr_bias.abs().mean()),Fmin=float(R.Feff.min()),Fmax=float(R.Feff.max()),
 ratio=float(R[R.ym.isin(['2023-01','2024-01','2025-12'])].obs_max.mean()/R[R.ym.isin(['2023-06','2024-06','2025-06'])].obs_max.mean()),
 obs_pk_summer=float(R[mon.isin([6,7,8])].obs_pk.mean()),obs_pk_other=float(R[~mon.isin([6,7,8])].obs_pk.mean()),
 sep25=R[R.ym=='2025-09'].iloc[0][['tr_rmse','tr_bias','Ftrue']].to_dict(),
 apr=R[R.ym.str.endswith('-04')][['ym','tr_rmse']].to_dict('records'))
json.dump(out,open('valsum.json','w'),indent=1); print(out['apr'],out['sep25'],out['absbias'],out['overall'])
hb=np.arange(24)+.5
plt.rcParams.update({'font.size':8,'axes.grid':True,'grid.alpha':.3})
fig,ax=plt.subplots(2,3,figsize=(9.6,5.6))
sel=[('2025-03','Mar 2025 (equinox)'),('2025-06','Jun 2025 (summer)'),('2025-09','Sep 2025 (equinox)'),('2025-12','Dec 2025 (winter)')]
for a,(k,t) in zip(ax.flat[:4],sel):
    o,lo,hi,fit,F,tr,Ft=curves[k]
    a.fill_between(hb,lo,hi,color='0.85',label='Model, F10.7 70–200')
    a.plot(hb,o,'k-',lw=1.8,label='AL945 monthly median'); a.plot(hb,tr,'r-',lw=1.5,label='Model, observed F10.7 = %d'%round(Ft))
    a.plot(hb,fit,color='#1f5fa8',ls='--',lw=1.2,label='Model, best-fit F10.7 = %d'%F)
    a.set(title=t,xlim=(0,24),xlabel='Local solar time (h)',ylabel='foF2 (MHz)'); a.set_xticks(range(0,25,6))
ax[0,0].legend(fontsize=6,loc='lower left')
x=np.arange(len(R)); a=ax[1,1]; a.bar(x,R.tr_rmse,color='#c0392b',label='RMSE'); a.plot(x,R.tr_bias,'k.-',lw=.8,ms=3,label='Bias'); a.axhline(0,color='k',lw=.6)
a.set(title='Error at observed F10.7',ylabel='MHz',xlabel='Month index (Jan 2023 → Jun 2026)'); a.legend(fontsize=6)
a=ax[1,2]; a.plot(x,R.Ftrue,'o-',color='0.3',ms=3,label='Observed F10.7'); a.plot(x,R.Feff,'o-',color='#1f5fa8',ms=3,label='F10.7 needed to fit'); a.set(title='F10.7: observed vs needed',ylabel='sfu',xlabel='Month index (Jan 2023 → Jun 2026)'); a.legend(fontsize=6)
fig.tight_layout(); fig.savefig('fig6_validation.png',dpi=200)
