import numpy as np, json
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=6371.0
P=dict(lat=45.0, doy=80, tau=4.0, eps=0.08, H=60.0, dvirt=40.0, storm_factor=0.55,
       F_low=70., F_high=200., Nm_low=8e11, Nm_high=2.4e12, hm_low=280., hm_high=300.,
       dhm_down=-20., dhm_up=+30., d_fixed=2000.)
def Nm0(F): return P['Nm_low']+(P['Nm_high']-P['Nm_low'])*(F-P['F_low'])/(P['F_high']-P['F_low'])
def hm_of(F): return P['hm_low']+(P['hm_high']-P['hm_low'])*(F-P['F_low'])/(P['F_high']-P['F_low'])
foF2=lambda N:8.98e-6*np.sqrt(N)
dt=0.25; hours=np.arange(0,24+dt/2,dt)
def cos_chi(doy,lat,h):
    dec=23.44*np.sin(np.radians(360*(284+doy)/365))
    ha=15*(h-12)
    return np.sin(np.radians(lat))*np.sin(np.radians(dec))+np.cos(np.radians(lat))*np.cos(np.radians(dec))*np.cos(np.radians(ha))
def Nm_t(Nm0v,doy):
    """continuity eq dN/dt = beta*Nm0*(max(cos chi,0)+eps) - beta*N, periodic steady state"""
    beta=1/P['tau']; a=np.exp(-beta*dt)
    hh=hours[:-1]+dt/2
    q=Nm0v*(np.maximum(cos_chi(doy,P['lat'],hh),0)+P['eps'])
    N=Nm0v*P['eps']
    for _ in range(20):
        out=[]
        for k in range(len(hh)):
            out.append(N); N=N*a+q[k]*(1-a)
    Nseries=np.array(out)            # value at hours[:-1]
    return np.append(Nseries,Nseries[0])
def sec_sph(d,hv):
    phi=d/(2*R); tb=(np.cos(phi)-R/(R+hv))/np.sin(phi)
    beta=np.arctan(tb); s=R/(R+hv)*np.cos(beta); return 1/np.sqrt(1-s**2)
def sec_flat(d,h): return np.sqrt(1+(d/2/h)**2)
def MUF(fo,d,hm): return fo*sec_sph(d,hm+P['dvirt'])
Nl=Nm_t(Nm0(P['F_low']),P['doy']); Nh=Nm_t(Nm0(P['F_high']),P['doy']); Ns=Nh*P['storm_factor']
fl,fh,fs=foF2(Nl),foF2(Nh),foF2(Ns)
hmL,hmH=hm_of(P['F_low']),hm_of(P['F_high']); hmD=hmH+P['dhm_down']; hmU=hmH+P['dhm_up']
i12=np.argmin(abs(hours-12)); i0=0; ipk=np.argmax(fh)
Mq=MUF(fh,P['d_fixed'],hmH); Md=MUF(fs,P['d_fixed'],hmD); Mu=MUF(fs,P['d_fixed'],hmU); Mlow=MUF(fl,P['d_fixed'],hmL)
res=dict(
 fo_low_noon=fl[i12],fo_high_noon=fh[i12],fo_storm_noon=fs[i12],fo_low_pk=fl.max(),fo_high_pk=fh.max(),fo_storm_pk=fs.max(),
 pk_hour_high=hours[ipk],pk_hour_low=hours[np.argmax(fl)],
 fo_night_min_high=fh.min(),fo_night_min_low=fl.min(), hour_min_high=hours[np.argmin(fh)],
 fo_dep_noon=100*(1-fs[i12]/fh[i12]),
 sec2000_quiet=sec_sph(2000,hmH+P['dvirt']),sec2000_down=sec_sph(2000,hmD+P['dvirt']),sec2000_up=sec_sph(2000,hmU+P['dvirt']),
 sec2000_low=sec_sph(2000,hmL+P['dvirt']),
 MUF_low_noon=Mlow[i12],MUF_q_noon=Mq[i12],MUF_d_noon=Md[i12],MUF_u_noon=Mu[i12],
 MUF_q_pk=Mq.max(),MUF_d_pk=Md.max(),MUF_u_pk=Mu.max(),
 MUF_dep_down=100*(1-Md[i12]/Mq[i12]),MUF_dep_up=100*(1-Mu[i12]/Mq[i12]),
 MUF_q_night=Mq.min(),MUF_d_night=Md.min(),
 Nm0_low=Nm0(P['F_low']),Nm0_high=Nm0(P['F_high']),hmL=hmL,hmH=hmH,hmD=hmD,hmU=hmU,
 sec3000=sec_sph(3000,hmH+P['dvirt']),sec4000=sec_sph(4000,hmH+P['dvirt']),
 sec_max=sec_sph(4000,hmH+P['dvirt']),
 flat2000=sec_flat(2000,hmH),flat4000=sec_flat(4000,hmH),
 MUF4000_q_noon=fh[i12]*sec_sph(4000,hmH+P['dvirt']),
 cosnoon=cos_chi(P['doy'],P['lat'],12.0))
# sunrise/sunset-ish: hours cos chi >0
c=cos_chi(P['doy'],P['lat'],hours); res['daylight_h']=float((c>0).sum()*dt)
# seasonal
seas={}
for nm,dd in [('equinox',80),('june',172),('december',355)]:
    N=Nm_t(Nm0(P['F_high']),dd); f=foF2(N); seas[nm]=f
    res['seas_noon_'+nm]=f[i12]; res['seas_pk_'+nm]=f.max(); res['seas_pkh_'+nm]=hours[np.argmax(f)]
# MUF d sensitivity to virtual height offset
for dv in (20,40,60):
    res['MUF3000_noon_dv%d'%dv]=fh[i12]*sec_sph(3000,hmH+dv)
# depression sweep
fac=np.linspace(0.02,1,99)
fo_dep=100*(1-np.sqrt(fac)); Nm_dep=100*(1-fac)
res['fo_dep_for_Nm98']=100*(1-np.sqrt(.02)); res['fo_dep_for_Nm95']=100*(1-np.sqrt(.05)); res['fo_dep_for_Nm70']=100*(1-np.sqrt(.30)); res['fo_dep_for_Nm45']=100*(1-np.sqrt(.55))
res['MUF_dep_Nm98']=100*(1-np.sqrt(.02)); 
# profile
h=np.arange(100,501,1.)
ch=lambda h,N,hm:N*np.exp(.5*(1-(h-hm)/P['H']-np.exp(-(h-hm)/P['H'])))
# ---- figures
plt.rcParams.update({'font.size':9,'axes.grid':True,'grid.alpha':.3,'figure.dpi':200})
B,Rr='#1f5fa8','#c0392b'
fig,ax=plt.subplots(1,2,figsize=(9.2,3.9))
ax[0].plot(hours,fl,color=B,lw=1.6,label='Quiet, low activity (F10.7 = 70)')
ax[0].plot(hours,fh,color=Rr,lw=1.6,label='Quiet, high activity (F10.7 = 200)')
ax[0].plot(hours,fs,color=Rr,lw=1.6,ls='--',label='Prescribed storm, high activity')
ax[0].set(xlim=(0,24),xlabel='Local solar time (h)',ylabel='foF2 (MHz)',title='(a) Critical frequency foF2'); ax[0].set_xticks(range(0,25,4))
ax[0].legend(fontsize=7,loc='upper left',bbox_to_anchor=(0,-0.18),frameon=False)
ax[1].plot(hours,Mq,'k-',lw=1.6,label='Quiet (hm = %d km)'%hmH)
ax[1].plot(hours,Md,'k--',lw=1.6,label='Storm, hm lowered by 20 km')
ax[1].plot(hours,Mu,color='0.45',ls=':',lw=2,label='Storm, hm raised by 30 km')
ax[1].axhline(30,color='0.6',lw=.8); ax[1].text(0.3,30.5,'30 MHz (top of HF band)',fontsize=7,color='0.4'); ax[1].set_ylim(6,32)
ax[1].set(xlim=(0,24),xlabel='Local solar time (h)',ylabel='MUF (MHz)',title='(b) MUF, 2000 km single hop'); ax[1].set_xticks(range(0,25,4))
ax[1].legend(fontsize=7,loc='upper left',bbox_to_anchor=(0,-0.18),frameon=False)
fig.suptitle('Lat 45°N, equinox (day 80), F2 layer, continuity-equation model',fontsize=9,y=1.0)
fig.tight_layout(); fig.savefig('fig1_diurnal.png',bbox_inches='tight'); plt.close()
fig,ax=plt.subplots(figsize=(5.2,4.4))
iN=0
Nnoon=Nh[i12];Nmid=Nh[0]
ax.plot(ch(h,Nnoon,hmH)/1e11,h,color=Rr,lw=1.6,label='Noon, quiet (hm = %d km)'%hmH)
ax.plot(ch(h,Nnoon*P['storm_factor'],hmD)/1e11,h,color=Rr,ls='--',lw=1.6,label='Noon, storm, hm %d km'%hmD)
ax.plot(ch(h,Nnoon*P['storm_factor'],hmU)/1e11,h,color=Rr,ls=':',lw=2,label='Noon, storm, hm %d km'%hmU)
ax.plot(ch(h,Nmid,hmH)/1e11,h,color=B,lw=1.6,label='Midnight, quiet')
ax.set(xlabel='Electron density Ne (10$^{11}$ m$^{-3}$)',ylabel='Height (km)',title='Chapman-α profiles (F10.7 = 200)'); ax.legend(fontsize=7)
fig.tight_layout(); fig.savefig('fig2_profiles.png'); plt.close()
fig,ax=plt.subplots(figsize=(6,4))
d=np.arange(100,4001,50.)
ax.plot(d,fh[i12]*sec_flat(d,hmH),color='0.55',ls='--',label='Flat Earth, true hm (previous version)')
ax.plot(d,fh[i12]*sec_sph(d,hmH+P['dvirt']),color='m',lw=1.8,label='Spherical Earth, virtual height hm + 40 km')
ax.axhline(30,color='0.6',lw=.8); ax.text(100,31,'30 MHz',fontsize=7,color='0.4')
ax.set(xlabel='Ground distance, one hop (km)',ylabel='MUF (MHz)',ylim=(0,80),xlim=(0,4000),title='MUF vs distance, noon foF2 = %.1f MHz'%fh[i12]); ax.legend(fontsize=7,loc='upper left')
fig.tight_layout(); fig.savefig('fig3_muf_distance.png'); plt.close()
fig,ax=plt.subplots(figsize=(6.2,4))
for nm,col,lb in [('equinox','g','Equinox (day 80)'),('june',Rr,'June solstice (day 172)'),('december',B,'December solstice (day 355)')]:
    ax.plot(hours,seas[nm],color=col,lw=1.6,label=lb)
ax.set(xlim=(0,24),xlabel='Local solar time (h)',ylabel='foF2 (MHz)',title='Seasonal foF2, 45°N, quiet, F10.7 = 200'); ax.set_xticks(range(0,25,4)); ax.legend(fontsize=7)
fig.tight_layout(); fig.savefig('fig4_seasonal.png'); plt.close()
fig,ax=plt.subplots(figsize=(6,4))
ax.plot(Nm_dep,fo_dep,'k-',lw=1.6)
for nd,lb,ha in [(45,'Prescribed here (45%)','left'),(70,'Gordiyenko TEC ~70%','left'),(95,'Themens ~95% (factor 20)','right'),(98,'Chen up to 98%','right')]:
    ax.plot(nd,100*(1-np.sqrt(1-nd/100)),'o',ms=5,color=Rr if nd==45 else B,mfc=('white' if nd==70 else None))
ax.annotate('Prescribed here\nNm −45%, foF2 −26%',(45,25.8),(8,48),fontsize=7,arrowprops=dict(arrowstyle='-',lw=.6))
ax.annotate('TEC −70%\n(not NmF2)',(70,100*(1-np.sqrt(.3))),(52,23),fontsize=7,arrowprops=dict(arrowstyle='-',lw=.6))
ax.annotate('Themens: factor 20\n(Nm −95%, vs enhanced state)',(95,100*(1-np.sqrt(.05))),(55,92),fontsize=7,arrowprops=dict(arrowstyle='-',lw=.6))
ax.annotate('Chen: up to −98%',(98,100*(1-np.sqrt(.02))),(62,103),fontsize=7,arrowprops=dict(arrowstyle='-',lw=.6))
ax.set(xlabel='Peak-density (NmF2) depression (%)',ylabel='Equivalent foF2 depression (%)',xlim=(0,100),ylim=(0,110),title='foF2 depression implied by a given NmF2 depression')
fig.tight_layout(); fig.savefig('fig5_sensitivity.png'); plt.close()
json.dump({k:float(v) for k,v in res.items()},open('results.json','w'),indent=1)
for k,v in res.items(): print(f'{k:22s} {float(v):.3f}')
