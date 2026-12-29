"""make_figures_calib.py - Gambar 6 (sensitivitas k_ref) dan 7 (k_crit vs k aktual), kalibrasi langsung v1.1.0."""
import os, sys
import pandas as pd, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from calibrate import load, calibrate, delta_for, k_crit
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c3c2b7','axes.labelcolor':'#52514e','xtick.color':'#898781','ytick.color':'#898781','grid.color':'#e1e0d9','axes.grid':True,'axes.axisbelow':True,'figure.facecolor':'#fcfcfb','axes.facecolor':'#fcfcfb'})
BLUE,ORANGE,INK='#2a78d6','#eb6834','#0b0b0b'
HERE=os.path.dirname(os.path.abspath(__file__)); EN=os.environ.get('LANG_FIG','id')=='en'
FIG=os.path.join(HERE,'output','fig','en' if EN else ''); os.makedirs(FIG,exist_ok=True)
T=lambda id_,en: en if EN else id_
def _finalize(fig):
    if EN:
        for ax in fig.axes:
            for loc in ('left','center','right'):
                if ax.get_title(loc=loc): ax.set_title('',loc=loc)
        try: fig.suptitle('')
        except Exception: pass

path=sys.argv[1] if len(sys.argv)>1 else os.path.join(HERE,'output','hilal_majene_2000_2030.csv')
d,K,V=load(path); d=calibrate(d,K,V)
mab=d.mabims_topo.astype(bool).values; Vp=d.V_phys.replace(-np.inf,np.nan).values
daily=(d.met_source=='csv').values          # malam dengan semua masukan atmosfer harian (2001 s.d. pertengahan 2026)
clok=d.CLOUD_AMT.values<=70; cl_lab=T('awan harian','daily cloud')
_cal=os.path.join(HERE,'output','hilal_majene_2000_2030_calibrated.csv')
if os.path.exists(_cal) and 'CLOUD_TWI' in pd.read_csv(_cal,nrows=1).columns:   # awan jam senja (cloud_hourly.py), bila tersedia
    tw=pd.read_csv(_cal).set_index('date_local').CLOUD_TWI.reindex(d.date_local).values
    daily=daily&np.isfinite(tw); clok=tw<=70; cl_lab=T('awan senja','twilight cloud')
krefs=np.linspace(0.2,0.6,41); fig,ax=plt.subplots(1,2,figsize=(10,4.2),constrained_layout=True)
deltas=[delta_for(d,K,V,k) for k in krefs]
allp=[100*np.mean(~(Vp[mab]+dl>=0)) for dl in deltas]
ax[0].plot(krefs,allp,color=INK,lw=2,label=T('semua (N = 215)','all (N = 215)'))
for season,c in (("hujan",BLUE),("kemarau",ORANGE)):
    sel=(d.season==season).values; lab=T(f'musim {season}','wet season' if season=='hujan' else 'dry season')
    ax[0].plot(krefs,[100*np.mean(~(Vp[mab&sel]+dl>=0)) for dl in deltas],color=c,lw=1.5,label=lab)
    m=mab&sel&daily
    ax[1].plot(krefs,[100*np.mean((Vp[m]+dl>=0)&clok[m]) for dl in deltas],color=c,lw=2,label=lab+f' (N = {m.sum()})')
for a_ in ax:
    a_.axvspan(0.25,0.35,color='#898781',alpha=.08,lw=0); a_.set_xlabel(T('k_ref (mag/airmass)','$k_{\\rm ref}$ (mag per air mass)')); a_.legend(frameon=False,fontsize=9)
ax[0].set_ylabel(T('% lolos MABIMS tetapi V_cal < 0','% of MABIMS-passing evenings with $V_{\\rm cal}$ < 0')); ax[0].set_ylim(40,100)
ax[1].set_ylabel(T('% lolos MABIMS, fisis, dan ','% above threshold and ')+cl_lab+' ≤ 70 %')
_finalize(fig)
fig.savefig(os.path.join(FIG,'fig6_sensitivitas_kref.png'),dpi=300); fig.savefig(os.path.join(FIG,'fig6_sensitivitas_kref.pdf'))
fig,a_=plt.subplots(figsize=(7,3.8),constrained_layout=True); bins=np.linspace(0,1.1,23)
for season,c in (("hujan",BLUE),("kemarau",ORANGE)):
    sel=mab&(d.season==season).values
    a_.hist(d.loc[sel,'k_crit_k0.35'],bins=bins,histtype='step',lw=2,color=c,label=T(f'k_crit, {season} (N={sel.sum()})',f"$k_{{\\rm crit}}$, {'wet' if season=='hujan' else 'dry'} season (N={sel.sum()})"))
    a_.hist(d.loc[sel,'k_total'],bins=bins,histtype='stepfilled',alpha=.15,color=c,lw=0,label=T(f'k aktual, {season}',f"actual $k_V$, {'wet' if season=='hujan' else 'dry'} season"))
a_.set_xlabel(T('k_V (mag/airmass)','$k_V$ (mag per air mass)')); a_.set_ylabel(T('jumlah malam','number of evenings')); a_.legend(frameon=False,fontsize=8)
_finalize(fig)
fig.savefig(os.path.join(FIG,'fig7_kcrit_vs_kaktual.png'),dpi=300); fig.savefig(os.path.join(FIG,'fig7_kcrit_vs_kaktual.pdf'))
print('ok')
