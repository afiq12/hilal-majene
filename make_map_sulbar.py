"""make_map_sulbar.py - Peta peluang efektif rukyat Sulawesi Barat per musim dari output/grid/ringkasan_grid.csv,
dengan garis pantai (GSHHS lewat paket basemap) dan batas sel CERES 1 derajat (awan dan AOD)."""
import os, sys, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from mpl_toolkits.basemap import Basemap
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'figure.facecolor':'#fcfcfb','axes.facecolor':'#eef3f8'})
HERE=os.path.dirname(os.path.abspath(__file__)); EN=os.environ.get('LANG_FIG','id')=='en'
FIG=os.path.join(HERE,'output','fig','en' if EN else ''); os.makedirs(FIG,exist_ok=True)
T=lambda id_,en: en if EN else id_
kref=float(sys.argv[1]) if len(sys.argv)>1 else 0.35
g=pd.read_csv(os.path.join(HERE,'output','grid','ringkasan_grid.csv')); g=g[g.k_ref==kref]
cmap=LinearSegmentedColormap.from_list('blues',['#f3f7fd','#cde2fb','#86b6ef','#3987e5','#1c5cab','#0d366b'])
label={'majene':'Majene','polewali':'Polewali','mamuju':'Mamuju','mamuju_tengah':'Mamuju Tengah','pasangkayu':'Pasangkayu','mamasa':'Mamasa','laut_barat_mamuju':T('laut (Mamuju)','sea (Mamuju)'),'laut_barat_majene':T('laut (Majene)','sea (Majene)')}
off={'majene':(9,-16),'polewali':(9,5),'mamuju':(9,5),'mamuju_tengah':(9,5),'pasangkayu':(9,5),'mamasa':(9,-16),'laut_barat_mamuju':(0,14),'laut_barat_majene':(0,14)}
fig,axes=plt.subplots(1,2,figsize=(11,6.2),constrained_layout=True)
vmax=max(12,g.pct_fisis_dan_awan.max()); norm=Normalize(0,vmax)
for ax,season in zip(axes,('hujan','kemarau')):
    m=Basemap(projection='cyl',llcrnrlon=117.7,urcrnrlon=120.6,llcrnrlat=-4.1,urcrnrlat=-0.7,resolution='i',ax=ax)
    m.fillcontinents(color='#f4f1e8',lake_color='#eef3f8',zorder=1); m.drawcoastlines(linewidth=0.7,color='#52514e',zorder=2)
    m.drawparallels(np.arange(-4,0,1),labels=[1,0,0,0],linewidth=0.6,color='#898781',dashes=[3,3],fontsize=9,zorder=2)
    m.drawmeridians(np.arange(118,121,1),labels=[0,0,0,1],linewidth=0.6,color='#898781',dashes=[3,3],fontsize=9,zorder=2)
    s=g[g.musim==season]
    for _,r in s.iterrows():
        ax.scatter(r.lon,r.lat,s=380,color=cmap(norm(r.pct_fisis_dan_awan)),edgecolor='#52514e',lw=0.8,zorder=4)
        ha='center' if r.nama.startswith('laut') else 'left'
        ax.annotate(f"{label[r.nama]}: {r.pct_fisis_dan_awan:.0f} % ({int(r.n_fisis_dan_awan)}/{int(r.N_mabims_harian)}), k = {r.k_V_median:.2f}",(r.lon,r.lat),xytext=off[r.nama],textcoords='offset points',fontsize=7.5,ha=ha,color='#0b0b0b',zorder=5,
                    bbox=dict(boxstyle='round,pad=0.15',fc='white',ec='none',alpha=0.75))
    ax.set_title(T(f'Musim {season}','Wet season (Nov–Apr)' if season=='hujan' else 'Dry season (May–Oct)'),loc='left',fontsize=11,color='#0b0b0b')
sm=plt.cm.ScalarMappable(cmap=cmap,norm=norm); cb=fig.colorbar(sm,ax=axes,shrink=0.75,pad=0.02); cb.set_label(T('% malam lolos MABIMS: di atas ambang dan awan harian ≤ 70 %','% of MABIMS-passing evenings above threshold with daily cloud ≤ 70 %')); cb.outline.set_visible(False)
fig.savefig(os.path.join(FIG,'fig8_peta_zona_sulbar.png'),dpi=300); fig.savefig(os.path.join(FIG,'fig8_peta_zona_sulbar.pdf')); print('ok')
