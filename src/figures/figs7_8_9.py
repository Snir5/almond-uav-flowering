"""Paper Figs 7, 8 and 9.

Fig 7: normalized EBI by cultivar per season (one-way ANOVA in the panel titles).
Fig 8: tree-level normalized EBI maps per season.
Fig 9: (a) cultivar-mean normalized EBI per season with seasonal Chill Portions (climate_seasonal.csv, column Chill_Portions);
       (b) date of 50% bloom (t50) against GDD 1 Jan to 28 Feb. Panel (b) needs the cultivar-season t50 table,
       derived from the growers' phenology survey (available on request, see README); without it only panel (a) is drawn.
Inputs: data/trees_plot_zones.csv, data/climate_seasonal.csv, optional config.T50_CSV. Output: outputs/figures/.
"""
import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import stats
import os, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2])); import config
O=str(config.out_dir('figures'))+os.sep
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,
 'axes.titlesize':10,'axes.labelsize':9,'legend.frameon':False,'savefig.dpi':600,'savefig.bbox':'tight'})
C={'54':'#2E8B57','UEF':'#3A6FB7','53':'#C0392B'}
LAB={'54':'Cultivar 54','UEF':'UEF','53':'Cultivar 53'}
ORD=['54','53','UEF']; Y=['2021','2022','2023','2024']
t=pd.read_csv(config.DATA_ROOT/'trees_plot_zones.csv',dtype={'cultivar':str}); t['cultivar']=t.cultivar.astype(str); print(t.cultivar.value_counts().to_dict())
log=[]
def save(f,name):
    for ext in ['png','tif']:
        f.savefig(O+name+'.'+ext, **({'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tif' else {}))
    f.savefig(O+name+'.pdf'); plt.close(f)
# Fig 7
f,ax=plt.subplots(1,4,figsize=(7.48,2.6),sharey=True)
for a,y in zip(ax,Y):
    g=[t.loc[t.cultivar==c,'EBI_Norm_'+y].dropna() for c in ORD]
    F,p=stats.f_oneway(*g); log.append(f'Fig7 {y}: F={F:.1f} p={p:.2g} n={[len(x) for x in g]}')
    b=a.boxplot(g,widths=0.6,patch_artist=True,showfliers=False,medianprops=dict(color='k',lw=1))
    for pa,c in zip(b['boxes'],ORD): pa.set_facecolor(C[c]); pa.set_alpha(0.55)
    a.set_xticks([1,2,3],['54','53','UEF']); a.set_xlabel('Cultivar')
    ps='p < 0.001' if p<0.001 else f'p = {p:.3f}'
    a.set_title(f'{y}\nF = {F:.0f}, {ps}',fontsize=9); a.grid(axis='y',color='#e5e5e5',lw=0.6)
ax[0].set_ylabel('Normalized EBI')
save(f,'Fig7_EBI_by_cultivar')
# Fig 8
f,ax=plt.subplots(2,2,figsize=(7.48,7.0))
for a,y in zip(ax.flat,Y):
    s=t.dropna(subset=['EBI_Norm_'+y]); v=s['EBI_Norm_'+y]
    sc=a.scatter(s.x_local,s.y_local,c=v,cmap='RdYlGn',vmin=0.40,vmax=0.70,s=2.2,lw=0)
    a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
    for sp in a.spines.values(): sp.set_visible(False)
    a.set_title(f'{y} (n = {len(s)}, mean = {v.mean():.3f})',fontsize=9)
    log.append(f'Fig8 {y}: n={len(s)} mean={v.mean():.3f}')
x0,y0=t.x_local.min(),t.y_local.min()
ax[1,0].plot([x0,x0+50],[y0-8,y0-8],'k',lw=1.5); ax[1,0].text(x0+25,y0-14,'50 m',ha='center',va='top',fontsize=8)
ax[0,0].annotate('N',xy=(t.x_local.max(),t.y_local.max()+10),xytext=(t.x_local.max(),t.y_local.max()-20),ha='center',arrowprops=dict(arrowstyle='-|>',color='k'),fontsize=9)
cb=f.colorbar(sc,ax=ax,shrink=0.6,pad=0.02); cb.set_label('Normalized EBI')
save(f,'Fig8_EBI_maps')
# Fig 9
cs=pd.read_csv(config.DATA_ROOT/'climate_seasonal.csv')
cp={int(r.season):int(r.Chill_Portions) for r in cs.itertuples()}
HAS_T50=Path(config.T50_CSV).exists()
if HAS_T50:
    tc=pd.read_csv(config.T50_CSV,dtype={'cultivar':str})
    f,(a,b)=plt.subplots(1,2,figsize=(7.48,3.0))
else:
    print('t50 table not found at', config.T50_CSV, '- drawing panel (a) only')
    f,a=plt.subplots(1,1,figsize=(3.74,3.0))
xs=np.arange(4)
for c in ['54','UEF','53']:
    m=[t.loc[t.cultivar==c,'EBI_Norm_'+y].mean() for y in Y]
    a.plot(xs,m,'-o',color=C[c],lw=1.8,ms=5,label=LAB[c],mec='white',mew=0.8)
    log.append(f'Fig9a {c}: '+', '.join(f'{v:.3f}' for v in m))
a.set_xticks(xs,[f'{y}\n{cp[int(y)]} CP' for y in Y]); a.set_ylabel('Mean normalized EBI')
a.set_xlabel('Season (chill portions to 28 Feb)'); a.grid(axis='y',color='#e5e5e5',lw=0.6); a.legend(fontsize=8)
a.set_title('(a)',loc='left')
if HAS_T50:
    for c in ['54','UEF','53']:
        s=tc[tc.cultivar==c]; b.scatter(s.GDD_JanFeb,s.t50_doy,color=C[c],s=36,label=LAB[c],edgecolor='white',lw=0.8,zorder=3)
    r,p=stats.pearsonr(tc.GDD_JanFeb,tc.t50_doy); k=np.polyfit(tc.GDD_JanFeb,tc.t50_doy,1)
    xx=np.linspace(tc.GDD_JanFeb.min(),tc.GDD_JanFeb.max(),10); b.plot(xx,np.polyval(k,xx),'--',color='#444',lw=1)
    b.text(0.97,0.05,f'r = +{r:.2f}, p = {p:.3f}\nn = {len(tc)} cultivar-seasons',transform=b.transAxes,ha='right',va='bottom',fontsize=8)
    b.set_xlabel('Growing degree-days, 1 Jan to 28 Feb (base 4.5 °C)'); b.set_ylabel('Day of year of 50% open bloom')
    b.grid(color='#e5e5e5',lw=0.6); b.legend(fontsize=8,loc='upper left'); b.set_title('(b)',loc='left')
    log.append(f'Fig9b r={r:.3f} p={p:.3f}')
f.tight_layout(); save(f,'Fig9_climate_bloom')
open(O+'figure_values_check.txt','w').write('\n'.join(log)+'\n'); print('\n'.join(log))
