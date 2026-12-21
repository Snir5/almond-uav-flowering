"""Fig. S1: crown-separation steps (adaptive watershed) illustrated on a synthetic three-crown mask.
Output: outputs/figures/FigS1_watershed_steps.*"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2])); import config
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import ndimage as ndi
from skimage import measure, segmentation as seg, color
from skimage.feature import peak_local_max
from skimage.segmentation import find_boundaries
from skimage.morphology import binary_dilation, disk
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'savefig.dpi':600,'savefig.bbox':'tight'})
H=W=400; yy,xx=np.mgrid[:H,:W]; rng=np.random.default_rng(3)
def blob(cx,cy,r):
    th=np.arctan2(yy-cy,xx-cx); rr=r*(1+0.08*np.sin(5*th+rng.uniform(0,6))+0.05*np.sin(9*th))
    return np.hypot(xx-cx,yy-cy)<rr
mask=blob(150,200,48)|blob(225,195,45)|blob(290,205,42)
noise=blob(330,90,11)|blob(70,310,10)
m=mask|noise
dist=ndi.distance_transform_edt(m)
pk=peak_local_max(dist,min_distance=25,labels=m)
mk=np.zeros_like(m,int); mk[tuple(pk.T)]=np.arange(1,len(pk)+1)
lab=seg.watershed(-dist,mk,mask=m)
regs=measure.regionprops(lab); med=np.median([r.area for r in regs]); mina=max(200,0.2*med)
keep=np.zeros_like(lab); c=1; removed=[]
for r in regs:
    if r.area>=mina and r.solidity>=0.7: keep[lab==r.label]=c; c+=1
    else: removed.append(r.centroid)
b=binary_dilation(find_boundaries(keep,mode='outer'),disk(1)); sep=keep.copy(); sep[b]=0
def rgb(l): return color.label2rgb(l,bg_label=0,bg_color=(0,0,0),colors=[matplotlib.colors.to_rgb(c) for c in ['#E8C4A0','#B8862B','#3C8DDE','#6FB1E8','#5BA35B']])
f,ax=plt.subplots(2,4,figsize=(7.48,4.1))
A=ax.flat
A[0].imshow(m,cmap='gray'); A[0].set_title('(a) Canopy mask\n(touching crowns, small noise)')
im=A[1].imshow(dist,cmap='magma'); A[1].set_title('(b) Distance transform\n(distance to mask edge)')
cb=f.colorbar(im,ax=A[1],fraction=0.046,pad=0.02); cb.set_label('pixels',fontsize=7); cb.ax.tick_params(labelsize=6)
A[2].imshow(dist,cmap='magma'); A[2].plot(pk[:,1],pk[:,0],'*',color='#4DE1FF',ms=9,mec='k',mew=0.5); A[2].set_title('(c) Local maxima\n(min. distance 25 px)')
A[3].imshow(rgb(lab)); A[3].set_title('(d) Watershed regions\n(one per marker)')
A[4].imshow(rgb(keep))
for cy,cx in removed: A[4].add_patch(plt.Circle((cx,cy),18,fill=False,ec='#E74C3C',lw=1.2))
A[4].set_title('(e) Area and solidity filter\n(small fragments removed)')
A[5].imshow(rgb(sep)); A[5].set_title('(f) Boundary separation\n(2 px gap between crowns)')
A[6].imshow(np.ones((H,W,3))*np.array([0.95,0.95,0.95])); A[6].imshow(np.ma.masked_where(sep==0,sep),cmap='tab10',vmin=0,vmax=9,alpha=0.9)
for r in measure.regionprops(sep): A[6].text(r.centroid[1],r.centroid[0],str(r.label),ha='center',va='center',fontsize=8,color='white',weight='bold')
A[6].set_title(f'(g) Final tree instances\n(n = {sep.max()})')
for a in A: a.set_xticks([]); a.set_yticks([]); a.title.set_fontsize(7.5)
A[7].axis('off')
for a in A[:7]:
    a.set_xlim(40,370); a.set_ylim(350,50)
f.tight_layout()
O=str(config.out_dir('figures')/'FigS1_watershed_steps')
f.savefig(O+'.png'); f.savefig(O+'.tif',pil_kwargs={'compression':'tiff_lzw'}); f.savefig(O+'.pdf')
print(len(pk),sep.max(),len(removed))
