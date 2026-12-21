"""Fig. S3: training and validation loss, Dice and IoU of the final UNet++ model over 20 epochs.
Input: data/segmentation/training_history.csv (per-epoch values of the production run). Output: outputs/figures/"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).resolve().parents[2])); import config
O=str(config.out_dir('figures'))+'/'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,
 'axes.titlesize':10,'axes.labelsize':9,'legend.frameon':False,'savefig.dpi':600,'savefig.bbox':'tight'})
def save(f,name):
    for ext in ['png','tif']:
        f.savefig(O+name+'.'+ext, **({'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tif' else {}))
    f.savefig(O+name+'.pdf'); plt.close(f)
log=[]
L=pd.read_csv(config.DATA_ROOT/'segmentation'/'training_history.csv').to_numpy(float)
e=L[:,0]; best=int(e[np.argmax(L[:,4])])
f,(a,b)=plt.subplots(1,2,figsize=(7.48,2.8))
a.plot(e,L[:,1],'-o',color='#3A6FB7',ms=3,lw=1.4,label='Training'); a.plot(e,L[:,2],'-o',color='#E07B00',ms=3,lw=1.4,label='Validation')
a.set_ylabel('Loss'); a.set_title('(a)',loc='left')
b.plot(e,L[:,3],'-',color='#3A6FB7',lw=1.4,label='Dice, training'); b.plot(e,L[:,4],'-',color='#E07B00',lw=1.4,label='Dice, validation')
b.plot(e,L[:,5],'--',color='#3A6FB7',lw=1.2,label='IoU, training'); b.plot(e,L[:,6],'--',color='#E07B00',lw=1.2,label='IoU, validation')
b.set_ylabel('Score'); b.set_title('(b)',loc='left'); b.legend(fontsize=7,ncol=2,loc='lower right')
for x in (a,b):
    x.axvline(best,color='#888',lw=0.8,ls=':'); x.set_xlabel('Epoch'); x.set_xticks([1,5,10,15,20]); x.grid(color='#eee',lw=0.6)
a.legend(fontsize=8); a.text(best-0.3,0.31,f'Selected\nepoch {best}',fontsize=7,color='#555',ha='right',va='top')
log.append(f'S3 best epoch {best} val dice {L[best-1,4]} val iou {L[best-1,6]}')
f.tight_layout(); save(f,'FigS3_training_curves')
print('\n'.join(log))
