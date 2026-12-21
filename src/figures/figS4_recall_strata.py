"""Fig. S4: detection recall (IoU >= 0.50) by season, crown position and crown size on the 18 test images.
Input: data/segmentation/test_set_evaluation.json (written by src/evaluation/test_set_evaluation.py;
set FIGS4_INPUT to use a fresh run). Output: outputs/figures/FigS4_recall_strata.*"""
import os, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2])); import config
import json,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'savefig.dpi':600,'savefig.bbox':'tight','axes.spines.top':False,'axes.spines.right':False})
s=json.load(open(os.environ.get('FIGS4_INPUT', config.DATA_ROOT/'segmentation'/'test_set_evaluation.json')))['stratified_recall']
rows=[('All test images',None),('Dormant season (Sony camera, 11 Jan 2021)','season=2021'),('2022 (Canon EOS 6D)','season=2022'),('2023 (DJI Zenmuse L1)','season=2023'),('2024 (DJI Zenmuse H20T)','season=2024'),
('Crown wholly inside image','position=interior'),('Crown truncated by image border','position=edge'),('Crown larger than image median','size=large'),('Crown smaller than image median','size=small')]
vals=[];lab=[]
for l,k in rows:
    if k is None: d=sum(v['detected'] for kk,v in s.items() if kk.startswith('position=')); t=sum(v['total'] for kk,v in s.items() if kk.startswith('position='))
    else: d,t=s[k]['detected'],s[k]['total']
    vals.append(d/t); lab.append(f'{l} (n = {t:,})')
f,a=plt.subplots(figsize=(5.5,3.0)); y=range(len(vals))[::-1]
cols=['#555']+['#3A6FB7']*4+['#E07B00']*2+['#2E8B57']*2
a.barh(list(y),vals,color=cols,height=0.62)
for yy,v in zip(y,vals): a.text(v+0.005,yy,f'{v:.3f}',va='center',fontsize=7)
a.set_axisbelow(True); a.set_yticks(list(y),lab); a.set_xlim(0.6,1.03); a.set_xlabel('Detection recall (IoU ≥ 0.50)'); a.grid(axis='x',color='#eee')
O=str(config.out_dir('figures')/'FigS4_recall_strata')
f.savefig(O+'.png'); f.savefig(O+'.tif',pil_kwargs={'compression':'tiff_lzw'}); f.savefig(O+'.pdf'); print(vals)
