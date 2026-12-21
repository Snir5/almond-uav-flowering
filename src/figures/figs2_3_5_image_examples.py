"""Paper Figs 2, 3 and 5 for one test image: preprocessing steps (Fig 2), RGB / annotation / predicted mask (Fig 3),
and instance separation (Fig 5). Uses the standalone predictor (src/segmentation/predict_standalone.py) with the
deterministic transform. Needs the annotated test set (config.TEST_SET_DIR, COCO export) and the model weights.
Usage: python src/figures/figs2_3_5_image_examples.py <test image file name>
Output: outputs/figures/"""
import sys,json,numpy as np,cv2,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2])); import config
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'segmentation')); import predict_standalone as P, torch
from skimage.segmentation import find_boundaries
from skimage import color
T=str(config.TEST_SET_DIR)+'/'
O=str(config.out_dir('figures'))+'/'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'savefig.dpi':600,'savefig.bbox':'tight'})
coco=json.load(open(T+'_annotations.coco.json'))
def save(f,name):
    f.savefig(O+name+'.png'); f.savefig(O+name+'.tif',pil_kwargs={'compression':'tiff_lzw'}); f.savefig(O+name+'.pdf'); plt.close(f)
def gt_mask(fname):
    im=[i for i in coco['images'] if i['file_name']==fname][0]
    m=np.zeros((im['height'],im['width']),np.uint8); n=0
    for a in coco['annotations']:
        if a['image_id']==im['id'] and a.get('segmentation'):
            for s in a['segmentation']:
                cv2.fillPoly(m,[np.array(s).reshape(-1,2).astype(np.int32)],1)
            n+=1
    return m,n
fname=sys.argv[1]
model=P.load_model(str(config.MODEL_PATH),'cpu'); tr=P.build_transform(deterministic=True)
torch.manual_seed(0)
img,labels=P.predict_image(T+fname,model,'cpu',tr)
# semantic prediction at full res
t=tr(image=img)['image'].unsqueeze(0)
with torch.no_grad(): prob=torch.sigmoid(model(t))[0,0].numpy()
pred=cv2.resize((prob>0.5).astype(np.uint8),(img.shape[1],img.shape[0]),interpolation=cv2.INTER_NEAREST)
gt,ngt=gt_mask(fname)
inter=(pred&gt).sum(); dice=2*inter/(pred.sum()+gt.sum()); iou=inter/((pred|gt).sum())
print(fname,'trees',labels.max(),'gt anns',ngt,'dice',round(dice,3),'iou',round(iou,3))
def off(a,t):
    a.imshow_ = None; a.set_title(t,fontsize=9); a.axis('off')
# Fig 3
f,ax=plt.subplots(1,3,figsize=(7.48,2.0))
ax[0].imshow(img); off(ax[0],'(a) RGB image')
ax[1].imshow(gt,cmap='gray'); off(ax[1],'(b) Manual annotation')
ax[2].imshow(pred,cmap='gray'); off(ax[2],'(c) Predicted canopy mask')
save(f,'Fig3_prediction_example')
# Fig 5
ov=img.copy(); ov[pred>0]=(0.55*ov[pred>0]+0.45*np.array([40,200,60])).astype(np.uint8)
inst=(color.label2rgb(labels,image=img/255.,bg_label=0,alpha=0.45)*255).astype(np.uint8)
b=find_boundaries(labels,mode='outer'); b=cv2.dilate(b.astype(np.uint8),np.ones((5,5),np.uint8))>0
bd=img.copy(); bd[b]=[255,255,0]
f,ax=plt.subplots(1,5,figsize=(7.48,1.9))
for a,im,tt in zip(ax,[img,gt,ov,inst,bd],['(a) RGB image\n ','(b) Manual\nannotation','(c) Predicted\ncanopy mask','(d) Tree instances\n(n = %d)'%labels.max(),'(e) Crown\nboundaries']):
    a.imshow(im,cmap='gray' if im.ndim==2 else None); off(a,tt)
for a in ax: a.title.set_fontsize(7.5)
save(f,'Fig5_instance_example')
# Fig 2 preprocessing
s1=P.gray_world_wb(img); s2=P.adaptive_gamma(s1); s3=P.adaptive_clahe(s2)
s4=cv2.resize(s3,(1024,1024))
f,ax=plt.subplots(1,5,figsize=(7.48,1.9))
for a,im,tt in zip(ax,[img,s1,s2,s3,s4],['(a) Raw image\n ','(b) Gray-world\nwhite balance','(c) Adaptive\ngamma','(d) Adaptive CLAHE\n(V channel)','(e) Resized to\n1024 × 1024']):
    a.imshow(im); off(a,tt); a.title.set_fontsize(7.5)
save(f,'Fig2_preprocessing')
