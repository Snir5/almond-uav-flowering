"""Fig. S2: Stage 3 workflow diagram (drawn with matplotlib). Output: outputs/figures/FigS2_stage3_workflow.png"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2])); import config
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
W,H=1496,1845
fig=plt.figure(figsize=(W/200,H/200),dpi=600)
ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,W); ax.set_ylim(H,0); ax.axis('off')
FS=7.4
GREY='#666666'; TXT='#222222'; SUB='#444444'
plt.rcParams['font.family']='Liberation Sans'
def box(x0,y0,x1,y1,title,lines,fc='white',ec=GREY,lw=1.0,ls='-',tsize=FS+1.2):
    ax.add_patch(FancyBboxPatch((x0,y0),x1-x0,y1-y0,boxstyle='round,pad=0,rounding_size=10',fc=fc,ec=ec,lw=lw,ls=ls))
    cx=(x0+x1)/2
    if title: ax.text(cx,y0+32,title,ha='center',va='center',fontsize=tsize,fontweight='bold',color=TXT)
    for k,l in enumerate(lines): ax.text(cx,y0+66+28*k,l,ha='center',va='center',fontsize=FS,color=SUB)
def arr(x0,y0,x1,y1,ls='-'):
    ax.add_patch(FancyArrowPatch((x0,y0),(x1,y1),arrowstyle='-|>',mutation_scale=8,color=GREY,lw=1.0,ls=ls,shrinkA=0,shrinkB=0))
def line(xs,ys,ls='-'): ax.plot(xs,ys,color=GREY,lw=1.0,ls=ls)
def lab(y,a,b):
    ax.text(40,y,a,fontsize=FS+0.6,fontweight='bold',color=TXT,va='center')
    if b:
        for k,l in enumerate(b): ax.text(40,y+25+25*k,l,fontsize=FS,color=SUB,va='center')
for y in [192,443,774,967,1213,1459,1648]: line([40,1456],[y,y]); ax.lines[-1].set_color('#d8d8d8')
INP='#edf1f4'
lab(95,'Inputs',[])
box(342,33,675,158,'Stage 2 outputs',['UAV frames + canopy masks','Four seasons, 2021 to 2024'],fc=INP)
box(708,33,1040,158,'Reference orthomosaics',['Laboratory RGB orthomosaic','per season, 1.5 to 3.9 cm GSD'],fc=INP)
box(1074,33,1406,158,'RTK-GNSS survey',['Surveyed positions of','individual trees'],fc=INP)
lab(300,'Section 2.5.1',['Georeferencing'])
box(342,226,675,405,'Image georeferencing',['EXIF position \u2192 UTM 36N','Centre \u2192 upper-left corner (0.02 m)','4-band GeoTIFF (RGB + mask)','2021: Metashape camera positions'])
box(708,226,1040,405,'Reference preparation',['R, G, B bands extracted','2nd to 98th percentile stretch','8-bit RGB GeoTIFF','LZW compression, tiled'])
arr(508,158,508,226); arr(874,158,874,226)
arr(508,405,508,482); arr(874,405,874,482); ax.text(884,425,'reference',fontsize=FS,style='italic',color=SUB,va='center')
lab(585,'Section 2.5.2',['Hierarchical','registration'])
ax.add_patch(FancyBboxPatch((342,482),1064,258,boxstyle='round,pad=0,rounding_size=10',fc='none',ec=GREY,lw=1.0,ls=(0,(4,3))))
ax.text(874,510,'Register Raster (ArcGIS Pro): first-order polynomial, automatic GCPs',ha='center',va='center',fontsize=FS+1.2,fontweight='bold',color=TXT)
box(358,548,668,720,'Phase A: direct',['RMS < 2 m','then < 5 m','then < 10 m'])
box(720,548,1029,720,'Phase B: GNSS offset',['Mean offset of the last','10 registered images','added before retry'])
box(1080,548,1390,720,'Phase C: CDF matching',['Histogram matching on a','temporary copy only','Failed \u2192 image excluded'])
arr(668,634,720,634); ax.text(694,618,'failed',fontsize=FS,style='italic',color=SUB,ha='center',va='center')
arr(1029,634,1080,634); ax.text(1055,618,'failed',fontsize=FS,style='italic',color=SUB,ha='center',va='center')
arr(874,740,874,808)
ax.text(1425,757,'misaligned: tighten RMS and rerun',fontsize=FS,style='italic',color=SUB,ha='right',va='center')
line([1406,1436,1436],[870,870,612],ls=(0,(4,3))); arr(1436,612,1406,612)
lab(857,'Section 2.5.2',['Quality assurance'])
box(342,808,1406,934,'Visual quality assurance',['10 to 20% of registered images overlaid on the reference;','checked for misalignment, color jumps and regional offsets'])
arr(508,934,508,1000)
lab(1063,'Section 2.5.3',['Quality filtering','and mosaicking'])
box(342,1000,675,1180,'Quality filtering',['\u2265 10 GCPs','Mean GCP shift \u2264 15 m','Max GCP shift \u2264 40 m','Extent \u2264 1.5 \u00d7 median'])
box(708,1000,1040,1180,'Mosaic construction',['15 m spatial thinning','Voronoi seamlines','10-pixel blend','Batches of 200 images'])
box(1074,1000,1406,1180,'Seasonal mosaics',['4-band analytical (LZW)','RGB display (JPEG)','One registered mosaic','per season, 2021 to 2024'])
arr(675,1090,708,1090); arr(1040,1090,1074,1090)
line([1165,1165,508],[1180,1213,1213]); arr(508,1213,508,1246); ax.text(874,1198,'2021 mosaic',fontsize=FS,style='italic',color=SUB,ha='center',va='center')
arr(1315,1180,1315,1246); ax.text(1305,1226,'2022 to 2024 mosaics',fontsize=FS,style='italic',color=SUB,ha='right',va='center')
lab(1310,'Section 2.5.4',['Persistent tree','identification'])
box(342,1246,675,1426,'Tree-zone raster (2021)',['Planting grid from rows','One seed per tree position','Canopy \u2192 nearest seed','1,376 tree zones in the plot'],fc='#e6eef8',ec='#2a6db5',lw=1.8)
box(708,1246,1040,1426,'Cross-season offset',['Footprint-shape matching','Red-green overlay check','No phase correlation','(row aliasing)'])
box(1074,1246,1406,1426,'Zones on 2022 to 2024',['Reprojected after offset','No tree-to-tree matching','Undetected tree =','missing value'])
arr(675,1336,708,1336); arr(1040,1336,1074,1336)
arr(508,1426,508,1492); arr(1240,1426,1240,1492)
lab(1530,'Section 2.5.5',['Positional','accuracy'])
box(342,1492,1406,1618,'Positional accuracy assessment',['Surveyed trees matched one to one to mapped trees within 8 m','RMSE (Eq. 16); 95% CI from 2,000 bootstrap resamples'])
line([1406,1468,1468],[96,96,1555]); arr(1468,1555,1406,1555)
ax.text(1487,825,'RTK-GNSS tree positions',rotation=-90,fontsize=FS,style='italic',color=SUB,ha='center',va='center')
arr(874,1618,874,1678)
lab(1715,'Output',[])
ax.add_patch(FancyBboxPatch((342,1678),1064,74,boxstyle='round,pad=0,rounding_size=10',fc='#e8f3ea',ec='#2e7d3e',lw=1.8))
ax.text(874,1715,'To Stage 4: four seasonal registered mosaics, 1,376 tree zones (1,363 trees analysed)',ha='center',va='center',fontsize=FS+1.2,fontweight='bold',color=TXT)
lx=342
for fc,ec,t in [(INP,GREY,'Data input'),('#e6eef8','#2a6db5','Key methodological step'),('#e8f3ea','#2e7d3e','Output')]:
    ax.add_patch(FancyBboxPatch((lx,1785),36,22,boxstyle='round,pad=0,rounding_size=4',fc=fc,ec=ec,lw=1.4))
    ax.text(lx+48,1796,t,fontsize=FS+0.4,color=TXT,va='center'); lx+=48+len(t)*10.5+40
line([lx,lx+40],[1796,1796],ls=(0,(4,3))); ax.text(lx+52,1796,'Iterative correction loop',fontsize=FS+0.4,color=TXT,va='center')
fig.savefig(config.out_dir('figures')/'FigS2_stage3_workflow.png',dpi=600)
