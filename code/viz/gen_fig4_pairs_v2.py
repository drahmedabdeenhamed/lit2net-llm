#!/usr/bin/env python3
"""Figure 4 (a heatmap, b ranked list, c network) (journal, Dec 10, 2026): complementary drug pairs over ALL drugs (no top-500 cutoff). Panels a and c of the
earlier version (gen_fig4_pairs.py); the trial-precedent panel is removed. Reads
outs_v2/combinations_all/stats.json (code/checks/complementary_all_stats.py). Counts only, no pair names.
Run from hamed-litmine/:  python3 code/viz/gen_fig4_pairs_v2.py   (writes manuscript/figures/fig4_pairs_v2.png/.pdf)"""
import os as _os, sys as _sys
if _os.environ.get("PYTHONHASHSEED") != "0":   # set order can move plot elements; fix it so every run draws the same figure
    _os.execve(_sys.executable, [_sys.executable] + _sys.argv, dict(_os.environ, PYTHONHASHSEED="0"))
import json,sys,numpy as np,matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
FS=6.6
# start from matplotlib defaults so a local matplotlibrc cannot change the output
import matplotlib as _m; _m.rcdefaults()
mpl.rcParams.update({"font.family":"Inter","figure.dpi":100,"text.hinting":"default","font.size":FS,"pdf.fonttype":42,"axes.spines.top":False,"axes.spines.right":False,
 "axes.linewidth":0.6,"xtick.major.width":0.6,"ytick.major.width":0.6,"xtick.major.size":2.5,"ytick.major.size":2.5,
 "xtick.labelsize":FS,"ytick.labelsize":FS,"axes.labelsize":FS,"axes.edgecolor":"#52514e","xtick.color":"#52514e","ytick.color":"#0b0b0b"})
BCLC="#E07B39"
BLUE,ORANGE,GRAY,LGRAY,INK,MUTED="#2a78d6","#eb6834","#a9a8a2","#e4e3de","#0b0b0b","#52514e"
import os
from matplotlib import font_manager as _fm
for _f in _fm.findSystemFonts():
    if "Inter" in os.path.basename(_f): _fm.fontManager.addfont(_f)
D=json.load(open("outs_v2/combinations_all/stats.json")); N=D["n_pairs"]
OUT="manuscript/figures/fig4_pairs_v2.png"
ARMS=["Genomic/Nuclear","EGFR/MAPK","PKA/cAMP","PI3K/AKT","PLCβ/PKC","Other"]
LAB=["Genomic","EGFR/MAPK","PKA/cAMP","PI3K/AKT","PLCβ/PKC","Other"]
M=np.zeros((6,6))
for k,v in D["arm_matrix"].items():
    a,b=k.split("||"); i,j=ARMS.index(a),ARMS.index(b); M[max(i,j),min(i,j)]=100*v/N
fig=plt.figure(figsize=(7.2,3.0))
gs=fig.add_gridspec(1,3,width_ratios=[0.9,1.05,1.5],wspace=0.22,left=0.085,right=0.985,bottom=0.17,top=0.84)

# a: arm x arm heatmap, drawn as vector cells (lower triangle only)
ax=axa=fig.add_subplot(gs[0])
cm=mpl.colors.LinearSegmentedColormap.from_list("p",["#f4f0fe","#8B5CF6","#3B1A7A"])
norm=mpl.colors.Normalize(-2,2)
for i in range(6):
    for j in range(i+1):
        v=M[i,j]
        ax.add_patch(mpl.patches.Rectangle((j-.5,i-.5),1,1,facecolor=cm(norm(np.log10(v+0.01))),edgecolor="white",lw=1.2))
        t="<0.1" if 0<v<0.1 else ("0" if v==0 else f"{v:.0f}" if v>=10 else f"{v:.1f}")
        ax.text(j,i,t,ha="center",va="center",fontsize=FS,color="white" if v>1.5 else INK)
ax.set_xlim(-.5,5.5); ax.set_ylim(5.5,-.5); ax.set_aspect("auto")
ax.set_xticks(range(6),LAB,rotation=45,ha="right",rotation_mode="anchor"); ax.set_yticks(range(6),LAB)
for s in ax.spines.values(): s.set_visible(False)
ax.tick_params(length=0); ax.tick_params(axis="x",colors=INK)

# b: ranked list of the ten most frequent target combinations (rank, pair, %, inline bar)
a=axc=fig.add_subplot(gs[1]); tp=D["target_pairs"][:10]; a.axis("off")
a.set_xlim(0,1); a.set_ylim(len(tp)+1.3,-1.0)
mx=max(100*c/N for _,c in tp)
a.text(0.02,-0.55,"#",fontsize=FS,color=MUTED,fontweight="bold",va="center")
a.text(0.10,-0.55,"Target pair",fontsize=FS,color=MUTED,fontweight="bold",va="center")
a.text(0.68,-0.55,"%",fontsize=FS,color=MUTED,fontweight="bold",va="center",ha="right")
for i,((u,v),c) in enumerate(tp):
    yy=i+0.25; p=100*c/N; eg="EGFR" in (u,v)
    if i%2==0: a.add_patch(mpl.patches.Rectangle((0,yy-0.5),1,1,facecolor="#F6F6F3",edgecolor="none",zorder=0))
    a.text(0.02,yy,f"{i+1}",fontsize=FS,color=INK,fontweight="bold",va="center")
    a.text(0.10,yy,f"{u} + {v}",fontsize=FS,color=INK,va="center",fontweight="bold" if i==0 else "normal")
    a.text(0.68,yy,f"{p:.1f}",fontsize=FS,color=INK,va="center",ha="right")
    a.add_patch(mpl.patches.Rectangle((0.71,yy-0.22),0.28*p/mx,0.44,facecolor=BLUE if eg else BCLC,edgecolor="none",zorder=2))
a.text(0.02,len(tp)+0.15,f"blue: includes EGFR (a target in {100*D['egfr_pairs']/N:.0f}% of all pairs)\norange: includes BCL2, not EGFR",fontsize=FS-0.5,color=MUTED,va="top",linespacing=1.4)
# c: the same ten combinations as a two-hub network (EGFR left, BCL2 right, partner targets between)
a=axn=fig.add_subplot(gs[2]); hubs={"EGFR":(-1.0,0.0),"BCL2":(1.0,0.0)}
partners=[]; [partners.append(g) for t,_ in tp for g in t if g not in hubs and g not in partners]
order=sorted(partners,key=lambda g:-sum(c for t,c in tp if g in t))
slots=sorted([1.0,-1.0,2.0,-2.0,3.0,-3.0,4.0,-4.0][:len(order)],key=lambda v:(abs(v),-v))
pos=dict(hubs); pos.update({g:(0.0,y*0.8) for g,y in zip(order,slots)})
mxc=max(c for _,c in tp)
for (u,v),c in tp:
    p=100*c/N; (x1,y1),(x2,y2)=pos[u],pos[v]; w=0.8+4.5*c/mxc
    if {u,v}=={"EGFR","BCL2"}:
        a.plot([pos["EGFR"][0],0],[0,0],color=BLUE,lw=w,solid_capstyle="butt",zorder=1); a.plot([0,pos["BCL2"][0]],[0,0],color=BCLC,lw=w,solid_capstyle="butt",zorder=1)
        a.text(0,0.17,f"{p:.1f}%",ha="center",va="bottom",fontsize=FS-0.2,color=INK,fontweight="bold",zorder=4)
        continue
    h=u if u in hubs else v; o=v if h==u else u; (hx,hy),(ox,oy)=pos[h],pos[o]
    a.plot([hx,ox],[hy,oy],color=BLUE if h=="EGFR" else BCLC,lw=w,alpha=0.85,solid_capstyle="round",zorder=1)
    lx,ly=hx+(ox-hx)*0.6,hy+(oy-hy)*0.6
    a.text(lx,ly,f"{p:.1f}",ha="center",va="center",fontsize=FS-0.3,color=INK,zorder=4,bbox=dict(boxstyle="round,pad=0.12",fc="white",ec="none",alpha=0.95))
for g,(x,y) in pos.items():
    if g in hubs:
        a.text(x,y,g,ha="center",va="center",fontsize=FS+1.6,fontweight="bold",color="white",zorder=5,
               bbox=dict(boxstyle="round,pad=0.45,rounding_size=0.8",fc=BLUE if g=="EGFR" else BCLC,ec="white",lw=1.2))
    else:
        a.text(x,y,g,ha="center",va="center",fontsize=FS+0.4,color=INK,zorder=5,
               bbox=dict(boxstyle="round,pad=0.35,rounding_size=0.6",fc="#EFEAFD",ec="#9B7CF0",lw=0.8))
ys=[y for _,(x,y) in pos.items()]
a.set_xlim(-1.12,1.12); a.set_ylim(min(ys)-0.75,max(ys)+0.3); a.axis("off")
a.text(0,min(ys)-0.5,"line width and numbers: % of complementary pairs",ha="center",va="top",fontsize=FS-0.5,color=MUTED,linespacing=1.4)
# make heatmap a as tall as the ranked list in b: top of row 1 to bottom of row 10
_tf=lambda yy:fig.transFigure.inverted().transform(axc.transData.transform((0,yy)))[1]
_top,_bot=_tf(tp and 0.25-0.5),_tf(len(tp)-1+0.25+0.5); _pa=axa.get_position()
axa.set_position([_pa.x0,_bot,_pa.width,_top-_bot])
fig.canvas.draw(); _r=fig.canvas.get_renderer(); _inv=fig.transFigure.inverted()
for L,axx,title in [("a",axa,"Signaling arms joined (% of pairs)"),("b",axc,"Top target combinations"),("c",axn,"Same ten, as a network")]:
    x0=max(_inv.transform(axx.get_tightbbox(_r))[0][0],0.022)+0.006
    fig.text(x0-0.004,0.935,L,fontweight="bold",fontsize=9,ha="right",va="bottom")
    fig.text(x0,0.935,title,fontweight="bold",fontsize=7.5,color=INK,va="bottom")
fig.savefig(OUT,dpi=400); fig.savefig(OUT.rsplit(".",1)[0]+".pdf"); print("ok",N,D["egfr_pairs"])
