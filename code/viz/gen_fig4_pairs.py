"""Figure 4 (journal): complementary drug pairs across the estrogen signaling pathway.
All values are read from outs/combinations/fig4v2_data.json, produced by derive_fig4_data.py.
Usage: python gen_fig4_pairs.py [path/to/fig4v2_data.json] [output.png]
Writes fig4_pairs.png (600 dpi) and fig4_pairs.pdf (vector) by default."""
import json,sys,numpy as np,matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu
FS=6.6
# start from matplotlib defaults so a local matplotlibrc cannot change the output
import matplotlib as _m; _m.rcdefaults()
mpl.rcParams.update({"font.family":"Inter","figure.dpi":100,"text.hinting":"default","font.size":FS,"pdf.fonttype":42,"axes.spines.top":False,"axes.spines.right":False,
 "axes.linewidth":0.6,"xtick.major.width":0.6,"ytick.major.width":0.6,"xtick.major.size":2.5,"ytick.major.size":2.5,
 "xtick.labelsize":FS,"ytick.labelsize":FS,"axes.labelsize":FS,"axes.edgecolor":"#52514e","xtick.color":"#52514e","ytick.color":"#0b0b0b"})
BLUE,ORANGE,GRAY,LGRAY,INK,MUTED="#2a78d6","#eb6834","#a9a8a2","#e4e3de","#0b0b0b","#52514e"
D=json.load(open(sys.argv[1] if len(sys.argv)>1 else "outs/combinations/fig4v2_data.json")); N=D["n_pairs"]
OUT=sys.argv[2] if len(sys.argv)>2 else "fig4_pairs.png"
ARMS=["Genomic/Nuclear","EGFR/MAPK","PKA/cAMP","PI3K/AKT","PLCβ/PKC","Other"]
LAB=["Genomic","EGFR/MAPK","PKA/cAMP","PI3K/AKT","PLCβ/PKC","Other"]
M=np.zeros((6,6))
for k,v in D["arm_matrix"].items():
    a,b=k.split("||"); i,j=ARMS.index(a),ARMS.index(b); M[max(i,j),min(i,j)]=100*v/N
fig=plt.figure(figsize=(7.2,2.9))
gs=fig.add_gridspec(1,4,width_ratios=[1.1,0.62,0.62,0.95],wspace=0.62,left=0.095,right=0.985,bottom=0.19,top=0.84)

# a: arm x arm heatmap, drawn as vector cells (lower triangle only)
ax=axa=fig.add_subplot(gs[0])
cm=mpl.colors.LinearSegmentedColormap.from_list("b",["#eef3fb",BLUE,"#123a6b"])
norm=mpl.colors.Normalize(-2,2)
for i in range(6):
    for j in range(i+1):
        v=M[i,j]
        ax.add_patch(mpl.patches.Rectangle((j-.5,i-.5),1,1,facecolor=cm(norm(np.log10(v+0.01))),edgecolor="white",lw=1.2))
        t="<0.1" if 0<v<0.1 else ("0" if v==0 else f"{v:.0f}" if v>=10 else f"{v:.1f}")
        ax.text(j,i,t,ha="center",va="center",fontsize=FS,color="white" if v>8 else INK)
ax.set_xlim(-.5,5.5); ax.set_ylim(5.5,-.5); ax.set_aspect("equal")
ax.set_xticks(range(6),LAB,rotation=45,ha="right",rotation_mode="anchor"); ax.set_yticks(range(6),LAB)
for s in ax.spines.values(): s.set_visible(False)
ax.tick_params(length=0); ax.tick_params(axis="x",colors=INK)

# b: trial-precedent pairs vs all other pairs
S=D["stats"]; axb=[]
for k,(key,lab) in enumerate([("frac","Shared-branch fraction"),("tu","Targets per pair")]):
    a=fig.add_subplot(gs[1+k]); axb.append(a); r=np.array(S["rest"][key]); v=np.array(S["ver"][key])
    vp=a.violinplot([r],positions=[0],widths=0.8,showextrema=False)
    for b in vp["bodies"]: b.set_alpha(1); b.set_facecolor("#bcd4f4"); b.set_edgecolor("#7aa6e2"); b.set_linewidth(0.5)  # light blue: other pairs
    a.plot([-.17,.17],[np.median(r)]*2,color=INK,lw=1.4,solid_capstyle="butt")
    rng=np.random.default_rng(1); a.scatter(1+rng.uniform(-.15,.15,len(v)),v,s=10,color=ORANGE,edgecolor="white",linewidth=0.3,zorder=3)
    a.plot([.83,1.17],[np.median(v)]*2,color=INK,lw=1.4,solid_capstyle="butt",zorder=4)
    p=mannwhitneyu(v,r).pvalue
    ptxt=f"p = {p:.2f}" if p>=0.01 else "p = {:.0f}×10$^{{{}}}$".format(*(lambda e:(p/10**e,e))(int(np.floor(np.log10(p)))))
    a.set_xticks([0,1],["Other","Trial\nprecedent"]); a.set_xlim(-.6,1.5); a.tick_params(axis="x",length=0,colors=INK)
    a.set_title(lab,fontsize=7,loc="left",color=INK,pad=10)
    a.text(0.5,1.0,ptxt,transform=a.transAxes,ha="center",va="top",fontsize=FS,color=MUTED)
    if key=="tu":
        a.set_yscale("log"); a.set_yticks([2,3,5,10],["2","3","5","10"]); a.minorticks_off()
    lo,hi=a.get_ylim(); a.set_ylim(lo,hi*1.3 if key=="tu" else hi+0.07)  # headroom so the p value clears the data
    print(key,np.median(v),np.median(r),p)

# c: most frequent target combinations
a=axc=fig.add_subplot(gs[3]); tp=D["target_pairs"][:10][::-1]
y=np.arange(len(tp)); x=[100*c/N for _,c in tp]
a.hlines(y,0,x,color=LGRAY,lw=1.2)
a.scatter(x,y,s=20,color=[BLUE if "EGFR" in t else GRAY for t,_ in tp],edgecolor="white",linewidth=0.4,zorder=3)
a.set_yticks(y,[f"{t[0]} + {t[1]}" for t,_ in tp]); a.set_xlabel("% of complementary pairs",color=MUTED)
a.tick_params(axis="y",length=0); a.set_xlim(0,None)
a.set_title(f"EGFR in {100*D['egfr_pairs']/N:.0f}% of pairs",fontsize=7,loc="left",color=BLUE,pad=10)

# panel letters and bold titles on one level, left-aligned to each panel including tick labels
fig.canvas.draw(); _r=fig.canvas.get_renderer(); _inv=fig.transFigure.inverted()
for L,axx,title in [("a",axa,"Signaling arms joined (% of pairs)"),("b",axb[0],"Trial precedent vs other pairs"),("c",axc,"Top target combinations")]:
    x0=max(_inv.transform(axx.get_tightbbox(_r))[0][0],0.022)+0.006
    fig.text(x0-0.004,0.935,L,fontweight="bold",fontsize=9,ha="right",va="bottom")
    fig.text(x0,0.935,title,fontweight="bold",fontsize=7.5,color=INK,va="bottom")
fig.savefig(OUT,dpi=600); fig.savefig(OUT.rsplit(".",1)[0]+".pdf")
