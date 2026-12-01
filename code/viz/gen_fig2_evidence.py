"""Figure 2 (journal version): LLM-driven evidence extraction.
All values are read from outs/networks/fig2_data.json, produced by derive_fig2_data.py.
Usage: python gen_fig2_evidence.py [path/to/fig2_data.json]
Writes fig2_evidence.pdf / .png in the current directory."""
import json,sys
D=json.load(open(sys.argv[1] if len(sys.argv)>1 else "outs/networks/fig2_data.json"))
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
# start from matplotlib defaults so a local matplotlibrc cannot change the output
import matplotlib as _m; _m.rcdefaults()
plt.rcParams.update({"font.family":"Inter","figure.dpi":100,"text.hinting":"default","font.size":7,"axes.linewidth":0.6,"xtick.major.width":0.6,"ytick.major.width":0.6,
  "xtick.major.size":2.5,"ytick.major.size":0,"axes.edgecolor":"#52514e","xtick.color":"#52514e","ytick.color":"#0b0b0b","pdf.fonttype":42})
BLUE,ORANGE,GRAY,LGRAY,INK,MUTED="#2a78d6","#eb6834","#a9a8a2","#dcdbd5","#0b0b0b","#52514e"
def style(ax):
    for s in ["top","right","left"]: ax.spines[s].set_visible(False)
    ax.xaxis.grid(True,color="#ecebe6",lw=0.5); ax.set_axisbelow(True)
def letter(ax,l,title):
    ax.text(-0.02,1.10,l,transform=ax.transAxes,fontsize=9,fontweight="bold",va="bottom",ha="right")
    ax.text(0.0,1.10,title,transform=ax.transAxes,fontsize=7.5,fontweight="bold",va="bottom",color=INK)
fig=plt.figure(figsize=(7.2,4.9))
gs=fig.add_gridspec(2,2,left=0.13,right=0.935,top=0.91,bottom=0.09,hspace=0.62,wspace=0.50,width_ratios=[1,1.05])
# a: trial funnel
ax=fig.add_subplot(gs[0,0])
for sp in ax.spines.values(): sp.set_visible(False)
ax.set_xticks([]); ax.set_yticks([])
lab=["Retrieved","Processed","Structured","≥1 drug","≥1 combination"]; t=D["trials"]; val=[t["descriptions"],t["processed"],t["structured"],t["with_drug"],t["with_combination"]]
mx=max(val); h=0.74; n=len(val)
from matplotlib.patches import Polygon
for i,v in enumerate(val):
    y0=n-1-i; w=v/mx
    nxt=val[i+1]/mx if i+1<n else w
    poly=Polygon([(-w/2,y0+h/2),(w/2,y0+h/2),(nxt/2,y0-h/2),(-nxt/2,y0-h/2)],closed=True,color=BLUE,alpha=1-0.13*i,lw=0)
    ax.add_patch(poly)
    ax.text(0,y0,f"{v:,}",ha="center",va="center",color="white",fontsize=7,fontweight="bold")
    ax.text(-0.62,y0,lab[i],ha="right",va="center",fontsize=7,color=INK)
    if i>0: ax.text(0.62,y0,f"{v/val[0]*100:.0f}%",ha="left",va="center",fontsize=6.6,color=MUTED)
ax.text(0.62,n-1,"of retrieved",ha="left",va="center",fontsize=6.6,color=MUTED)
ax.set_xlim(-1.25,1.0); ax.set_ylim(-0.5,n-0.45)
letter(ax,"a","Clinical trial extraction (Phi-3.5-mini, majority of 3 prompts)")
# b: per-model processing
ax=fig.add_subplot(gs[0,1]); style(ax)
MD=D["models"]; M=[m["label"] for m in MD]
U=[m["usable"] for m in MD]; E=[m["empty"] for m in MD]; N=[m["noisy"] for m in MD]
T=D["abstracts"]; y=list(range(len(M)))[::-1]
gap=0.004
for yi,u,e,n in zip(y,U,E,N):
    fu,fe,fn=u/T,e/T,n/T
    ax.barh(yi,fu-gap,left=0,color=BLUE,height=0.62)
    ax.barh(yi,fe-gap,left=fu,color=LGRAY,height=0.62)
    ax.barh(yi,fn,left=fu+fe,color=ORANGE,height=0.62)
    ax.text(1.02,yi,f"{fu*100:.0f}%",va="center",fontsize=6.6,color=INK)
ax.set_yticks(y); ax.set_yticklabels(M); ax.set_xlim(0,1); ax.set_xticks([0,0.25,0.5,0.75,1]); ax.set_xticklabels(["0","25","50","75","100"])
ax.set_xlabel(f"Share of {T:,} abstracts (%)",color=MUTED)
ax.text(1.02,len(M)-0.45,"usable",fontsize=6.6,color=MUTED)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=BLUE,label="Usable"),Patch(color=LGRAY,label="Empty"),Patch(color=ORANGE,label="Noisy")],
          ncol=3,frameon=False,fontsize=6.6,loc="lower left",bbox_to_anchor=(-0.02,-0.41),handlelength=1,handleheight=0.8,columnspacing=1)
letter(ax,"b","Literature extraction by model")
# c: per-model edges dot plot + consensus line
ax=fig.add_subplot(gs[1,0]); style(ax)
Ed=[m["edges"] for m in MD]; CE=D["consensus_edges"]/1e3; y=list(range(len(M)))[::-1]
for yi,v in zip(y,Ed):
    ax.plot([0,v/1e3],[yi,yi],color=LGRAY,lw=1.2,zorder=1)
    ax.scatter(v/1e3,yi,s=34,color=GRAY,edgecolor="white",linewidth=0.8,zorder=3)
    ax.text(v/1e3+28,yi,f"{v:,}",va="center",fontsize=6.6,color=INK,zorder=4,bbox=dict(boxstyle="square,pad=0.08",fc="white",ec="none"))
ax.axvline(CE,color=BLUE,lw=1.2,ls=(0,(3,2)),zorder=2)
ax.text(CE,len(M)-0.35,f"Consensus (≥{D['min_model_count']} models): {D['consensus_edges']:,}",color=INK,fontsize=6.6,ha="center",va="bottom",bbox=dict(boxstyle="square,pad=0.1",fc="white",ec="none"))
ax.set_yticks(y); ax.set_yticklabels(M); ax.set_ylim(-0.6,len(M)-0.1)
ax.set_xlim(0,1250); ax.set_xticks([0,250,500,750,1000]); ax.set_xticklabels(["0","250","500","750","1,000"]); ax.set_xlabel("Drug–target edges (thousands)",color=MUTED)
letter(ax,"c","Network size per model and consensus")
# d: edges agreed by at least k models
ax=fig.add_subplot(gs[1,1])
for sp in ["top","right"]: ax.spines[sp].set_visible(False)
ax.yaxis.grid(True,color="#ecebe6",lw=0.5); ax.set_axisbelow(True); ax.tick_params(axis="y",length=2.5)
k=[int(x) for x in D["model_count"]]; v=list(D["model_count"].values()); tot=sum(v)
cum=[sum(v[i:]) for i in range(len(v))]
ax.fill_between(k,[c/1e3 for c in cum],color=BLUE,alpha=0.10,lw=0)
ax.plot(k,[c/1e3 for c in cum],color=BLUE,lw=2,zorder=2)
ax.scatter(k,[c/1e3 for c in cum],s=40,color=BLUE,edgecolor="white",linewidth=1.5,zorder=3)
for ki,c in zip(k,cum): ax.text(ki+0.08,c/1e3+22,f"{c:,}\n({c/tot*100:.1f}%)",ha="left",va="bottom",fontsize=6.6,color=INK)
ax.set_xticks(k); ax.set_xticklabels([f"≥{x}" for x in k]); ax.set_xlim(1.7,6.9)
ax.set_xlabel("Models agreeing on an edge",color=MUTED); ax.set_ylabel("Consensus edges (thousands)",color=MUTED)
ax.set_ylim(0,900)
letter(ax,"d","Edges retained as agreement rises")
fig.savefig("fig2_evidence.pdf"); fig.savefig("fig2_evidence.png",dpi=220)
print("total",tot)
