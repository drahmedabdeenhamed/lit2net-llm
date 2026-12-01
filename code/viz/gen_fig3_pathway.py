"""Figure 3 (journal version): estrogen signaling pathway overlay.
Values from outs/er_branches/er_pathway_summary.json (arm counts, Table 4),
outs/overlay/overlay_summary.json (35 genes hit) and outs/overlay/overlay_drug_coverage.csv
(genes per drug; top drugs by branches). Writes fig3_pathway.pdf / .png."""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
plt.rcParams.update({"font.family":"Inter","font.size":7,"axes.linewidth":0.6,"xtick.major.width":0.6,"ytick.major.width":0.6,
  "xtick.major.size":2.5,"ytick.major.size":0,"axes.edgecolor":"#52514e","xtick.color":"#52514e","ytick.color":"#0b0b0b","pdf.fonttype":42})
BLUE,ORANGE,GRAY,LGRAY,INK,MUTED="#2a78d6","#eb6834","#a9a8a2","#e4e3de","#0b0b0b","#52514e"
def letter(ax,l,title):
    ax.text(-0.02,1.10,l,transform=ax.transAxes,fontsize=9,fontweight="bold",va="bottom",ha="right")
    ax.text(0.0,1.10,title,transform=ax.transAxes,fontsize=7.5,fontweight="bold",va="bottom",color=INK)
fig=plt.figure(figsize=(7.2,5.0))
gs=fig.add_gridspec(2,2,left=0.14,right=0.96,top=0.90,bottom=0.09,hspace=0.62,wspace=0.42,width_ratios=[1,1.1])

# a: branches per arm
ax=fig.add_subplot(gs[0,0])
for s in ["top","right","left"]: ax.spines[s].set_visible(False)
ax.xaxis.grid(True,color="#ecebe6",lw=0.5); ax.set_axisbelow(True)
arms=["Genomic/Nuclear","EGFR/MAPK","PKA/cAMP","PI3K/AKT","PLCβ/PKC","Other"]; n=[324,33,16,4,3,3]
y=list(range(len(arms)))[::-1]
ax.barh(y,n,color=BLUE,height=0.62)
for yi,v in zip(y,n): ax.text(v+5,yi,f"{v}",va="center",fontsize=6.5,color=INK)
ax.set_yticks(y); ax.set_yticklabels(arms); ax.set_xlim(0,370); ax.set_xlabel("Signaling branches (total 383)",color=MUTED)
letter(ax,"a","Branches per signaling arm (KEGG hsa04915)")

# b: gene tiles
ax=fig.add_subplot(gs[0,1]); ax.axis("off")
hit=['ADCY1','AKT3','BCL2','CREB3','CTSD','EBAG9','EGFR','ESR1','FOS','GABBR1','GNAI1','GNAQ','GNAS','GPER1','GRB2','GRM1','HBEGF','HRAS','ITPR1','MAP2K1','MAPK1','MMP2','NCOA2','NOS3','OPRM1','PGR','POMC','PRKACA','PRKCD','RAF1','RARA','SOS1','SRC','TFF1','TGFA']
cols=9; rows=7; W=1.0; H=0.62
for i in range(63):
    r,c=divmod(i,cols); x=c*W; yv=-(r*0.8)
    isHit=i<len(hit)
    ax.add_patch(FancyBboxPatch((x+0.025,yv),W-0.05,H,boxstyle="round,pad=0,rounding_size=0.08",fc=BLUE if isHit else LGRAY,ec="none"))
    if isHit: ax.text(x+W/2,yv+H/2,hit[i],ha="center",va="center",fontsize=4.4,color="white",fontweight="bold")
ax.set_xlim(-0.1,cols*W+0.1); ax.set_ylim(-(rows-1)*0.8-0.9,H+0.15)
ax.add_patch(FancyBboxPatch((0.03,-(rows-1)*0.8-0.72),0.32,0.32,boxstyle="round,pad=0,rounding_size=0.05",fc=BLUE,ec="none")); ax.text(0.5,-(rows-1)*0.8-0.55,"gene with ≥1 drug (35)",fontsize=6.3,va="center",color=INK)
ax.add_patch(FancyBboxPatch((4.4,-(rows-1)*0.8-0.72),0.32,0.32,boxstyle="round,pad=0,rounding_size=0.05",fc=LGRAY,ec="none")); ax.text(4.87,-(rows-1)*0.8-0.55,"no drug (28)",fontsize=6.3,va="center",color=INK)
letter(ax,"b","35 of 63 pathway genes reached by a drug")

# c: genes per drug (log scale)
ax=fig.add_subplot(gs[1,0])
for s in ["top","right"]: ax.spines[s].set_visible(False)
ax.yaxis.grid(True,color="#ecebe6",lw=0.5); ax.set_axisbelow(True); ax.tick_params(axis="y",length=2.5)
g=[1,2,3,4,5,6,7,8,9]; c=[7116,360,73,35,12,4,2,3,2]
ax.bar(g,c,color=BLUE,width=0.62); ax.set_yscale("log"); ax.set_ylim(1,20000)
for gi,ci in zip(g,c): ax.text(gi,ci*1.25,f"{ci:,}",ha="center",va="bottom",fontsize=6.0,color=INK)
ax.set_xticks(g); ax.set_xlabel("Pathway genes reached per drug",color=MUTED); ax.set_ylabel("Drugs (log scale)",color=MUTED)
ax.set_yticks([1,10,100,1000,10000]); ax.set_yticklabels(["1","10","100","1,000","10,000"])
letter(ax,"c","Most of the 7,607 drugs reach one gene")

# d: top drugs by branch coverage (bubble = genes)
ax=fig.add_subplot(gs[1,1])
for s in ["top","right","left"]: ax.spines[s].set_visible(False)
ax.xaxis.grid(True,color="#ecebe6",lw=0.5); ax.set_axisbelow(True)
D=[("Tamoxifen",359,8),("Resveratrol",352,9),("Erlotinib",349,9),("Genistein",348,5),("Regorafenib",348,6),("Daidzein",347,6),("Metformin",347,8),("Quercetin",347,8),("Matairesinol",347,4),("Gallocatechin",344,3)]
y=list(range(len(D)))[::-1]
for yi,(nm,b,gn) in zip(y,D):
    ax.plot([338,b],[yi,yi],color=LGRAY,lw=1.0,zorder=1)
    ax.scatter(b,yi,s=gn*14,color=BLUE,alpha=0.9,edgecolor="white",linewidth=0.8,zorder=3)
    ax.text(b+1.3,yi,f"{b}  ·  {gn} genes",va="center",fontsize=6.0,color=INK)
ax.set_yticks(y); ax.set_yticklabels([d[0] for d in D]); ax.get_yticklabels()[0].set_fontweight("bold")
ax.set_xlim(338,372); ax.set_xticks([340,350,360]); ax.set_xlabel("Branches reached (of 383); dot size = genes reached",color=MUTED)
letter(ax,"d","Drugs with the broadest branch coverage")
fig.savefig("fig3_pathway.pdf"); fig.savefig("fig3_pathway.png",dpi=220)
