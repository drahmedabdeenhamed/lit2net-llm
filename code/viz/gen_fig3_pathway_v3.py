"""Figure 3 (journal): estrogen signaling pathway overlay.
All values, and the network layout, are read from outs/overlay/fig3_data.json,
produced by derive_fig3_data.py. Usage: python gen_fig3_pathway_v3.py [path/to/fig3_data.json]
Writes fig3_pathway_v3.pdf / .png."""
import json, math
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, networkx as nx, numpy as np
from matplotlib.colors import LinearSegmentedColormap
import os, sys
if os.environ.get("PYTHONHASHSEED") != "0":   # set order decides label placement; fix it so every run draws the same figure
    os.execve(sys.executable, [sys.executable] + sys.argv, dict(os.environ, PYTHONHASHSEED="0"))
from matplotlib import font_manager as _fm
for _f in _fm.findSystemFonts():
    if 'Inter' in os.path.basename(_f): _fm.fontManager.addfont(_f)
# start from matplotlib defaults so a local matplotlibrc cannot change the output
import matplotlib as _m; _m.rcdefaults()
plt.rcParams.update({"font.family":"Inter","figure.dpi":100,"text.hinting":"default","font.size":7,"axes.linewidth":0.6,"xtick.major.width":0.6,
  "xtick.major.size":2.5,"ytick.major.size":0,"axes.edgecolor":"#52514e","xtick.color":"#52514e","ytick.color":"#0b0b0b","pdf.fonttype":42})
ORANGE="#eb6834"
BLUE,GRAY,LGRAY,INK,MUTED="#2a78d6","#a9a8a2","#e4e3de","#0b0b0b","#52514e"
def letter(ax,l,title,x=0.0,y=1.04):
    ax.text(x-0.02,y,l,transform=ax.transAxes,fontsize=9,fontweight="bold",va="bottom",ha="right")
    ax.text(x,y,title,transform=ax.transAxes,fontsize=7.5,fontweight="bold",va="bottom",color=INK)
import sys
d=json.load(open(sys.argv[1] if len(sys.argv)>1 else "outs/overlay/fig3_data.json"))
fig=plt.figure(figsize=(7.2,5.3))
gs=fig.add_gridspec(2,2,left=0.02,right=0.975,top=0.835,bottom=0.10,hspace=0.44,wspace=0.30,width_ratios=[1.25,1])

# a: pathway network
sub=fig.add_gridspec(2,1,left=0.01,right=0.465,top=0.925,bottom=0.10,height_ratios=[1,0.07],hspace=0.06)  # left column runs higher than b/c
ax=fig.add_subplot(sub[0]); ax.axis("off")
G=nx.DiGraph(); G.add_nodes_from(n["id"] for n in d["nodes"]); G.add_edges_from(tuple(e) for e in d["edges"])
pos={k:tuple(v) for k,v in d["layout"].items()}  # Graphviz neato coordinates stored by derive_fig3_data.py
xs=[v[0] for v in pos.values()]; ys=[v[1] for v in pos.values()]
pos={k:((x-min(xs))/(max(xs)-min(xs)),(y-min(ys))/(max(ys)-min(ys))) for k,(x,y) in pos.items()}
pos={k:(1-y,x) for k,(x,y) in pos.items()}  # rotate 90 degrees counterclockwise
_c=math.cos(math.radians(45)); _s=math.sin(math.radians(45))
pos={k:(0.5+(x-0.5)*_c+(y-0.5)*_s, 0.5-(x-0.5)*_s+(y-0.5)*_c) for k,(x,y) in pos.items()}  # then 45 degrees clockwise
_xs=[v[0] for v in pos.values()]; _ys=[v[1] for v in pos.values()]
pos={k:((x-min(_xs))/(max(_xs)-min(_xs)),(y-min(_ys))/(max(_ys)-min(_ys))) for k,(x,y) in pos.items()}
nd={n["id"]:n for n in d["nodes"]}
isgene=lambda n: not n.startswith("C0")  # KEGG compounds have C-numbers; everything else is a gene node
nx.draw_networkx_edges(G,pos,ax=ax,edge_color="#cfcec8",width=0.6,arrows=True,arrowstyle="-|>",arrowsize=4,node_size=40)
texts=[]; pts_x=[]; pts_y=[]
for n,(x,y) in pos.items():
    k=nd[n]["n_drugs"]; pts_x.append(x); pts_y.append(y)
    if not isgene(n):
        ax.scatter(x,y,s=9,marker="D",color=LGRAY,edgecolor=GRAY,linewidth=0.4,zorder=3); continue
    s=20+45*math.log10(k+1) if k>0 else 18
    ax.scatter(x,y,s=s,color=ORANGE if k>0 else "white",edgecolor=ORANGE if k>0 else GRAY,linewidth=0.8,zorder=4)
    # display names for two KEGG entries whose parsed id is not a gene symbol:
    # P3R3URF-PIK3R3 -> PIK3R3; 100653049 is the first id of KEGG's keratin group node (KRT9, KRT10, ...)
    label={"P3R3URF-PIK3R3":"PIK3R3","100653049":"KRT"}.get(n,n)
    texts.append(ax.text(x,y,label,fontsize=6.0,color=INK if k>0 else MUTED,zorder=6,
            fontweight="bold" if k>=100 else "normal",ha="center",va="center"))
ax.set_xlim(-0.04,1.04); ax.set_ylim(-0.04,1.04)
from adjustText import adjust_text
import random; random.seed(20261210); np.random.seed(20261210)   # adjustText nudges labels at random; a fixed seed makes the figure reproducible
adjust_text(texts,x=pts_x,y=pts_y,ax=ax,expand=(1.25,1.5),force_text=(0.4,0.6),force_static=(0.3,0.5),
            arrowprops=dict(arrowstyle="-",color="#9a9993",lw=0.4),
            iter_lim=1000)  # fixed iteration count; adjustText's default 1-second time limit makes results depend on CPU speed
fig.text(0.012,0.948,"a",fontsize=9,fontweight="bold",va="bottom"); fig.text(0.032,0.948,"Downstream estrogen signaling network (KEGG hsa04915)",fontsize=7.5,fontweight="bold",va="bottom",color=INK)
# legend strip
lg=fig.add_subplot(sub[1]); lg.axis("off"); lg.set_xlim(0,1); lg.set_ylim(0,1)
lg.text(0.02,0.88,"Drugs targeting the gene",fontsize=6.5,color=MUTED,va="center")
for i,k in enumerate([1,10,100,1000]):
    s=20+45*math.log10(k+1); lg.scatter(0.04+i*0.115,0.32,s=s,color=ORANGE)
    lg.text(0.04+i*0.115+0.02+0.00016*s,0.32,f"{k:,}",fontsize=6.5,color=MUTED,va="center")
lg.scatter(0.53,0.32,s=30,color="white",edgecolor=GRAY,linewidth=0.8); lg.text(0.55,0.32,"no drug",fontsize=6.5,color=MUTED,va="center")
lg.scatter(0.67,0.32,s=9,marker="D",color=LGRAY,edgecolor=GRAY,linewidth=0.4); lg.text(0.69,0.32,"compound",fontsize=6.5,color=MUTED,va="center")
lg.text(0.84,0.32,f"{len(d['nodes'])} nodes, {len(d['edges'])} links",fontsize=6.5,color=MUTED,va="center")

# b: drug x arm heatmap
ax=fig.add_subplot(gs[0,1])
arms=["Genomic/Nuclear","EGFR/MAPK","PKA/cAMP","PI3K/AKT","PLCβ/PKC","Other"]; tot=d["arm_totals"]
SHORT={"Phorbol 12-myristate 13-acetate":"PMA (phorbol ester)"}   # labels too long for panel b
order=[(k,SHORT.get(v,v)) for k,v in d["drug_labels"].items()]  # ten drugs reaching the most branches, ranked (ties alphabetical)
M=np.array([[d["drug_arm"][k].get(a,0)/tot[a] for a in arms] for k,_ in order])
V=[[d["drug_arm"][k].get(a,0) for a in arms] for k,_ in order]
cmap=LinearSegmentedColormap.from_list("b",["#f4f3ef","#cfe0f6","#86b2ea","#2a78d6","#164d91"])
ax.imshow(M,cmap=cmap,vmin=0,vmax=1,aspect="auto")
for i in range(len(order)):
    for j in range(len(arms)):
        v=V[i][j]
        ax.text(j,i,f"{v}" if v else "–",ha="center",va="center",fontsize=6.4,color="white" if M[i,j]>0.6 else (INK if v else GRAY))
ax.set_xticks(range(len(arms))); ax.set_xticklabels([a.replace('/','/\n')+f"\n(n={tot[a]})" for a in arms],fontsize=6.0,rotation=0)
ax.set_yticks(range(len(order))); ax.set_yticklabels([o[1] for o in order],fontsize=7)
ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]
ax.xaxis.tick_top()
ax.set_xticks(np.arange(-.5,len(arms),1),minor=True); ax.set_yticks(np.arange(-.5,len(order),1),minor=True)
ax.grid(which="minor",color="white",lw=1.2); ax.tick_params(which="minor",length=0)
cax=ax.inset_axes([0.0,-0.13,0.45,0.035])
import matplotlib as _mpl
cb=fig.colorbar(_mpl.cm.ScalarMappable(norm=_mpl.colors.Normalize(0,1),cmap=cmap),cax=cax,orientation="horizontal")
cb.set_ticks([0,0.5,1]); cb.set_ticklabels(["0%","50%","100%"]); cb.ax.tick_params(labelsize=6.3,length=2,colors=MUTED); cb.outline.set_visible(False)
ax.text(0.48,-0.115,"Share of arm's branches reached\n(numbers: branch counts)",transform=ax.transAxes,fontsize=6.3,color=MUTED,va="center")
axb=ax  # panel b title is placed level with panel a's title after layout (below)

# c: drugs per gene
ax=axc=fig.add_subplot(gs[1,1])
for s in ["top","right","left"]: ax.spines[s].set_visible(False)
ax.xaxis.grid(True,color="#ecebe6",lw=0.5); ax.set_axisbelow(True)
genes=sorted([(n["n_drugs"],n["id"]) for n in d["nodes"] if n["n_drugs"]>0],reverse=True)[:12]
y=list(range(len(genes)))[::-1]
for yi,(k,g) in zip(y,genes):
    ax.plot([1,k],[yi,yi],color=LGRAY,lw=1.0); ax.scatter(k,yi,s=22,color=ORANGE,edgecolor="white",linewidth=0.6,zorder=3)
    ax.text(k*1.25,yi,f"{k:,}",va="center",fontsize=6.5,color=INK)
ax.set_xscale("log"); ax.set_xlim(1,30000); ax.set_xticks([1,10,100,1000,10000]); ax.set_xticklabels(["1","10","100","1,000","10,000"])
ax.set_yticks(y); ax.set_yticklabels([g for _,g in genes],fontsize=7); ax.set_xlabel("Drugs targeting the gene (log scale)",color=MUTED)
letter(ax,"c","Most-targeted pathway genes",y=1.04)
# align the legend's symbol row (y=0.32 in its axes) with panel c's x-axis label
fig.canvas.draw()
inv=fig.transFigure.inverted()
bb=axc.xaxis.label.get_window_extent(fig.canvas.get_renderer()).transformed(inv)
yc=(bb.y0+bb.y1)/2; p=lg.get_position()
lg.set_position([p.x0,yc-0.32*p.height,p.width,p.height])
# panel b title level with panel a's title
bx=axb.get_position().x0
fig.text(bx-0.035,0.948,"b",fontsize=9,fontweight="bold",va="bottom"); fig.text(bx-0.015,0.948,("Branches reached per arm, top ten drugs" if len(d["drug_labels"])==10 else "Branches reached per arm, broadest drugs (ties included)"),fontsize=7.5,fontweight="bold",va="bottom",color=INK)
_o=sys.argv[2] if len(sys.argv)>2 else "fig3_pathway_v3"   # python3 code/viz/gen_fig3_pathway_v3.py outs_v2/overlay/fig3_data.json manuscript/figures/fig3_pathway
fig.savefig(_o+".pdf"); fig.savefig(_o+".png",dpi=220)
