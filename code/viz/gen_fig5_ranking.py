"""Figure 5 (journal): does the ranking find combinations already tested in trials?
All values are read from outs/comborank/fig5_data.json, produced by derive_fig5_data.py.
Usage: python gen_fig5_ranking.py [path/to/fig5_data.json] [output.png]
Writes fig5_ranking.png (600 dpi) and fig5_ranking.pdf (vector) by default."""
import json,sys,numpy as np,matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
# start from matplotlib defaults so a local matplotlibrc cannot change the output
mpl.rcdefaults()
FS=6.6
mpl.rcParams.update({"font.family":"Inter","figure.dpi":100,"text.hinting":"default","font.size":FS,"pdf.fonttype":42,
 "axes.spines.top":False,"axes.spines.right":False,"axes.linewidth":0.6,"xtick.major.width":0.6,"ytick.major.width":0.6,
 "xtick.minor.width":0.4,"ytick.minor.width":0.4,"xtick.major.size":2.5,"ytick.major.size":2.5,"xtick.minor.size":1.5,"ytick.minor.size":1.5,
 "xtick.labelsize":FS,"ytick.labelsize":FS,"axes.labelsize":FS,"axes.edgecolor":"#52514e","xtick.color":"#52514e","ytick.color":"#52514e"})
BLUE,ORANGE,GRAY,LGRAY,INK,MUTED="#2a78d6","#eb6834","#a9a8a2","#e4e3de","#0b0b0b","#52514e"
D=json.load(open(sys.argv[1] if len(sys.argv)>1 else "outs/comborank/fig5_data.json"))
OUT=sys.argv[2] if len(sys.argv)>2 else "fig5_ranking.png"
K=np.array(D["K"],float); T=D["n_precedent"]; N=D["n_pairs"]; chance=D["chance_precision"]
STY={"ComboRank":dict(color=BLUE,lw=1.6,zorder=4),"Dowdall":dict(color=ORANGE,lw=1.1,zorder=3),"Borda":dict(color=GRAY,lw=1.1,zorder=2)}
ORDER=["ComboRank","Dowdall","Borda"]
TESTS=[("without_TR","Without TR","PC, LC, RS, CC"),("PC_LC_only","PC and LC only","no trial-derived evidence")]
CUTS=[100,500,1000]
fig,axs=plt.subplots(2,3,figsize=(7.2,5.0),gridspec_kw=dict(width_ratios=[0.85,1,0.95]))
fig.subplots_adjust(left=0.085,right=0.985,top=0.86,bottom=0.17,hspace=0.72,wspace=0.42)
for r,(key,name,sub) in enumerate(TESTS):
    t=D["tests"][key]["methods"]; ap,ar,af=axs[r]
    # recall (% of the trial-precedent pairs found), read at 40 evenly spaced cutoffs on the log scale;
    # sampling at fixed cutoffs removes the step-by-step jitter without altering any value
    KS=np.unique([int(K[np.argmin(np.abs(np.log(K)-np.log(k)))]) for k in np.geomspace(10,N,40)])
    idx=[int(np.where(K==k)[0][0]) for k in KS]
    for m in ORDER[::-1]:
        y=100*np.array(t[m]["hits"])[idx]/T
        ar.plot(KS,y,**STY[m],label=m,solid_joinstyle="round")
        if m=="ComboRank": ar.fill_between(KS,y,100*KS*T/N/T,color=BLUE,alpha=0.07,lw=0,zorder=0)
    ar.plot(KS,100*KS/N,color=MUTED,lw=0.8,ls=(0,(3,2)),zorder=1,label="Chance")
    ar.set_xscale("log"); ar.set_xlim(10,N); ar.set_ylim(0,100); ar.set_yticks([0,25,50,75,100])
    ar.set_xticks([10,100,1000,10000],["10","100","1,000","10,000"]); ar.set_ylabel(f"Recall (% of {T} pairs)",color=MUTED)
    # precision at three cutoffs: a dot grid (rows = methods, columns = cutoffs); dot area follows the value
    P={m:[100*t[m]["hits_at"][str(k)]/k for k in CUTS] for m in ORDER}
    pmax=max(max(v) for v in P.values())  # dot area scaled within each row; values are printed
    for i,m in enumerate(ORDER):
        for j,v in enumerate(P[m]):
            ap.scatter(j,i,s=270*v/pmax+4,color=STY[m]["color"],alpha=0.9,edgecolor="white",linewidth=0.5,zorder=3)
            ap.text(j,i+0.40,f"{v:.1f}%",ha="center",va="top",fontsize=FS,color=INK)
    ap.set_xlim(-0.6,len(CUTS)-0.4); ap.set_ylim(len(ORDER)-0.25,-0.55)
    ap.set_xticks(range(len(CUTS)),[f"Top {k:,}" for k in CUTS]); ap.set_yticks(range(len(ORDER)),ORDER)
    ap.tick_params(length=0); [sp.set_visible(False) for sp in ap.spines.values()]
    ap.text(0.5,-0.2,f"chance: {100*chance:.2f}%",transform=ap.transAxes,ha="center",va="top",fontsize=FS,color=MUTED)
    # F1: best value per method, as bars, with the cutoff where it occurs
    for i,m in enumerate(ORDER):
        h=np.array(t[m]["hits"]); f1=2*h/(K+T); j=int(np.argmax(f1))
        af.barh(i,f1[j],color=STY[m]["color"],height=0.6)
        af.text(f1[j]+0.003,i,f"{f1[j]:.2f}  (top {int(K[j]):,})",va="center",fontsize=FS,color=INK)
    af.set_yticks(range(len(ORDER)),ORDER); af.invert_yaxis(); af.tick_params(axis="y",length=0)
    af.set_xlim(0,0.2); af.set_xticks([0,0.05,0.10,0.15,0.20],["0","0.05","0.10","0.15","0.20"])
    af.spines["left"].set_visible(False)
    ar.grid(True,axis="y",color="#ecebe6",lw=0.5); ar.set_axisbelow(True)
    af.grid(True,axis="x",color="#ecebe6",lw=0.5); af.set_axisbelow(True)
    if r==1:
        ar.set_xlabel("Top-ranked pairs examined",color=MUTED); af.set_xlabel("Best F1 (cutoff where reached)",color=MUTED)
h,l=axs[0,1].get_legend_handles_labels()
o=[l.index(x) for x in ORDER+["Chance"]]; h=[h[i] for i in o]; l=[l[i] for i in o]
fig.legend(h,l,loc="lower center",ncol=4,frameon=False,bbox_to_anchor=(0.5,0.0),handlelength=1.8)
fig.canvas.draw(); _r=fig.canvas.get_renderer(); _inv=fig.transFigure.inverted()
for r,(key,name,sub) in enumerate(TESTS):
    y=axs[r,0].get_position().y1+0.045
    tx=fig.text(0.012,y,f"{name}",fontweight="bold",fontsize=7.5,color=INK,va="bottom")
    x1=_inv.transform(tx.get_window_extent(_r))[1][0]
    fig.text(x1+0.006,y,f"({sub})",fontsize=7,color=MUTED,va="bottom")
    for c,(L,title) in enumerate(zip("abc" if r==0 else "def",["Precision","Recall","Best F1"])):
        a=axs[r,c]; bb=_inv.transform(a.get_tightbbox(_r)); x0=max(bb[0][0],0.022)+0.006
        fig.text(x0-0.004,a.get_position().y1+0.012,L,fontweight="bold",fontsize=9,ha="right",va="bottom")
        fig.text(x0,a.get_position().y1+0.012,title,fontsize=7,color=INK,va="bottom")
fig.savefig(OUT,dpi=600); fig.savefig(OUT.rsplit(".",1)[0]+".pdf")
