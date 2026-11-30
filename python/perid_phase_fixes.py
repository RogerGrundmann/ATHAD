#!/usr/bin/env python3
"""ATHAD_PERID's equatorial column at iteration 200 against the idealised guide, without (P0) and with (P2) ATM_PRECIP_DIMENSIONAL=1 and
ATM_MELT_LIMIT=1. Logs: ../../ATHAD_PERID/python/{subsat_2026-11-30/P0,dip_2026-11-30/P2}/run.log. Not a converged climate.

    python3 perid_phase_fixes.py [../doc/perid_phase_fixes.png]        (run in ATHAD/python)
"""
import sys
import family_phase_guide as g, numpy as np
plt=g.plt; out=sys.argv[1] if len(sys.argv)>1 else "../doc/perid_phase_fixes.png"
B='../../ATHAD_PERID/python/'
q=g.EP['ATHAD_PERID']; d=g.Dry(q['x']); INK,MUTED,GRID="#1f1f1f","#6b6b6b","#e6e6e6"
P0=g.read_column(B+'subsat_2026-11-30/P0/run.log',200); P2=g.read_column(B+'dip_2026-11-30/P2/run.log',200)
mo=g.moist(q['T'],q['p'],d,190.)
plt.rcParams.update({"font.size":9.5,"axes.edgecolor":MUTED,"xtick.color":MUTED,"ytick.color":MUTED,"text.color":INK,"axes.labelcolor":INK})
fig,axs=plt.subplots(1,2,figsize=(12,6),dpi=140)
Ts=np.linspace(170,400,600)
for ax,xl,yl,t in ((axs[0],(200,370),(1e-5,2),"Whole lower column"),(axs[1],(330,362),(0.04,0.8),"Zoom: the dip near the ground (above 330 K)")):
    ax.plot(Ts,[g.psat(x) for x in Ts],color=MUTED,lw=1.1,label="saturation curve")
    ax.fill_between(mo[:,0],.7*mo[:,2],mo[:,2],color=INK,alpha=.15,lw=0,label="guide, 70–100 % relative humidity")
    ax.plot(mo[:,0],mo[:,2],color=INK,lw=1.4,label="guide (saturated from the sea)")
    for c,col,mk,n in ((P0,"#eb6834","s","P0: both fixes off"),(P2,"#257de0","o","P2: both fixes on")):
        ax.plot(c[:,0],c[:,1],color=col,lw=2,marker=mk,ms=5.5,mec="white",mew=.8,label=n,zorder=5)
    ax.set_yscale("log"); ax.set_xlim(*xl); ax.set_ylim(*yl); ax.grid(True,color=GRID,lw=.6); ax.set_axisbelow(True)
    for s in ("top","right"): ax.spines[s].set_visible(False)
    ax.set_title(t,loc="left",fontsize=10.5); ax.set_xlabel("temperature [K]")
axs[0].set_ylabel("water vapour partial pressure [bar]")
h,l=axs[0].get_legend_handles_labels()
fig.legend(h,l,loc="lower center",ncol=5,frameon=False,fontsize=8.8,bbox_to_anchor=(.5,.075))
fig.suptitle("ATHAD_PERID, iteration 200, without and with the two rate fixes",x=.012,ha="left",fontsize=13)
fig.text(.012,.012,"Equatorial column (k = 0); markers: model levels. Same config and settings except ATM_PRECIP_DIMENSIONAL and ATM_MELT_LIMIT (both off / both on); P0 ran on an earlier binary.\n"
 "Prescribed temperature profile; P2 stays close to its starting state. Neither is a converged climate. Water vapour is printed to 0.0001 kg/kg, so the cold top is approximate.",fontsize=7.8,color=MUTED)
fig.tight_layout(rect=(0,.13,1,1)); fig.savefig(out)
