#!/usr/bin/env python3
"""DRAFT, no model run: fixes 3, 5, 6 for SaturationAdjustment (ATHAD_PERID) against today, cloud and ice after 25 calls from I1's it 0, three problem rows.
Offline: ../../ATHAD_PERID/python/phase4_2026-12-02 (cells.cpp, cells.py, compare.py).   python3 perid_phase4_draft.py [../doc/perid_phase4_draft.png]   (in ATHAD/python)"""
import sys,os
OUT=os.path.abspath(sys.argv[1] if len(sys.argv)>1 else "../doc/perid_phase4_draft.png"); sys.argv=sys.argv[:1]; sys.path.insert(0,os.path.abspath("../../ATHAD_PERID/python/phase4_2026-12-02"))
import io,contextlib,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
with contextlib.redirect_stdout(io.StringIO()):
    from cells import run,model
S=((0,'today','#257de0','o'),(3,'fix 3','#f47230','s'),(5,'fix 5 (mixed limit + re-split)','#00b894','^'),(6,'fix 6 (ice limit + re-split)','#f2a600','D'))
P=((15,range(26,40),'13.1 km, 50-64 N (the spike)'),(16,range(8,22),'14.6 km, 68-82 N (ice edge)'),(17,range(50,66),'16.2 km, 24-40 N (thin cloud)'))
R={f:run(f,25,0) for f,*_ in S}; m=model(50)
fig,ax=plt.subplots(2,3,figsize=(15,7.5),sharex='col')
for c,(l,js,t) in enumerate(P):
    lat=[90-j for j in js]
    for r,(k,nm) in enumerate(((1,'cloud water'),(2,'cloud ice'))):
        a=ax[r,c]; a.plot(lat,[m[k][l,j] for j in js],color='#8a8a8a',lw=1.5,ls='--',label='model I1, it 50')
        for f,lab,col,mk in S: a.plot(lat,[R[f][k][l,j] for j in js],color=col,lw=2,marker=mk,ms=8,mec='white',mew=1.5,label=lab)
        a.set_title(f'{nm}, {t}',fontsize=11,loc='left'); a.grid(color='#e6e6e6',lw=.8); a.set_axisbelow(True)
        for s in ('top','right'): a.spines[s].set_visible(False)
        if c==0: a.set_ylabel('g/kg')
        if r==1: a.set_xlabel('latitude [deg N]')
h,lb=ax[0,0].get_legend_handles_labels(); fig.legend(h,lb,frameon=False,fontsize=10,loc='lower center',ncol=5)
fig.suptitle('SaturationAdjustment phase rule, OFFLINE (no smoothing, rain, wind or RK4; T reset each call): 25 calls from I1 it 0',fontsize=12,x=.01,ha='left')
fig.tight_layout(rect=(0,.06,1,1)); fig.savefig(OUT,dpi=110); print(OUT)
