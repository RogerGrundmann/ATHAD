#!/usr/bin/env python3
"""ATHAD_PERID, it 200, zonal slice k = 87: cloud water, cloud ice and water vapour against latitude, I1 (knob off) and P6 (ATM_SAT_PHASE_RULE=1).
Top row: column amounts [kg/m2] against latitude; rows 2-3: latitude-height sections. Runs: ../../ATHAD_PERID/python/noimerid_2026-12-01/I1, phase6_2026-12-02/P6.
python3 perid_p6_latitude.py [../doc/perid_p6_latitude.png]   (in ATHAD/python)"""
import sys,os,io,contextlib,numpy as np
OUT=os.path.abspath(sys.argv[1] if len(sys.argv)>1 else '../doc/perid_p6_latitude.png'); sys.argv=sys.argv[:1]
P=os.path.abspath('../../ATHAD_PERID/python'); sys.path.insert(0,P+'/noimerid_2026-12-01')
with contextlib.redirect_stdout(io.StringIO()):
    import cmp as C
C.DIR['P6']=P+'/phase6_2026-12-02/P6'; R={'I1':C.D['I1',200],'P6':C.sl('P6',200)}; Z=C.Z
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,LogNorm
INK,MUTED,GRID='#1f1f1f','#6b6b6b','#e6e6e6'; COL={'I1':'#257de0','P6':'#f47230'}
SEQ=LinearSegmentedColormap.from_list('blue',['#cce3fd','#84b9f3','#338ced','#2370cd','#1757ac','#0e3d7e']); SEQ.set_under('white')
plt.rcParams.update({'font.size':10,'axes.edgecolor':MUTED,'xtick.color':MUTED,'ytick.color':MUTED,'text.color':INK,'axes.labelcolor':INK})
lat=90-np.arange(181); TOP=21                                   # levels 0..20 = 0..21.9 km
F=(('cl','cloud water',1e-3),('ice','cloud ice',1e-3),('q','water vapour',1.0))   # field, name, factor to kg/kg ('q' is already kg/kg)
def column(d,k,f):
    p=d['p']*1e5; return ((p[:-1]-p[1:])/9.8066*0.5*(d[k][:-1]+d[k][1:])*f).sum(0)
fig=plt.figure(figsize=(17,12.5)); gs=fig.add_gridspec(3,3,height_ratios=(1,1.15,1.15),hspace=.38,wspace=.22)
for c,(k,nm,f) in enumerate(F):
    a=fig.add_subplot(gs[0,c])
    for r,d in R.items(): a.plot(lat,column(d,k,f),color=COL[r],lw=2,label=f'{r}' + (' (knob off)' if r=='I1' else ' (ATM_SAT_PHASE_RULE=1)'))
    a.set_title(f'{nm}: column amount',loc='left',fontsize=11); a.set_ylabel('kg/m$^2$'); a.set_xlim(90,-90); a.set_xticks(range(80,-81,-20)); a.grid(color=GRID,lw=.8); a.set_axisbelow(True)
    for s in ('top','right'): a.spines[s].set_visible(False)
    if c==0: a.legend(frameon=False,fontsize=9)
    g=1e3 if k!='q' else 1e3                                     # g/kg
    vals=np.concatenate([R[r][k][:TOP].ravel()*(f*1e3) for r in R]); pos=vals[vals>0]
    norm=LogNorm(vmin=max(pos.min(),1e-3) if k!='q' else pos.min(),vmax=pos.max())
    for row,r in ((1,'I1'),(2,'P6')):
        a=fig.add_subplot(gs[row,c]); x=R[r][k][:TOP]*f*1e3
        m=a.pcolormesh(lat,Z[:TOP],np.where(x>0,x,1e-12),cmap=SEQ,norm=norm,shading='nearest')
        cs=a.contour(lat,Z[:TOP],R[r]['T'][:TOP],levels=(-37,0),colors=MUTED,linewidths=1,linestyles=('--','-'))
        a.clabel(cs,fmt={-37:'-37 C',0:'0 C'},fontsize=8)
        a.set_title(f'{nm}, {r}',loc='left',fontsize=11); a.set_xlim(90,-90); a.set_xticks(range(80,-81,-20)); a.set_ylabel('height [km]')
        if row==2: a.set_xlabel('latitude [deg N]')
        fig.colorbar(m,ax=a,pad=.02).set_label('g/kg (log)' + ('' if k=='q' else ', white = none or < 0.001'))
fig.suptitle('ATHAD_PERID, iteration 200, zonal slice: where the cloud water, ice and vapour are  (dashed -37 C, solid 0 C)',x=.01,ha='left',fontsize=12)
fig.savefig(OUT,dpi=100,bbox_inches='tight'); print(OUT)
