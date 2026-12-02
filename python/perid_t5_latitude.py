#!/usr/bin/env python3
"""ATHAD_PERID, T5 (T3's settings + ATM_RATE_SCALE=1, 1000 it, 24 threads), zonal slice k = 87: water vapour, cloud water and cloud ice against latitude.
Top row: column amounts [kg/m2], it 1000 against it 600 (before the polar event near it 690); bottom row: latitude-height sections at it 1000.
Run: ../../ATHAD_PERID/python/polarice_2026-12-02/T5.   python3 perid_t5_latitude.py [../doc/perid_t5_latitude.png]   (in ATHAD/python)"""
import sys,os,io,contextlib,numpy as np
OUT=os.path.abspath(sys.argv[1] if len(sys.argv)>1 else '../doc/perid_t5_latitude.png'); sys.argv=sys.argv[:1]
P=os.path.abspath('../../ATHAD_PERID/python'); sys.path.insert(0,P+'/noimerid_2026-12-01')
with contextlib.redirect_stdout(io.StringIO()):
    import cmp as C
C.DIR['T5']=P+'/polarice_2026-12-02/T5'; R={600:C.sl('T5',600),1000:C.sl('T5',1000)}; Z=C.Z; d=R[1000]
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,LogNorm
INK,MUTED,GRID='#1f1f1f','#6b6b6b','#e6e6e6'; COL={600:'#9a9a9a',1000:'#257de0'}
SEQ=LinearSegmentedColormap.from_list('blue',['#cce3fd','#84b9f3','#338ced','#2370cd','#1757ac','#0e3d7e']); SEQ.set_under('white')
plt.rcParams.update({'font.size':10,'axes.edgecolor':MUTED,'xtick.color':MUTED,'ytick.color':MUTED,'text.color':INK,'axes.labelcolor':INK})
lat=90-np.arange(181); TOP=21                                   # levels 0..20 = 0..21.9 km
F=(('q','water vapour',1.0),('cl','cloud water (liquid)',1e-3),('ice','cloud ice',1e-3))   # factor to kg/kg
def column(d,k,f):
    p=d['p']*1e5; return ((p[:-1]-p[1:])/9.8066*0.5*(d[k][:-1]+d[k][1:])*f).sum(0)
fig=plt.figure(figsize=(17,9.5)); gs=fig.add_gridspec(2,3,height_ratios=(1,1.3),hspace=.33,wspace=.22)
for c,(k,nm,f) in enumerate(F):
    a=fig.add_subplot(gs[0,c])
    for it in (600,1000): a.plot(lat,column(R[it],k,f),color=COL[it],lw=2 if it==1000 else 1.5,label=f'it {it}'+(' (before the polar event)' if it==600 else ''))
    a.set_title(f'{nm}: column amount',loc='left',fontsize=11); a.set_ylabel('kg/m$^2$'); a.set_xlim(90,-90); a.set_xticks(range(80,-81,-20)); a.grid(color=GRID,lw=.8); a.set_axisbelow(True)
    for s in ('top','right'): a.spines[s].set_visible(False)
    if c==0: a.legend(frameon=False,fontsize=9)
    a=fig.add_subplot(gs[1,c]); x=d[k][:TOP]*f*1e3; pos=x[x>0]
    norm=LogNorm(vmin=max(pos.min(),1e-3) if k!='q' else pos.min(),vmax=pos.max())
    m=a.pcolormesh(lat,Z[:TOP],np.where(x>0,x,1e-12),cmap=SEQ,norm=norm,shading='nearest')
    cs=a.contour(lat,Z[:TOP],d['T'][:TOP],levels=(-37,0),colors=MUTED,linewidths=1,linestyles=('--','-')); a.clabel(cs,fmt={-37:'-37 C',0:'0 C'},fontsize=8)
    a.set_title(f'{nm}, it 1000',loc='left',fontsize=11); a.set_xlim(90,-90); a.set_xticks(range(80,-81,-20)); a.set_ylabel('height [km]'); a.set_xlabel('latitude [deg N]')
    fig.colorbar(m,ax=a,pad=.02).set_label('g/kg (log)'+('' if k=='q' else ', white = none or < 0.001'))
fig.suptitle('ATHAD_PERID, T5 at iteration 1000, zonal slice k = 87: vapour, liquid and ice  (dashed -37 C, solid 0 C)',x=.01,ha='left',fontsize=12)
fig.savefig(OUT,dpi=100,bbox_inches='tight'); print(OUT)
for it in (600,1000):
    print(it,' '.join('%s max %.4g g/kg'%(k,(R[it][k][:TOP]*f*1e3).max()) for k,_,f in F))
