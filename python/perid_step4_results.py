#!/usr/bin/env python3
"""RESULTS of step 4 (ATHAD_PERID, S4 = I1's settings, 500 it, 24 threads, limits agreed before the run): every gate quantity against iteration, with its limit.
Run: ../../ATHAD_PERID/python/step4_2026-12-02 (gate.py, gate.out); I1 (it 0-200) from noimerid_2026-12-01 for comparison.
python3 perid_step4_results.py [../doc/perid_step4_results.png]   (in ATHAD/python)"""
import sys,os,io,re,contextlib,numpy as np
OUT=os.path.abspath(sys.argv[1] if len(sys.argv)>1 else '../doc/perid_step4_results.png'); sys.argv=sys.argv[:1]
P=os.path.abspath('../../ATHAD_PERID/python'); sys.path.insert(0,P+'/noimerid_2026-12-01')
with contextlib.redirect_stdout(io.StringIO()):
    import cmp as C
    from cmp import D,T,POLE,zv,zh,Z
C.DIR['S4']=P+'/step4_2026-12-02/S4'; T['S4']=open(C.DIR['S4']+'/run.log',errors='replace').read()
J=tuple(range(0,501,50)); S={it:C.sl('S4',it) for it in J}; I={it:D['I1',it] for it in (0,50,100,150,200)}
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
INK,MUTED,GRID='#1f1f1f','#6b6b6b','#e6e6e6'; CS,CI,CL='#257de0','#f47230','#c0392b'
plt.rcParams.update({'font.size':10,'axes.edgecolor':MUTED,'xtick.color':MUTED,'ytick.color':MUTED,'text.color':INK,'axes.labelcolor':INK})
Q=slice(1,180)
def dip(d): return d['e'][1:9,Q][d['cl'][1:9,Q]>1e-3].min()
def lapse(d): l=-(d['T'][1:]-d['T'][:-1])/np.diff(Z)[:,None]; return l[:9,Q].max()
def top(d): return d['e'][15:19,Q].max()
def drift(t):
    v=[(int(a),float(b)) for a,b in re.findall(r'iter (\d+), air rows only, post-RK4: (\S+)',t)]; return [a for a,_ in v],[b-v[0][1] for _,b in v]
def snow(t):
    r={};k=None
    for l in t.splitlines():
        m=re.search(r'ice-scheme call (\d+), j = (\d+)',l)
        if m: k=(int(m[1]),int(m[2])); continue
        if k and k[1]==4 and '[rate probe] P_snow used [mm/d]' in l: r[2*k[0]]=float(l.split('[rate probe] ')[1][24:].split()[1])
    return sorted(r),[r[x] for x in sorted(r)]
PAN=(('the dip: lowest e/p_sat with cloud, 0.5-5.2 km',dip,('>=',.97),'agreed'),
     ('dry layers: steepest lapse below 6 km [K/km]',lapse,('<=',9.),'agreed (limit: no latitude above 9)'),
     ('the cold top: largest e/p_sat, 13-18 km',top,('<=',1.05),'agreed'),
     ('water: air rows, frozen weights [% of the water]',None,('|<=|',.05),'agreed'),
     ('polar ice, 86 N, 14.6 km [g/kg]',lambda d:d['ice'][16,4],('grow',None),'carried from I1: growth it 200->500 <= 0.000129'),
     ('snow falling into 86 N, 9.2 km [mm/d]',None,('grow',1.1),'carried from I1: it 200->500 <= +10 %'),
     ('|S_r| at 87 S, 9.2 km [g/(kg s)]',lambda d:abs(d['Sr'][12,177]),('grow',1.1),'carried from I1: it 200->500 <= +10 %'),
     ('cloud zigzag across latitude, away from the poles',lambda d:zh(d['cl'],~POLE,1e-3),('grow',1.2),'carried from I1: growth it 200->500 <= +20 %'))
fig,ax=plt.subplots(2,4,figsize=(19,8.6)); ax=ax.ravel(); res=[]
for a,(tt,f,(kind,lim),note) in zip(ax,PAN):
    if tt.startswith('water'):
        x,y=drift(T['S4']); xi,yi=drift(T['I1']); ok=abs(y[-1])<=lim; a.axhline(-lim,color=CL,lw=1,ls='--'); a.axhline(lim,color=CL,lw=1,ls='--')
    elif tt.startswith('snow'):
        x,y=snow(T['S4']); xi,yi=snow(T['I1']); y200=y[x.index(200)]; ok=y[-1]<=lim*y200; a.plot([200,500],[y200,lim*y200],color=CL,lw=1,ls='--')
    else:
        x=list(J); y=[f(S[i]) for i in J]; xi=list(I); yi=[f(I[i]) for i in I]
        if kind=='grow':
            y200=y[J.index(200)]; top_=y200+0.000129 if lim is None else lim*y200; ok=max(y[5:])<=top_; a.plot([200,500],[y200,top_],color=CL,lw=1,ls='--')
        else:
            a.axhline(lim,color=CL,lw=1,ls='--'); ok=(min(y[5:])>=lim) if kind=='>=' else (max(y[5:])<=lim)
    a.plot(xi,yi,color=CI,lw=2,marker='s',ms=6,mec='white',mew=1.2,label='I1 (it 0-200)',zorder=3)
    a.plot(x,y,color=CS,lw=2,marker='o',ms=5 if len(x)<40 else 0,mec='white',mew=1.2,label='S4 (it 0-500)',zorder=2)
    a.axvspan(250,500,color='#f4f4f4',zorder=0); res.append(ok)
    a.set_title(tt+'\n'+('MET' if ok else 'NOT MET')+': '+note,loc='left',fontsize=10,color=INK if ok else CL); a.grid(color=GRID,lw=.8); a.set_axisbelow(True); a.set_xlim(-10,510)
    for s in ('top','right'): a.spines[s].set_visible(False)
for a in ax[4:]: a.set_xlabel('iteration')
h,l=ax[0].get_legend_handles_labels(); h.append(plt.Line2D([],[],color=CL,lw=1,ls='--')); l.append('limit (judged in the shaded window, it 250-500)')
fig.legend(h,l,frameon=False,loc='lower center',ncol=3,fontsize=10)
fig.suptitle('ATHAD_PERID step 4: S4 = I1\'s settings, 500 iterations, 24 threads -- top row: the four agreed quantities (all met); bottom row: limits carried over from I1\'s gate (not met)',x=.01,ha='left',fontsize=12)
fig.tight_layout(rect=(0,.05,1,.96)); fig.savefig(OUT,dpi=100); print(OUT,res)
