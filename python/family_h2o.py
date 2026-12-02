#!/usr/bin/env python3
"""Water's properties as the three Hadean models compute them -- the README figure (doc/family_h2o.png in ATHAD, ATHAD_COND and ATHAD_PERID).
Every value comes from the models' own SaturationH2O.h / MixtureAtm.h (identical in the three trees for the functions used here),
compiled into a small table program from ATHAD_PERID's copy; nothing is refitted. The phase split CND and the cold fade alpha are
SaturationAdjustment.h's. Panels (e) and (f) use each model's own surface pressure p_0 and composition (param.py), so the curve is the
saturation mass fraction of THAT atmosphere's carrier gas. Replaces the draft perid_h2o_properties_draft.py.
python3 family_h2o.py [../doc/family_h2o.png]   (in ATHAD/python)"""
import sys,os,subprocess,tempfile,io,numpy as np
OUT=os.path.abspath(sys.argv[1] if len(sys.argv)>1 else '../doc/family_h2o.png')
INC=os.path.abspath('../../ATHAD_PERID/atmosphere')
# name, colour (as family_phase.py), p_0 [hPa], mole fractions H2O CO2 N2 CH4 NH3 H2 CO SO2 (param.py), label
M=(("ATHAD",      "#f47230", 250000., (.800,.100,.030,.014,.014,.014,.014,.014),        "ATHAD, 250 bar"),
   ("ATHAD_COND", "#00b894",  60000., (.5578,.3459,.0263,.014,.014,.014,.014,.014),     "ATHAD_COND, 60 bar"),
   ("ATHAD_PERID","#257de0",  12500., (.0463,.7417,.1590,.0106,.0106,.0106,.0106,.0106),"ATHAD_PERID, 12.5 bar"))
SRC=r'''
#include "SaturationH2O.h"
#include <cstdio>
#include <cstdlib>
using namespace SaturationH2O; namespace A=AtmMixture;
int main(int argc,char**argv){
  const double P=atof(argv[1]); double x[8]; for(int i=0;i<8;i++) x[i]=atof(argv[2+i]);
  const double Mm[8]={A::M_H2O,A::M_CO2,A::M_N2,A::M_CH4,A::M_NH3,A::M_H2,A::M_CO,A::M_SO2};
  double m=0,xs=0; for(int i=1;i<8;i++){m+=x[i]*Mm[i]; xs+=x[i];} const double Mo=m/xs;
  printf("# Mo %.6f\n",Mo);
  for(double T=150.0;T<A::T_CRIT_H2O;T+=0.25)
    printf("%.2f %.8e %.8e %.6e %.6e %.6e %.8e %.8e\n",T,saturationPressure(T),T<=T_TRIPLE?sublimationPressure(T):-1.0,
           latentHeat(T),latentHeatSublimation(T),latentHeatAuto(T),saturationMassFractionAt(T,P,Mo),dqSatdT(T,P,Mo));
}'''
d=tempfile.mkdtemp(); open(d+'/t.cpp','w').write(SRC)
subprocess.run(['g++','-O2','-std=c++17','-I',INC,d+'/t.cpp','-o',d+'/t'],check=True)
R={}
for name,col,p,x,lab in M:
    txt=subprocess.run([d+'/t',str(p)]+[str(v) for v in x],check=True,capture_output=True,text=True).stdout
    R[name]=(float(txt.split('\n',1)[0].split()[2]),np.loadtxt(io.StringIO(txt)))
D=R['ATHAD'][1]; T,pl,pi,Lv,Ls,La=D[:,:6].T
TT,TC,t0,t00,RV=273.16,647.096,273.15,236.15,461.52

import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
INK,MUTED,GRID='#1f1f1f','#6b6b6b','#e6e6e6'; LIQ,ICE='#257de0','#f47230'
plt.rcParams.update({'font.size':13,'axes.titlesize':14,'legend.fontsize':11.5,'axes.edgecolor':MUTED,'xtick.color':MUTED,
                     'ytick.color':MUTED,'text.color':INK,'axes.labelcolor':INK,'figure.facecolor':'white','axes.facecolor':'white'})
fig,ax=plt.subplots(2,3,figsize=(13.5,9.6)); ax=ax.ravel()
def deco(a,t,xl='temperature [K]'):
    a.set_title(t,loc='left'); a.grid(color=GRID,lw=.8); a.set_axisbelow(True); a.set_xlabel(xl)
    for s in ('top','right'): a.spines[s].set_visible(False)
def marks(a,which,y=.015):
    lo,hi=a.get_xlim()
    for k,x,l in (('t00',t00,'−37 °C'),('tt',TT,'triple point'),('tc',TC,'critical point')):
        if k in which and lo<x<hi:
            a.axvline(x,color=MUTED,lw=.9,ls=':')
            a.text(x,y,l,ha='right' if k=='tc' else 'left',va='bottom' if y<.5 else 'top',fontsize=10,color=MUTED,transform=a.get_xaxis_transform(),
                   bbox=dict(facecolor='white',edgecolor='none',pad=1.2,alpha=.85))

# (a) saturation pressure, with the three surface pressures
a=ax[0]; m=pl>0; a.semilogy(T[m],pl[m],color=LIQ,lw=2.4,label='over liquid')
m=pi>0; a.semilogy(T[m],pi[m],color=ICE,lw=2.4,label='over ice')
for name,col,p,x,lab in M: a.axhline(p,color=col,lw=1.6,ls='--'); a.text(155,p*1.35,lab.split(', ')[1]+' ('+name+')',fontsize=10.5,color=col)
a.set_xlim(150,660); a.set_ylim(1e-7,1e6); deco(a,'(a) saturation vapour pressure [hPa]'); marks(a,('tt','tc'))
a.legend(frameon=False,loc='center right',bbox_to_anchor=(1.0,0.33))

# (b) liquid over ice
a=ax[1]; m=(T>=180)&(T<=TT)&(pi>0); a.plot(T[m],pl[m]/pi[m],color=LIQ,lw=2.4)
a.set_xlim(180,280); a.set_ylim(.9,2.6); deco(a,'(b) over liquid ÷ over ice'); marks(a,('t00','tt'))
for x in (221.0,t00,250.0):
    k=np.argmin(abs(T-x)); a.plot(T[k],pl[k]/pi[k],'o',color=LIQ,ms=8,mec='white',mew=1.5)
    a.annotate('%.2f'%(pl[k]/pi[k]),(T[k],pl[k]/pi[k]),xytext=(8,5),textcoords='offset points',fontsize=11.5)
a.text(.03,.07,'air saturated over liquid is\nsupersaturated over ice\nby this factor',transform=a.transAxes,ha='left',va='bottom',fontsize=11,color=MUTED)

# (c) latent heats
a=ax[2]; a.plot(T,Lv/1e6,color=LIQ,lw=2.4,label='vaporisation')
w=T<TT+25; a.plot(T[w],Ls[w]/1e6,color=ICE,lw=2.4,label='sublimation\n(+ heat of fusion)')
a.plot(T,La/1e6,color=INK,lw=1.2,ls='--',label='used by the model')
a.set_xlim(150,660); a.set_ylim(0,3.3); deco(a,'(c) latent heat [MJ/kg]'); marks(a,('tt','tc')); a.legend(frameon=False,loc='upper right')

# (d) phase split and cold fade
a=ax[3]; Tp=np.linspace(200,290,500); CND=np.clip((Tp-t00)/(t0-t00),0,1); AL=1/(1+np.exp(-(Tp-t00)/5))
a.plot(Tp,CND,color=LIQ,lw=2.4,label='to cloud water')
a.plot(Tp,1-CND,color=ICE,lw=2.4,label='to cloud ice')
a.plot(Tp,AL,color='#8a8a8a',lw=2,ls='--',label='cold fade')
a.set_xlim(200,290); a.set_ylim(-.03,1.42); a.set_yticks([0,.25,.5,.75,1]); deco(a,'(d) condensate split by temperature'); marks(a,('t00','tt'))
a.legend(frameon=False,loc='upper center',ncol=3,fontsize=10.5,handlelength=1.6,columnspacing=1.0)

# (e) saturation mass fraction, each model's own atmosphere at its surface pressure
a=ax[4]
for name,col,p,x,lab in M:
    Mo,DD=R[name]; q=DD[:,6]; m=q<1; a.semilogy(DD[m,0],1e3*q[m],color=col,lw=2.4,label=lab)
a.axhline(1e3,color=MUTED,lw=.9,ls=':'); a.text(155,1.3e3,'pure vapour',fontsize=10.5,color=MUTED)
a.set_xlim(150,660); a.set_ylim(1e-5,5e3); deco(a,'(e) saturation mass fraction [g/kg]'); marks(a,('tt','tc')); a.legend(frameon=False,loc='center right',bbox_to_anchor=(1.0,0.27))

# (f) sensitivity, exact against the dilute textbook form
a=ax[5]
for name,col,p,x,lab in M:
    Mo,DD=R[name]; q,dq=DD[:,6],DD[:,7]; m=(q<1)&(q>0); a.plot(DD[m,0],100*dq[m]/q[m],color=col,lw=2.4,label=lab)
a.plot(T,100*La/(RV*T**2),color=INK,lw=1.2,ls='--',label='textbook, water as a trace')
a.set_xlim(150,660); a.set_ylim(0,25); deco(a,'(f) saturation change per K [%]'); marks(a,('tt','tc'),y=.985); a.legend(frameon=False,loc='center right',bbox_to_anchor=(1.0,0.55))

fig.suptitle("Water's properties as the three Hadean models compute them",x=.01,ha='left',fontsize=16)
fig.tight_layout(rect=(0,0,1,.965)); fig.savefig(OUT,dpi=100); print(OUT,' '.join('%s M_other %.2f g/mol'%(n,1e3*R[n][0]) for n in R))
