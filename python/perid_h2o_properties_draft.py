#!/usr/bin/env python3
"""DRAFT, no model run: water's physical curves as ATHAD_PERID uses them. Every number is computed by the model's own
headers (ATHAD_PERID/atmosphere/SaturationH2O.h, MixtureAtm.h), compiled here into a small table program; nothing is refitted.
Phase split CND = clamp((T - t_00)/(t_0 - t_00)) and the fade alpha = 1/(1 + exp(-(T - t_00)/5 K)) are SaturationAdjustment.h's.
Composition: PERID's param.py mole fractions (x_H2O 0.0463 at the sea surface); M_other = the dry carrier's mean molar mass.
python3 perid_h2o_properties_draft.py [../doc/perid_h2o_properties_draft.png]   (in ATHAD/python)"""
import sys,os,subprocess,tempfile,io,numpy as np
OUT=os.path.abspath(sys.argv[1] if len(sys.argv)>1 else '../doc/perid_h2o_properties_draft.png')
INC=os.path.abspath('../../ATHAD_PERID/atmosphere')
P=(12500.,1000.,100.)                       # hPa: PERID's surface (p_0), and two levels aloft
X=dict(H2O=.0463,CO2=.7417,N2=.1590,CH4=.0106,NH3=.0106,H2=.0106,CO=.0106,SO2=.0106)
SRC=r'''
#include "SaturationH2O.h"
#include <cstdio>
using namespace SaturationH2O; namespace A=AtmMixture;
int main(){
  const double x[8]={%s}, M[8]={A::M_H2O,A::M_CO2,A::M_N2,A::M_CH4,A::M_NH3,A::M_H2,A::M_CO,A::M_SO2};
  double m=0,xs=0; for(int i=1;i<8;i++){m+=x[i]*M[i]; xs+=x[i];} const double Mo=m/xs;
  const double P[3]={%s};
  printf("# Mo %%.6f\n",Mo);
  for(double T=150.0;T<A::T_CRIT_H2O;T+=0.25){
    const double pl=(T>=T_TRIPLE)?saturationPressure(T):saturationPressure(T>=0?T:0);
    printf("%%.2f %%.8e %%.8e %%.6e %%.6e %%.6e",T,saturationPressure(T),T<=T_TRIPLE?sublimationPressure(T):-1.0,
           latentHeat(T),latentHeatSublimation(T),latentHeatAuto(T));
    for(int k=0;k<3;k++) printf(" %%.8e %%.8e",saturationMassFractionAt(T,P[k],Mo),dqSatdT(T,P[k],Mo));
    printf("\n");}
}'''%(','.join(str(v) for v in X.values()),','.join(str(p) for p in P))
d=tempfile.mkdtemp(); open(d+'/t.cpp','w').write(SRC)
subprocess.run(['g++','-O2','-std=c++17','-I',INC,d+'/t.cpp','-o',d+'/t'],check=True)
txt=subprocess.run([d+'/t'],check=True,capture_output=True,text=True).stdout
Mo=float(txt.split('\n',1)[0].split()[2]); D=np.loadtxt(io.StringIO(txt))
T,pl,pi,Lv,Ls,La=D[:,:6].T; Q=D[:,6::2]; dQ=D[:,7::2]
TT,TC,t0,t00=273.16,647.096,273.15,236.15; TS=(358.15,348.15)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
INK,MUTED,GRID='#1f1f1f','#6b6b6b','#e6e6e6'; C1,C2,C3,C4='#257de0','#f47230','#00b894','#f2a600'
plt.rcParams.update({'font.size':10,'axes.edgecolor':MUTED,'xtick.color':MUTED,'ytick.color':MUTED,'text.color':INK,'axes.labelcolor':INK})
fig,ax=plt.subplots(2,3,figsize=(17,9.2)); ax=ax.ravel()
def deco(a,t,xl='T [K]'):
    a.set_title(t,loc='left',fontsize=10.5); a.grid(color=GRID,lw=.8); a.set_axisbelow(True); a.set_xlabel(xl)
    for s in ('top','right'): a.spines[s].set_visible(False)
def vlines(a,which=('t00','tt','tc','sea')):
    for k,x,l in (('t00',t00,'t_00 -37 C'),('tt',TT,'triple'),('tc',TC,'critical'),('sea',TS[0],'sea 85 C')):
        if k in which and a.get_xlim()[0]<x<a.get_xlim()[1]:
            a.axvline(x,color=MUTED,lw=.8,ls=':'); a.text(x,a.get_ylim()[1],' '+l,rotation=90,va='top',ha='left',fontsize=8,color=MUTED)
# (a) saturation pressures
a=ax[0]; m=pl>0; a.semilogy(T[m],pl[m],color=C1,lw=2,label='over liquid (IAPWS-95 line; used >= 273.16 K)')
m=pi>0; a.semilogy(T[m],pi[m],color=C2,lw=2,label='over ice Ih (IAPWS 2011; used < 273.16 K)')
for p,ls in zip(P,('-','--',':')): a.axhline(p,color=MUTED,lw=.9,ls=ls)
a.set_xlim(150,660); deco(a,'(a) saturation vapour pressure [hPa]\nlines: 12.5 bar (p_0), 1000 and 100 hPa'); vlines(a); a.legend(frameon=False,fontsize=8.5,loc='lower right')
# (b) liquid over ice
a=ax[1]; m=(T>=180)&(T<=TT)&(pi>0); a.plot(T[m],pl[m]/pi[m],color=C1,lw=2)
a.set_xlim(180,280); deco(a,'(b) p_sat over liquid / p_sat over ice\n= ice supersaturation of air saturated over liquid'); vlines(a,('t00','tt'))
for x in (t00,221.0,250.0): k=np.argmin(abs(T-x)); a.plot(T[k],pl[k]/pi[k],'o',color=C1,ms=7,mec='white',mew=1.5); a.annotate('%.2f at %.0f K'%(pl[k]/pi[k],x),(T[k],pl[k]/pi[k]),xytext=(8,4),textcoords='offset points',fontsize=8.5)
# (c) latent heats
a=ax[2]; a.plot(T,Lv/1e6,color=C1,lw=2,label='L_v, vaporisation (Watson, 0 at the critical point)')
a.plot(T[T<TT+20],Ls[T<TT+20]/1e6,color=C2,lw=2,label='L_s = L_v + 3.337e5, sublimation')
a.plot(T,La/1e6,color=INK,lw=1,ls='--',label='latentHeatAuto: the one the model takes (jumps at 273.16 K)')
a.set_xlim(150,660); a.set_ylim(0,3.1); deco(a,'(c) latent heat [MJ/kg]\n'); vlines(a); a.legend(frameon=False,fontsize=8.5,loc='lower left')
# (d) phase split
a=ax[3]; Tp=np.linspace(200,290,500); CND=np.clip((Tp-t00)/(t0-t00),0,1); AL=1/(1+np.exp(-(Tp-t00)/5))
a.plot(Tp,CND,color=C1,lw=2,label='CND = clamp((T - t_00)/(t_0 - t_00)): share to cloud water')
a.plot(Tp,1-CND,color=C2,lw=2,label='DEP = 1 - CND: share to cloud ice')
a.plot(Tp,AL,color=C3,lw=2,ls='--',label='alpha = 1/(1 + exp(-(T - t_00)/5 K)): clampAndFade gain (knob off)')
a.set_xlim(200,290); a.set_ylim(-.03,1.05); deco(a,'(d) SaturationAdjustment phase split [share]\n'); vlines(a,('t00','tt')); a.legend(frameon=False,fontsize=8.5,loc='center right')
# (e) saturation mass fraction
a=ax[4]
for k,(p,c) in enumerate(zip(P,(C1,C2,C3))): m=Q[:,k]<1; a.semilogy(T[m],1e3*Q[m,k],color=c,lw=2,label='%g hPa'%p)
a.axhline(1e3,color=MUTED,lw=.8,ls=':'); a.set_xlim(150,660); a.set_ylim(1e-5,2e3)
deco(a,'(e) saturation mass fraction q_sat [g/kg]\nexact, M_other = %.2f g/mol; 1000 = pure vapour'%(1e3*Mo)); vlines(a); a.legend(frameon=False,fontsize=8.5,loc='lower right',title='pressure',title_fontsize=8.5)
# (f) Clausius-Clapeyron sensitivity
a=ax[5]
for k,(p,c) in enumerate(zip(P,(C1,C2,C3))): m=(Q[:,k]<1)&(Q[:,k]>0); a.plot(T[m],100*dQ[m,k]/Q[m,k],color=c,lw=2,label='exact, %g hPa'%p)
a.plot(T,100*La/(461.52*T**2),color=INK,lw=1,ls='--',label='dilute L/(R_v T^2), any pressure')
a.set_xlim(150,660); a.set_ylim(0,25); deco(a,'(f) (dq_sat/dT)/q_sat [% per K]\nexact against the dilute textbook form'); vlines(a); a.legend(frameon=False,fontsize=8.5,loc='upper right')
fig.suptitle('ATHAD_PERID: water\'s physical curves as the model computes them (SaturationH2O.h, SaturationAdjustment.h) -- DRAFT, no model run',x=.01,ha='left',fontsize=12)
fig.tight_layout(rect=(0,0,1,.97)); fig.savefig(OUT,dpi=100); print(OUT,'M_other = %.4f g/mol'%(1e3*Mo))
