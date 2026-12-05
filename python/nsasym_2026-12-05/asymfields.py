# N-S asymmetry per field in the zonal slice (k = 87), t24 vs t12: symmetric fields f(j) - f(180-j), v antisymmetric f(j) + f(180-j).
import numpy as np, sys
def read(f):
    d={}; cur=None
    for l in open(f):
        if l.startswith("SCALARS"): cur=l.split()[1]; d[cur]=[]; continue
        if l.startswith("LOOKUP_TABLE"): continue
        if l[0].isalpha(): cur=None; continue
        if cur: d[cur]+= [float(x) for x in l.split()]
    return {k:np.array(v).reshape(41,181) for k,v in d.items()}   # [i][j], j = 0 is 90 N
for it in [int(x) for x in sys.argv[1:]]:
  A=read(f"t24/out/Hadean_Atm_zonal_87_{it}.vtk"); B=read(f"t12/out/Hadean_Atm_zonal_87_{it}.vtk")
  for name,sym in (("Temperature",1),("v-Component",-1),("w-Component",1),("u-Component",1),("PressureDynamic",1),("WaterVapour",1),("CloudWater",1)):
    out=[]
    for tag,D in (("t24",A),("t12",B)):
        f=D[name]; asym=f-sym*f[:,::-1]; sc=np.abs(f).max() or 1
        i,j=np.unravel_index(np.abs(asym).argmax(),asym.shape)
        out.append(f"{tag} {np.abs(asym).max()/sc:.2e} @ i={i:2d} lat {90-j:+d}")
    print(f"it {it} {name:16s} " + "   ".join(out))
