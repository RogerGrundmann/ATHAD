import sys, numpy as np, glob, re, os
for d in sys.argv[1:]:
    fs = sorted(glob.glob(d+"/meridional_streamfunction_*.csv"), key=lambda f:int(re.findall(r"_(\d+)\.csv",f)[0]))
    print("==", d)
    for f in fs:
        n=int(re.findall(r"_(\d+)\.csv",f)[0])
        a=np.genfromtxt(f,delimiter=",",names=True)
        lat=a["lat_deg"]; z=a["height_m"]; p=a["psi_kg_per_s"]; v=a["vbar_mps"]
        P={(round(l),round(h,1)):x for l,h,x in zip(lat,z,p)}; V={(round(l),round(h,1)):x for l,h,x in zip(lat,z,v)}
        ds=[];dv=[]
        for (l,h),x in P.items():
            if l>0 and (-l,h) in P: ds.append(x+P[(-l,h)]); dv.append(V[(l,h)]+V[(-l,h)])
        ds=np.abs(ds); dv=np.abs(dv); pk=np.abs(p).max()
        print(f"it {n:5d}  max|Psi(l)+Psi(-l)|/max|Psi| = {ds.max()/pk:.2e}  rms = {np.sqrt((ds**2).mean())/pk:.2e}   max|v(l)+v(-l)| = {dv.max():.2e} m/s (max|v| {np.abs(v).max():.2f})")
