import sys,glob,re
p0=float(sys.argv[1])
for d in sys.argv[2:]:
    fs=sorted(glob.glob(d+"/Hadean_Atm_zonal_87_*.vtk"),key=lambda f:int(re.findall(r"_(\d+)\.vtk",f)[0]))
    out=[]
    for f in fs:
        n=int(re.findall(r"_(\d+)\.vtk",f)[0])
        with open(f) as fh:
            for l in fh:
                if l.startswith("SCALARS PressureDynamic"):
                    next(fh); v=[]
                    for l2 in fh:
                        if l2[0].isalpha(): break
                        v+= [abs(float(x)) for x in l2.split()]
                    out.append(f"{n}:{max(v)/p0:.1f}"); break
    print(d, " ".join(out))
