# All latitudes of a zonal slice: cells with 236 <= T < 273.16 K, condensate >= 1 g/kg and HumidityRel < 90 %.
import sys, vtk, numpy as np
from vtk.util.numpy_support import vtk_to_numpy
for p in sys.argv[1:]:
    r=vtk.vtkStructuredGridReader(); r.SetFileName(p); r.ReadAllScalarsOn(); r.Update()
    g=r.GetOutput(); nx,ny,_=g.GetDimensions(); pd=g.GetPointData()
    f=lambda n: vtk_to_numpy(pd.GetArray(n)).reshape(ny,nx)
    T=f("Temperature")+273.15; cw=f("CloudWater"); ci=f("CloudIce"); rh=f("HumidityRel")
    m=(T>=236)&(T<273.16)&(cw+ci>=1.0)&(rh>=0)&(rh<90)
    band=(T>=236)&(T<273.16)&(cw+ci>=1.0)
    s="%-75s band cells with >=1 g/kg condensate %5d, of them RH<90%% %5d"%(p[-75:],band.sum(),m.sum())
    if m.sum():
        ii,jj=np.nonzero(m); s+="  levels %s lat rows %d..%d, RH %.0f..%.0f %%, cond %.1f..%.1f g/kg"%(sorted(set(ii.tolist())),jj.min(),jj.max(),rh[m].min(),rh[m].max(),(cw+ci)[m].min(),(cw+ci)[m].max())
    print(s)
