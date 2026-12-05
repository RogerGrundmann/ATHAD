#!/usr/bin/env python3
"""Cutaway globe of a Hadean-family model (draft): look INTO the atmosphere through a removed wedge.

    python3 cutaway3d.py Hadean_Atm_sphere_500.vts meridional_streamfunction_500.csv -o cutaway.png [--exag 4]

Reads the sphere .vts written with the panorama (pole rows left out) and the meridional streamfunction CSV of the
same iteration. The radius is REBUILT from the true layer heights (taken from the CSV), radius = 1 + exag*h/R_E,
because the file's display radius is level index, which on the stretched grid is not height. A wedge of longitudes
is removed; the two cut faces are coloured by temperature and carry the critical isotherm (647 K) and the
streamfunction contours (solid: one sense of rotation, dashed: the other); the condensate (cloud water + ice +
graupel above a threshold) is a white surface; the ground is the innermost shell. Reads only.
"""
import argparse, csv, math
import numpy as np
import vtk
from vtk.util import numpy_support as ns

ap = argparse.ArgumentParser()
ap.add_argument("vts"); ap.add_argument("psi_csv")
ap.add_argument("-o", default="cutaway.png")
ap.add_argument("--exag", type=float, default=6.0, help="vertical exaggeration of the shell")
ap.add_argument("--wedge", type=float, nargs=2, default=(0.0, 90.0), help="longitudes removed [deg]")
ap.add_argument("--cloud", type=float, default=1.0, help="condensate threshold [g/kg]")
ap.add_argument("--title", default="ATHAD -- inside the steam atmosphere over the magma ocean")
ap.add_argument("--size", type=int, nargs=2, default=(1600, 1200))
ap.add_argument("--cloudview", default="", help="Hadean_Atm_cloudview_<n>.vtk: colour the outer skin by its PhotoRGB (layer 0)")
ap.add_argument("--zmax", type=float, default=0.0, help="show only the shell below this height [km] (0: all)")
ap.add_argument("--ground", choices=("lava", "sea"), default="lava", help="colour ramp of the ground")
ap.add_argument("--ground-name", default="magma ocean", help="label of the ground")
ap.add_argument("--cloud-name", default="cloud deck (condensate)", help="label of the condensate contour")
ap.add_argument("--branch", default="Prescribed profile on the default branch, not a converged climate.",
                help="last sentence of the footer: which branch / run the state comes from")
a = ap.parse_args()
R_E = 6371.0e3
T_CRIT_C = 647.096 - 273.15

# ---------- read ----------
rd = vtk.vtkXMLStructuredGridReader(); rd.SetFileName(a.vts); rd.Update()
g = rd.GetOutput()
ni, nj, nk = g.GetDimensions()                     # i radial (fastest), j latitude, k longitude
P = ns.vtk_to_numpy(g.GetPoints().GetData()).astype(float).reshape(nk, nj, ni, 3)
def field(name):
    return ns.vtk_to_numpy(g.GetPointData().GetArray(name)).astype(float).reshape(nk, nj, ni)
T = field("Temperature")                                     # deg C
Q = field("CloudWater") + field("CloudIce") + field("CloudGraupel")   # g/kg

# ---------- true heights and the streamfunction from the CSV ----------
rows = list(csv.DictReader(open(a.psi_csv)))
by_lat = {}
for r in rows:
    by_lat.setdefault(int(round(float(r["lat_deg"]))), []).append((float(r["height_m"]), float(r["psi_kg_per_s"])))
h = np.array([z for z, _ in sorted(by_lat[0])])                           # level heights [m]
assert len(h) == ni, f"{len(h)} heights against {ni} levels"
psi_lat = {lat: np.array([p for _, p in sorted(v)]) for lat, v in by_lat.items()}

U = P / np.linalg.norm(P, axis=3, keepdims=True)                          # unit directions
lat_deg = np.degrees(np.arcsin(np.clip(U[..., 2], -1, 1)))[0, :, 0]       # per j
lon_deg = (np.degrees(np.arctan2(U[..., 1], U[..., 0]))[:, 0, 0]) % 360.0 # per k
rad = 1.0 + a.exag * h / R_E
P2 = U * rad[None, None, :, None]
PSI = np.zeros((nk, nj, ni))
for jj, la in enumerate(lat_deg):
    PSI[:, jj, :] = psi_lat[int(round(la))][None, :]

h_top = h[-1]
if a.zmax > 0.0:                                     # keep the levels up to the first one at or above zmax
    nkeep = int(np.searchsorted(h, a.zmax * 1e3)) + 1
    nkeep = min(nkeep, ni)
    P2, T, Q, PSI, h = P2[:, :, :nkeep], T[:, :, :nkeep], Q[:, :, :nkeep], PSI[:, :, :nkeep], h[:nkeep]
    ni = nkeep

def make_grid(ks):
    """Structured grid on a subset of longitudes (k indices), all j and i."""
    sg = vtk.vtkStructuredGrid(); sg.SetDimensions(ni, nj, len(ks))
    pts = vtk.vtkPoints(); pts.SetData(ns.numpy_to_vtk(P2[ks].reshape(-1, 3).copy(), deep=1)); sg.SetPoints(pts)
    for name, arr in (("T", T), ("Q", Q), ("psi", PSI)):
        v = ns.numpy_to_vtk(arr[ks].reshape(-1).copy(), deep=1); v.SetName(name); sg.GetPointData().AddArray(v)
    return sg

w0, w1 = a.wedge
inside = (lon_deg >= w0) & (lon_deg <= w1)
keep = np.where(~inside)[0]
faces = [np.where(np.isclose(lon_deg, w0, atol=0.6))[0][:1], np.where(np.isclose(lon_deg, w1, atol=0.6))[0][:1]]
# keep the kept range contiguous so the volume has no seam: roll the longitude order to start after the wedge
order = np.argsort((lon_deg - w1) % 360.0)
order = order[(lon_deg[order] < w0 - 1e-6) | (lon_deg[order] > w1 + 1e-6) | np.isin(order, faces[0]) | np.isin(order, faces[1])]
vol = make_grid(order)

ren = vtk.vtkRenderer(); ren.SetBackground(0.10, 0.10, 0.12)
def lut_inferno(lo, hi):
    ctf = vtk.vtkColorTransferFunction()
    stops = [(0.0, (0.0, 0.0, 0.016)), (0.15, (0.16, 0.04, 0.34)), (0.3, (0.40, 0.08, 0.43)), (0.45, (0.64, 0.17, 0.38)),
             (0.6, (0.85, 0.32, 0.23)), (0.75, (0.97, 0.55, 0.04)), (0.9, (0.98, 0.80, 0.25)), (1.0, (0.99, 1.0, 0.64))]
    for s, c in stops: ctf.AddRGBPoint(lo + s * (hi - lo), *c)
    return ctf
Tlo, Thi = float(np.nanmin(T)), float(np.nanmax(T))
lut = lut_inferno(Tlo, Thi)

def surface_actor(sg, scalar, ctf=None, color=None, opacity=1.0):
    gf = vtk.vtkStructuredGridGeometryFilter(); gf.SetInputData(sg)
    nm = vtk.vtkPolyDataNormals(); nm.SetInputConnection(gf.GetOutputPort()); nm.SplittingOff()
    m = vtk.vtkPolyDataMapper(); m.SetInputConnection(nm.GetOutputPort())
    if ctf is not None:
        m.SetScalarModeToUsePointFieldData(); m.SelectColorArray(scalar); m.SetLookupTable(ctf); m.ScalarVisibilityOn()
    else:
        m.ScalarVisibilityOff()
    act = vtk.vtkActor(); act.SetMapper(m)
    if color: act.GetProperty().SetColor(*color)
    act.GetProperty().SetOpacity(opacity)
    return act, gf

# ground: the innermost shell, every longitude
ex = vtk.vtkExtractGrid(); ex.SetInputData(vol); ex.SetVOI(0, 0, 0, nj - 1, 0, len(order) - 1)
ex.Update()
Tg = T[:, :, 0]; glo, ghi = float(Tg.min()), float(Tg.max())
lava = vtk.vtkColorTransferFunction()
ramp = (((0.0, (0.25, 0.03, 0.02)), (0.5, (0.62, 0.12, 0.03)), (0.85, (0.92, 0.36, 0.05)), (1.0, (1.0, 0.62, 0.15)))
        if a.ground == "lava" else
        ((0.0, (0.02, 0.10, 0.25)), (0.5, (0.04, 0.25, 0.50)), (1.0, (0.20, 0.55, 0.80))))
for s_, c_ in ramp:
    lava.AddRGBPoint(glo + s_ * (ghi - glo), *c_)
ground, _ = surface_actor(ex.GetOutput(), "T", lava); ground.GetProperty().SetAmbient(0.25)
ren.AddActor(ground)
for f in faces:                                             # planet interior (not modelled): half-discs
    pts = vtk.vtkPoints(); poly = vtk.vtkPolygon(); k0 = int(f[0])
    for jj in range(nj):
        pts.InsertNextPoint(*P2[k0, jj, 0])
    pts.InsertNextPoint(0.0, 0.0, 0.0)
    poly.GetPointIds().SetNumberOfIds(nj + 1)
    for n in range(nj + 1): poly.GetPointIds().SetId(n, n)
    cells = vtk.vtkCellArray(); cells.InsertNextCell(poly)
    pd = vtk.vtkPolyData(); pd.SetPoints(pts); pd.SetPolys(cells)
    tri = vtk.vtkTriangleFilter(); tri.SetInputData(pd)
    m = vtk.vtkPolyDataMapper(); m.SetInputConnection(tri.GetOutputPort())
    ia = vtk.vtkActor(); ia.SetMapper(m); ia.GetProperty().SetColor(0.22, 0.18, 0.17); ia.GetProperty().SetAmbient(0.4)
    ren.AddActor(ia)

# the two cut faces: temperature, critical isotherm, streamfunction contours
psimax = float(np.max(np.abs(PSI)))
for f in faces:
    fg = make_grid(f)
    act, gf = surface_actor(fg, "T", lut); act.GetProperty().SetAmbient(0.35); ren.AddActor(act)
    gf.Update()
    # critical isotherm (only where the column crosses it)
    if not (Tlo < T_CRIT_C < Thi): pass
    c = vtk.vtkContourFilter(); c.SetInputData(gf.GetOutput()); c.SetInputArrayToProcess(0, 0, 0, 0, "T")
    c.SetValue(0, T_CRIT_C if Tlo < T_CRIT_C < Thi else Thi + 1e6)
    tb = vtk.vtkTubeFilter(); tb.SetInputConnection(c.GetOutputPort()); tb.SetRadius(0.0035); tb.SetNumberOfSides(8)
    m = vtk.vtkPolyDataMapper(); m.SetInputConnection(tb.GetOutputPort()); m.ScalarVisibilityOff()
    ca = vtk.vtkActor(); ca.SetMapper(m); ca.GetProperty().SetColor(0.30, 0.85, 1.0); ren.AddActor(ca)
    # condensate: where the cloud deck is, on the face
    cc = vtk.vtkContourFilter(); cc.SetInputData(gf.GetOutput()); cc.SetInputArrayToProcess(0, 0, 0, 0, "Q")
    cc.SetValue(0, a.cloud)
    tb = vtk.vtkTubeFilter(); tb.SetInputConnection(cc.GetOutputPort()); tb.SetRadius(0.005); tb.SetNumberOfSides(8)
    m = vtk.vtkPolyDataMapper(); m.SetInputConnection(tb.GetOutputPort()); m.ScalarVisibilityOff()
    qa = vtk.vtkActor(); qa.SetMapper(m); qa.GetProperty().SetColor(1.0, 1.0, 1.0); qa.GetProperty().SetAmbient(0.7)
    ren.AddActor(qa)
    # streamfunction: levels each sense
    for sign, dashed in ((1, False), (-1, True)):
        cp = vtk.vtkContourFilter(); cp.SetInputData(gf.GetOutput()); cp.SetInputArrayToProcess(0, 0, 0, 0, "psi")
        for n, frac in enumerate((0.15, 0.4, 0.65, 0.9)):
            cp.SetValue(n, sign * frac * psimax)
        tb = vtk.vtkTubeFilter(); tb.SetInputConnection(cp.GetOutputPort()); tb.SetRadius(0.0028); tb.SetNumberOfSides(8)
        m = vtk.vtkPolyDataMapper(); m.SetInputConnection(tb.GetOutputPort()); m.ScalarVisibilityOff()
        pa = vtk.vtkActor(); pa.SetMapper(m)
        pa.GetProperty().SetColor(*((1.0, 1.0, 1.0) if not dashed else (0.45, 1.0, 0.55))); pa.GetProperty().SetAmbient(0.6)
        ren.AddActor(pa)

# outer skin: the top of the domain on the kept longitudes, pale (the planet seen from outside is its cloud deck)
ex2 = vtk.vtkExtractGrid(); ex2.SetInputData(vol); ex2.SetVOI(ni - 1, ni - 1, 0, nj - 1, 0, len(order) - 1); ex2.Update()
skin_grid = ex2.GetOutput()
if a.cloudview:
    # PhotoRGB of cloudview layer 0 (the whole column's condensate, a colour recipe, not radiative transfer),
    # matched to the skin by rounded latitude and longitude
    cr = vtk.vtkStructuredGridReader(); cr.SetFileName(a.cloudview); cr.ReadAllColorScalarsOn(); cr.Update()
    cg = cr.GetOutput(); cn = cg.GetDimensions()[0] * cg.GetDimensions()[1]       # one layer
    cp = ns.vtk_to_numpy(cg.GetPoints().GetData())[:cn].astype(float)
    rgb = ns.vtk_to_numpy(cg.GetPointData().GetArray("PhotoRGB"))[:cn].astype(float)
    if rgb.max() <= 1.0: rgb = rgb * 255.0
    cu = cp / np.linalg.norm(cp, axis=1, keepdims=True)
    key = lambda la, lo: (int(round(la)), int(round(lo)) % 360)
    table = {key(la, lo): c for la, lo, c in zip(np.degrees(np.arcsin(np.clip(cu[:, 2], -1, 1))),
                                                  np.degrees(np.arctan2(cu[:, 1], cu[:, 0])), rgb)}
    sp = ns.vtk_to_numpy(skin_grid.GetPoints().GetData()).astype(float)
    su = sp / np.linalg.norm(sp, axis=1, keepdims=True)
    cols = np.array([table.get(key(la, lo), (229, 232, 240)) for la, lo in
                     zip(np.degrees(np.arcsin(np.clip(su[:, 2], -1, 1))), np.degrees(np.arctan2(su[:, 1], su[:, 0])))],
                    dtype=np.uint8)
    ca_ = ns.numpy_to_vtk(cols, deep=1, array_type=vtk.VTK_UNSIGNED_CHAR); ca_.SetName("PhotoRGB")
    skin_grid.GetPointData().AddArray(ca_)
    gfs = vtk.vtkStructuredGridGeometryFilter(); gfs.SetInputData(skin_grid)
    nms = vtk.vtkPolyDataNormals(); nms.SetInputConnection(gfs.GetOutputPort()); nms.SplittingOff()
    ms = vtk.vtkPolyDataMapper(); ms.SetInputConnection(nms.GetOutputPort())
    ms.SetScalarModeToUsePointFieldData(); ms.SelectColorArray("PhotoRGB"); ms.SetColorModeToDirectScalars()
    ms.ScalarVisibilityOn()
    skin = vtk.vtkActor(); skin.SetMapper(ms)
    print("cloudview: skin coloured from", a.cloudview, " matched", len(table), "columns")
else:
    skin, _ = surface_actor(skin_grid, None, color=(0.90, 0.91, 0.94), opacity=1.0)
skin.GetProperty().SetAmbient(0.3); ren.AddActor(skin)

# colour bar and text
sb = vtk.vtkScalarBarActor(); sb.SetLookupTable(lut); sb.SetTitle("Temperature [C]"); sb.SetNumberOfLabels(6)
sb.SetLabelFormat("%.0f"); sb.SetWidth(0.07); sb.SetHeight(0.5); sb.SetPosition(0.9, 0.25); sb.SetUnconstrainedFontSize(True)
for tp in (sb.GetTitleTextProperty(), sb.GetLabelTextProperty()):
    tp.SetColor(0.9, 0.9, 0.9); tp.ItalicOff(); tp.BoldOff(); tp.ShadowOff(); tp.SetFontSize(18)
ren.AddActor2D(sb)
def text(s, x, y, size=18, color=(0.92, 0.92, 0.92)):
    t = vtk.vtkTextActor(); t.SetInput(s); t.GetTextProperty().SetFontSize(size); t.GetTextProperty().SetColor(*color)
    t.SetDisplayPosition(x, y); ren.AddActor2D(t)
W, H = a.size
text(a.title, 30, H - 50, 26)
crit = Tlo < T_CRIT_C < Thi
text(f"cut faces: temperature;  " + ("cyan: the critical isotherm, 647 K (no liquid water below it);  " if crit else "") +
     f"white / green: the overturning cells (meridional streamfunction, two senses of rotation);  "
     f"thick white: the cloud deck (condensate > {a.cloud:g} g/kg)", 30, 50, 14, (0.75, 0.75, 0.75))
if a.cloudview:
    text("outer surface: the cloudview colour (condensate column above the ground, a recipe, not radiative transfer)", 30, 75, 14, (0.75, 0.75, 0.75))
text((f"lowest {h[-1]/1e3:.0f} km of the {h_top/1e3:.0f} km shell shown, " if a.zmax > 0 else f"shell ({h_top/1e3:.0f} km) ") + f"exaggerated {a.exag:g}x in height (true radius from the layer heights).  "
     + a.branch, 30, 25, 14, (0.75, 0.75, 0.75))


# labels with leaders, anchored on the face at 90 deg (the right-hand face from this camera), text over the dark interior
def lev_where(jj, cond):
    for ii in range(ni):
        if cond(ii, jj): return ii
    return ni - 1
kR = int(faces[1][0])
def jlat(la): return int(np.argmin(abs(lat_deg - la)))
labels = []
j1 = jlat(40); labels.append((a.cloud_name, P2[kR, j1, lev_where(j1, lambda i, j: Q[kR, j, i] > a.cloud)]))
if crit: j2 = jlat(15); labels.append(("647 K: below it water\ncannot be liquid (supercritical)", P2[kR, j2, lev_where(j2, lambda i, j: T[kR, j, i] < T_CRIT_C)]))
j3 = jlat(-25); labels.append(("overturning cells", P2[kR, j3, 8]))
j4 = jlat(-42); labels.append((f"ground: {a.ground_name}\n{glo:.0f} - {ghi:.0f} C", P2[kR, j4, 0]))
# camera: look into the wedge from above its centre
mid = math.radians(0.5 * (w0 + w1)); el = math.radians(32.0); d = 6.9
cam = ren.GetActiveCamera(); cam.SetFocalPoint(0, 0, 0)
cam.SetPosition(d * math.cos(el) * math.cos(mid), d * math.cos(el) * math.sin(mid), d * math.sin(el))
cam.SetViewUp(0, 0, 1); cam.SetViewAngle(24)
light = vtk.vtkLight(); light.SetLightTypeToCameraLight(); light.SetPosition(0.6, 0.8, 1.0); light.SetIntensity(0.9)
ren.AddLight(light)

rw = vtk.vtkRenderWindow(); rw.SetOffScreenRendering(1); rw.AddRenderer(ren); rw.SetSize(W, H)
rw.SetMultiSamples(8); rw.Render()
# labels: text over the dark interior, leaders drawn in display coordinates to the projected anchor
pts2 = vtk.vtkPoints(); lines = vtk.vtkCellArray()
for txt, xyz in labels:
    ren.SetWorldPoint(*xyz, 1.0); ren.WorldToDisplay(); ax_, ay_, _ = ren.GetDisplayPoint()
    tx, ty = (ax_ - 150, ay_ + 14) if not txt.startswith("ground") else (ax_ - 60, ay_ + 190)
    t = vtk.vtkTextActor(); t.SetInput(txt); tp = t.GetTextProperty()
    tp.SetFontSize(19); tp.SetColor(1, 1, 1); tp.SetJustificationToRight(); tp.SetVerticalJustificationToBottom(); tp.ShadowOn()
    t.SetDisplayPosition(int(tx), int(ty)); ren.AddActor2D(t)
    a0 = pts2.InsertNextPoint(tx + 6, ty + 4, 0); a1 = pts2.InsertNextPoint(ax_, ay_, 0)
    ln = vtk.vtkLine(); ln.GetPointIds().SetId(0, a0); ln.GetPointIds().SetId(1, a1); lines.InsertNextCell(ln)
    dot = vtk.vtkRegularPolygonSource(); dot.SetCenter(ax_, ay_, 0); dot.SetRadius(4); dot.SetNumberOfSides(16)
    dm = vtk.vtkPolyDataMapper2D(); dm.SetInputConnection(dot.GetOutputPort()); da = vtk.vtkActor2D(); da.SetMapper(dm)
    da.GetProperty().SetColor(1, 1, 1); ren.AddActor2D(da)
lpd = vtk.vtkPolyData(); lpd.SetPoints(pts2); lpd.SetLines(lines)
lm = vtk.vtkPolyDataMapper2D(); lm.SetInputData(lpd); la = vtk.vtkActor2D(); la.SetMapper(lm)
la.GetProperty().SetColor(1, 1, 1); la.GetProperty().SetLineWidth(1.5); ren.AddActor2D(la)
rw.Render()
wi = vtk.vtkWindowToImageFilter(); wi.SetInput(rw); wi.Update()
pw = vtk.vtkPNGWriter(); pw.SetFileName(a.o); pw.SetInputConnection(wi.GetOutputPort()); pw.Write()
print("wrote", a.o, " T range", Tlo, Thi, " psi max", psimax, " lat", lat_deg[0], lat_deg[-1], " lon", lon_deg[0], lon_deg[-1])
