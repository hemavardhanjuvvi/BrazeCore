"""Meshes the tanks, hose barbs, plugs and rails of step/USH-400.STEP into demo/parts.json.

Needs: pip install cadquery-ocp numpy ruff
"""

import base64
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from OCP.BRep import BRep_Tool
from OCP.BRepGProp import BRepGProp
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.collections import Sequence_TDF_Label as TDF_LabelSequence
from OCP.GProp import GProp_GProps
from OCP.STEPCAFControl import STEPCAFControl_Reader
from OCP.TCollection import TCollection_ExtendedString
from OCP.TDataStd import TDataStd_Name
from OCP.TDF import TDF_Label
from OCP.TDocStd import TDocStd_Document
from OCP.TopAbs import TopAbs_FACE, TopAbs_REVERSED
from OCP.TopExp import TopExp_Explorer
from OCP.TopLoc import TopLoc_Location
from OCP.TopoDS import TopoDS
from OCP.XCAFDoc import XCAFDoc_DocumentTool, XCAFDoc_ShapeTool

ROOT = Path(__file__).parent.parent
doc = TDocStd_Document(TCollection_ExtendedString("d"))
r = STEPCAFControl_Reader()
r.SetNameMode(True)
r.ReadFile(str(ROOT / "step/USH-400.STEP"))
r.Transfer(doc)
st = XCAFDoc_DocumentTool.ShapeTool_s(doc.Main())


def name(l):
    n = TDataStd_Name()
    return n.Get().ToExtString() if l.FindAttribute(TDataStd_Name.GetID_s(), n) else "?"


out = []


def walk(l, loc, path):
    if XCAFDoc_ShapeTool.IsReference_s(l):
        ref = TDF_Label()
        XCAFDoc_ShapeTool.GetReferredShape_s(l, ref)
        nl = loc.Multiplied(XCAFDoc_ShapeTool.GetLocation_s(l))
        return walk(ref, nl, path + "/" + name(ref))
    if XCAFDoc_ShapeTool.IsAssembly_s(l):
        c = TDF_LabelSequence()
        XCAFDoc_ShapeTool.GetComponents_s(l, c)
        for i in range(1, c.Length() + 1):
            walk(c.Value(i), loc, path)
        return
    out.append((path.split("/")[-1], path, XCAFDoc_ShapeTool.GetShape_s(l).Located(loc)))


f = TDF_LabelSequence()
st.GetFreeShapes(f)
for i in range(1, f.Length() + 1):
    walk(f.Value(i), TopLoc_Location(), name(f.Value(i)))


def mesh(shape, tol=0.12, ang=0.3):
    BRepMesh_IncrementalMesh(shape, tol, False, ang, False)
    P, N, F = [], [], []
    base = 0
    ex = TopExp_Explorer(shape, TopAbs_FACE)
    while ex.More():
        f = TopoDS.Face(ex.Current())
        loc = TopLoc_Location()
        t = BRep_Tool.Triangulation_s(f, loc)
        tr = loc.Transformation()
        p = np.array([[(q := t.Node(i).Transformed(tr)).X(), q.Y(), q.Z()] for i in range(1, t.NbNodes() + 1)])
        k = np.array([[t.Triangle(i).Value(j) - 1 for j in (1, 2, 3)] for i in range(1, t.NbTriangles() + 1)])
        if f.Orientation() == TopAbs_REVERSED:
            k = k[:, ::-1]
        c = np.cross(p[k[:, 1]] - p[k[:, 0]], p[k[:, 2]] - p[k[:, 0]])
        n = np.zeros_like(p)
        for j in range(3):
            np.add.at(n, k[:, j], c)
        # nodes on a seam or shared inside a face are welded so that round faces shade smoothly
        key = defaultdict(list)
        for i, v in enumerate(np.round(p, 4)):
            key[tuple(v)].append(i)
        for g in key.values():
            if len(g) > 1:
                n[g] = n[g].sum(0)
        n /= np.linalg.norm(n, axis=1, keepdims=True) + 1e-30
        P.append(p)
        N.append(n)
        F.append(k + base)
        base += len(p)
        ex.Next()
    return np.vstack(P), np.vstack(N), np.vstack(F)


def edges(P, F, deg=28):
    ids = {}
    w = np.array([ids.setdefault(tuple(v), len(ids)) for v in np.round(P, 3)])
    c = np.cross(P[F[:, 1]] - P[F[:, 0]], P[F[:, 2]] - P[F[:, 0]])
    l = np.linalg.norm(c, axis=1)
    e = defaultdict(list)
    rep = {}
    for t in np.where(l > 1e-9)[0]:
        for a, b in ((0, 1), (1, 2), (2, 0)):
            i, j = F[t, a], F[t, b]
            k = tuple(sorted((w[i], w[j])))
            e[k].append(c[t] / l[t])
            rep[k] = (i, j)
    return np.array([rep[k] for k, n in e.items() if len(n) == 1 or min(float(n[0] @ m) for m in n[1:]) < np.cos(np.radians(deg))])


if __name__ == "__main__":
    res = {}
    seen = {}
    for n, p, s in out:
        if n in ("USH-107", "USH-108", "USH-109", "USH-110"):
            P, N, F = mesh(s)
            E = edges(P, F)
            seen.setdefault(n, []).append((P, N, F, E))
            g = GProp_GProps()
            BRepGProp.VolumeProperties_s(s, g)
            v = np.einsum("ij,ij->", P[F[:, 0]], np.cross(P[F[:, 1]], P[F[:, 2]])) / 6
            print(n, len(P), len(F), len(E), P.min(0).round(2), P.max(0).round(2), "volume cad %.0f mesh %.0f" % (g.Mass(), v))
    pos = []
    nor = []
    tri = []
    lin = []
    parts = []
    b = 0
    for n in seen:
        for P, N, F, E in seen[n]:
            parts.append(dict(name=n, tri=[sum(map(len, tri)) * 3, len(F) * 3], line=[sum(map(len, lin)) * 2, len(E) * 2], vert=[b, len(P)]))
            pos.append(P)
            nor.append(N)
            tri.append(F + b)
            lin.append(E + b)
            b += len(P)
    pos = np.vstack(pos)
    nor = np.vstack(nor)
    tri = np.vstack(tri)
    lin = np.vstack(lin)
    raw = (np.round(pos * 100).astype("<i2").tobytes(), np.round(nor * 127).astype("i1").tobytes(), tri.astype("<u2").tobytes(), lin.astype("<u2").tobytes())
    print([len(r) for r in raw], b)
    json.dump(
        dict(source="step/USH-400.STEP", units="mm / 100", parts=parts, **{k: base64.b64encode(r).decode() for k, r in zip(("pos", "nor", "tri", "line"), raw)}),
        open(ROOT / "demo/parts.json", "w"),
        separators=(",", ":"),
    )
