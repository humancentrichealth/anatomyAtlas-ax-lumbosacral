# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Evaluate named canal and foraminal windows on actual registered operands."""
import json
import sys
from pathlib import Path
from author import HERE, atlas
from sections import descriptors
from assembly import PREPARATION,APPOSITION,REGISTRATION

def get(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))

def source(which):
    name="native-"+which+"-canal"+("-"+PREPARATION if APPOSITION else "")
    return HERE/name/"export"/(which+"_canal-section-source.10d")

def diagnose(kind="canal"):
    tests=[]
    for part,ys in ((("l5",range(-77,-59,2)),("sacrum",range(-132,-101,3))) if kind=="canal" else ()):
        origin=source(part)
        geom=atlas.decode_geometry(origin)
        for ymm in ys:
            y=ymm*.001
            if REGISTRATION:
                from separablefit import longitudinal
                y=longitudinal(y)
            p=(0.,1.,0.,-y)
            loops=atlas.section_contours(geom,p)
            genuine=[c for c in loops if c["enclosedPositiveContour"] and c["boundsM"][0][0]<0<c["boundsM"][1][0]]
            if len(genuine)==1:
                tests.append((part+"-axial-"+str(abs(ymm)),origin,p))
        print(part,len(tests),flush=True)
    pair=HERE/("native-"+kind)/"export/pair-section-source.10d"
    if kind!="canal":
        for j,item in enumerate(get(HERE/"pair-exact-contour-search.json")["acceptedCandidatePlanes"]):
            tests.append(("localized-"+item["side"]+"-foramen-"+str(j),pair,item["plane"]))
    folder=("native-canal-and-foramen-cut-probes"+("-"+PREPARATION if APPOSITION else "")) if kind=="canal" else "native-cut-probes-"+kind
    descriptors(tests,folder)
    for key,operand,plane in tests:
        data=get(HERE/folder/"export/sections"/(key+".json"))
        print(key,plane,data["cut_wall_triangles"],data["lumen_triangles"],flush=True)

if __name__=="__main__":
    diagnose(sys.argv[1] if len(sys.argv)>1 else "canal")
