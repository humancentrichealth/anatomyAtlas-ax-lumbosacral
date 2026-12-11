# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Measure exact gaps among the four registered foraminal boundary tissues."""
from math import hypot
from author import HERE,atlas
from foramen_union import helper,parts
import os
from author import PRODUCTION

def closest(p,a,b):
    u,v=b[0]-a[0],b[1]-a[1]
    r=max(0,min(1,((p[0]-a[0])*u+(p[1]-a[1])*v)/(u*u+v*v))) if u or v else 0.
    q=a[0]+r*u,a[1]+r*v
    return hypot(p[0]-q[0],p[1]-q[1]),p,q

def between(A,B):
    def compare(a,b):
        return (closest(p,q,r) for poly in a for p in poly for op in b for q,r in zip(op,op[1:]+op[:1]))
    return min(*[min(compare(A,B),default=(float("inf"),None,None)),min(compare(B,A),default=(float("inf"),None,None))])

def main():
    os.chdir(PRODUCTION.parent)
    tool=helper()
    path=HERE/"native-fit-pair-gross/export/pair-reference.10d"
    components=parts(path)
    evidence=[]
    for side,sign in (("right",-1),("left",1)):
        for x in (.013,.015,.017,.019,.021,.023):
            plane=(sign,0.,0.,-x)
            loops={name:[r["points"] for r in tool["section_contours"](mesh,plane,retain_points=True)] for name,mesh in components.items()}
            differences={}
            for a,b in (("l5","l5-s1-disc"),("sacrum","l5-s1-disc"),("l5",side+"-capsule"),("sacrum",side+"-capsule")):
                d,p,q=between(loops[a],loops[b])
                if p is not None:
                    differences[a+"/"+b]=dict(minimumProjectedClearanceM=d,closestInPlaneYZMetres=[p,q])
            evidence.append(dict(side=side,coordinateXM=x*sign,plane=plane,minimumExactSectionBoundaries=differences))
    atlas.save(HERE/"exact-fit-foraminal-missing-boundaries.json",dict(nativeFitPair=atlas.pin(path),portalBoundaryGaps=evidence,
       interpretation="Measured shortest distances across the paired osseous, disc and posterior capsular contacts. Geometry that separates here cannot define a bounded transverse aperture merely by local signed-grid alias."))
    for p in evidence:
        print(p["side"],p["coordinateXM"],{k:round(v["minimumProjectedClearanceM"]*1e3,3) for k,v in p["minimumExactSectionBoundaries"].items()},flush=True)

if __name__=="__main__":
    main()
