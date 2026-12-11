# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Compare effective positive caps with the exact physical interlevel boundary union."""
from collections import Counter,deque
from itertools import product
from math import cos,radians,sin
from pathlib import Path
import sys
from author import HERE,atlas
from proofs import POSITIVE
from sections import descriptors

KEYS=("l5","sacrum","l5-s1-disc","right-capsule","left-capsule")
COUNTS=(3200,21248,2048,1248,1248)

def helper():
    script=POSITIVE.read_text(encoding="utf-8-sig").split("source=Path(sys.argv[1])")[0]
    env={}
    exec(compile(script,str(POSITIVE),"exec"),env)
    return env

def parts(path):
    positions,faces=atlas.decode_geometry(path)
    output={}
    cursor=0
    expected=(*COUNTS[:3],1664,1664) if "seated-pair" in str(path) else COUNTS
    if "flatfit" in str(path):
        expected=(*COUNTS[:2],1920,1664,1664)
    if "finitefit" in str(path) or "narrowfit" in str(path) or "balancedfit" in str(path) or "separablefit" in str(path):
        expected=(*COUNTS[:2],2560,1664,1664)
    if "balancedfit2" in str(path) or "balancedfit3" in str(path) or "separablefit2" in str(path) or "separablefit3" in str(path):
        q=3 if "fit3" in str(path) else 2
        expected=(3200*q*q,21248*q*q,19*128*q*q+128*q,12*128*q*q+128*q,12*128*q*q+128*q)
    names=KEYS
    if "insertion-pair" in str(path):
        expected=(*expected,*([864]*8))
        names=(*KEYS,*(side+"-"+label for side in ("right","left") for label in (
            "upper-annular-attachment","lower-annular-attachment","upper-capsular-insertion","lower-capsular-insertion")))
    for name,n in zip(names,expected):
        output[name]=positions,faces[cursor:cursor+n]
        cursor+=n
    if cursor!=len(faces):
        raise RuntimeError("Unexpected native index ranges for bilateral interlevel preparation")
    return output

def cross_section(polygons,y):
    edges=[]
    for poly in polygons:
        for (a,b),(c,d) in zip(poly,poly[1:]+poly[:1]):
            if (a>y)!=(c>y):
                edges.append(b+(y-a)*(d-b)/(c-a))
    return sorted(edges)

def analyze(meshes,plane,tool,pitch=.00011):
    fibre={name:[c["points"] for c in tool["section_contours"](mesh,plane,retain_points=True)] for name,mesh in meshes.items()}
    cy,cz=-.085,-.008
    ny,nz=round(.020/pitch),round(.018/pitch)
    occupied={}
    for i in range(-ny,ny+1):
        y=cy+i*pitch
        rings={key:cross_section(polys,y) for key,polys in fibre.items()}
        for j in range(-nz,nz+1):
            z=cz+j*pitch
            tags=tuple(k for k,events in rings.items() if sum(n>z for n in events)%2)
            if tags:
                occupied[i,j]=tags
    interior=min((q for q in product(range(-6,7),repeat=2) if q not in occupied),key=lambda q:q[0]**2+q[1]**2,default=None)
    if interior is None:
        return None
    seen={interior}
    pending=deque(seen)
    supports=Counter()
    while pending:
        i,j=pending.popleft()
        for k in ((i+1,j),(i-1,j),(i,j+1),(i,j-1)):
            if abs(k[0])>=ny or abs(k[1])>=nz:
                return None
            if k in seen:
                continue
            if k in occupied:
                supports.update(occupied[k])
            else:
                seen.add(k)
                pending.append(k)
    projected=((min(i for i,j in seen)*pitch+cy,max(i for i,j in seen)*pitch+cy),
               (min(j for i,j in seen)*pitch+cz,max(j for i,j in seen)*pitch+cz))
    return dict(actualAreaMm2=len(seen)*pitch*pitch*1e6/abs(plane[0]),projectedBoundsYZMetres=projected,
        superoinferiorHeightMm=(projected[0][1]-projected[0][0])*1000,
        anteroposteriorWidthMm=(projected[1][1]-projected[1][0])*1000,
        nativeProjectedBorderLengthMm={k:v*pitch*1000 for k,v in supports.items()},
        gridPitchM=pitch,plane=plane,realProjectedCells=seen,projectionCenterYZMetres=(cy,cz))

def search(mode):
    path=HERE/("native-"+mode+"-pair-gross/export/pair-reference.10d")
    regions=parts(path)
    tool=helper()
    results=[]
    for sign in (-1,1):
        for x in (.012,.014,.016,.018,.020,.022,.024):
            for angle in (0,-16,16):
                a=sign*cos(radians(angle))
                c=sin(radians(angle))
                p=(a,0.,c,-(a*sign*x-c*.008))
                r=analyze(regions,p,tool)
                if r:
                    r.pop("realProjectedCells")
                    side="right" if sign<0 else "left"
                    results.append(dict(side=side,fromX=x,rotationDeg=angle,**r))
                    print(results[-1],flush=True)
    atlas.save(HERE/(mode+"-real-foraminal-boundary-sweep.json"),
        dict(nativePair=atlas.pin(path),testBoundsYZM=[[-.105,-.026],[-.065,.010]],physicallyBoundedResults=results,
             interpretation="Positive air must stay in the central interpedicular neighborhood. Distinct negative part contours contribute measured support independently."))
    print(len(results),flush=True)

if __name__=="__main__":
    search(sys.argv[1])
