# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Read actual signed vertebral, sacral and foraminal corridor paths."""
from collections import deque
from itertools import product
from math import dist
import sys
from author import HERE, TARGETS, atlas
from assembly import PRIMARY,PREPARATION,APPOSITION,REGISTRATION
from named_sections import source

EDGES=((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))

def nearest_interior(field,anchor,radius):
    shape,step,sd,w,idx=field
    p=idx(anchor)
    candidates=[]
    for delta in product(range(-radius,radius+1),repeat=3):
        q=tuple(t+d for t,d in zip(p,delta))
        if not all(0<=v<n for v,n in zip(q,shape)):
            continue
        value=sd(q)
        if value>0:
            candidates.append((dist(anchor,w(q)),-value,q))
    if not candidates:
        raise ValueError(("missing positive native neighborhood",anchor,p,sd(p)))
    return min(candidates)[2]

def solve(field,origin,target,allow):
    shape,step,sd,w,idx=field
    sources={origin:None}
    pending=deque([origin])
    while pending:
        n=pending.popleft()
        if target(n,w(n)):
            path=[]
            while n is not None:
                path.append(n)
                n=sources[n]
            path.reverse()
            met=[w(q) for q in path]
            return dict(nodes=len(path),actualPathM=met,minimumNativeClearanceM=min(sd(q) for q in path),
                        lengthM=sum(dist(a,b) for a,b in zip(met,met[1:])),searchedNodes=len(sources))
        for d in EDGES:
            q=tuple(a+b for a,b in zip(n,d))
            if q not in sources and all(0<=v<end for v,end in zip(q,shape)) and allow(w(q)) and sd(q)>0:
                sources[q]=n
                pending.append(q)
    raise ValueError(("restricted route has no target",origin,w(origin),len(sources)))

def axial(probe=False):
    f=(HERE/"native-r4-primary/export"/PRIMARY.name if probe else PRIMARY).with_suffix(".sdfb")
    grid=atlas.decode_field(f)
    refs={"l4":(0.,-.034,-.010),"l5":(0.,-.068,-.010),
          "s1-cranial-ostium":(0.,-.105,-.014),"sacral-canal":(0.,-.129,-.018)}
    if REGISTRATION:
        from separablefit import landmark
        refs={k:landmark(p) for k,p in refs.items()}
    _,_,sd,w,idx=grid
    anchors={k:nearest_interior(grid,p,2) for k,p in refs.items()}
    summary={name:dict(requestedM=refs[name],residentM=w(q),signedM=sd(q)) for name,q in anchors.items()}
    links={}
    for a,b in zip(anchors,list(anchors)[1:]):
        q=anchors[b]
        ya,yb=sorted((w(anchors[a])[1],w(q)[1]))
        links[a+"-to-"+b]=solve(grid,anchors[a],lambda key,p:key==q,
            lambda p:abs(p[0])<=.0048 and -.027<=p[2]<=-.003 and ya-.005<=p[1]<=yb+.005)
    label="axial-signed-route-initial" if probe else "axial-signed-route"
    atlas.save(HERE/(label+("-"+PREPARATION if APPOSITION else "")+".json"),
        dict(iri=TARGETS["canal"],nativeWholeField=atlas.pin(f),nativeAnchors=summary,actualCorridorPaths=links,
             scope="Close sagittal bounds retain the dorsal central column and adjacent-level continuation. The cropped ends are open."))
    print(summary,{k:v["minimumNativeClearanceM"] for k,v in links.items()},flush=True)

def foraminal(kind="fit-pair"):
    field=HERE/("native-"+kind)/"export/pair.sdfb"
    grid=atlas.decode_field(field)
    _,_,sd,w,idx=grid
    cases={}
    for side,sign in (("left",1),("right",-1)):
        found=[]
        for y,z in product((-.079,-.083,-.087,-.090,-.094),(-.005,-.008,-.010,-.012,-.014)):
            requested=(sign*.0105,y,z)
            if kind.startswith("separablefit"):
                from separablefit import landmark
                requested=landmark(requested)
            anchor=idx(requested)
            if sd(anchor)<=0:
                continue
            for endpoint in (.035,.031,.028):
                try:
                    result=solve(grid,anchor,lambda key,p:sign*p[0]>=endpoint,
                        lambda p:.007<=sign*p[0] and -.0985<=p[1]<=-.073 and -.0155<=p[2]<=.0015)
                except ValueError:
                    continue
                found.append(dict(startY=y,startZ=z,requestedM=requested,endThresholdX=endpoint,**result))
                break
        if not found:
            raise ValueError(f"No restricted actual {side} interlevel signed route")
        cases[side]=max(found,key=lambda o:(o["endThresholdX"],o["minimumNativeClearanceM"],-o["lengthM"]))
    atlas.save(HERE/("bilateral-l5-s1-signed-ostial-routes-"+kind+".json"),
        dict(iri=TARGETS["exit"],regionalSignedField=atlas.pin(field),regionalNativeSource=atlas.pin(field.with_name("pair-section-source.10d")),
             sides=cases,scope="Signed six-neighbor route constrained to the actual interpedicular lower lumbar Y/Z band. Open-ended passage."))
    print({k:(v["requestedM"],v["actualPathM"][-1],v["minimumNativeClearanceM"]) for k,v in cases.items()},flush=True)

if __name__=="__main__":
    if sys.argv[1]=="foramen":
        foraminal(sys.argv[2] if len(sys.argv)>2 else "fit-pair")
    else:
        axial(sys.argv[1]=="probe")
