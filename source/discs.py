# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Fit soft tissue to ray-measured vertebral and pelvic cortex in metres."""
from collections import defaultdict
from functools import lru_cache
from math import atan2, cos, degrees, floor, pi, sin, sqrt
import os
from author import ASSET, HERE, TARGETS, atlas

BONES = HERE/"native-d-osseous/export"
DISC_LEVELS = (("l4","l5"),("l5","sacrum"))

@lru_cache(maxsize=None)
def projection(key, axis=1):
    path=BONES/(key+".10d")
    positions,faces=atlas.decode_geometry(path)
    j,k=[i for i in range(3) if i!=axis]
    pitch=.002
    spans=defaultdict(list)
    for face in faces:
        a,b,c=[positions[i] for i in face]
        u=tuple(y-x for x,y in zip(a,b))
        v=tuple(y-x for x,y in zip(a,c))
        det=u[j]*v[k]-u[k]*v[j]
        if abs(det)<1e-15:
            continue
        for m in range(floor(min(a[j],b[j],c[j])/pitch),floor(max(a[j],b[j],c[j])/pitch)+1):
            for n in range(floor(min(a[k],b[k],c[k])/pitch),floor(max(a[k],b[k],c[k])/pitch)+1):
                spans[m,n].append((a,u,v,det))
    def ray(x,z):
        found=[]
        for a,u,v,d in spans[floor(x/pitch),floor(z/pitch)]:
            xx,zz=x-a[j],z-a[k]
            s,t=(xx*v[k]-zz*v[j])/d,(u[j]*zz-u[k]*xx)/d
            if min(s,t)>=-1e-8 and s+t<=1+1e-8:
                found.append(a[axis]+s*u[axis]+t*v[axis])
        uniques=[]
        for q in sorted(found):
            if not uniques or q-uniques[-1]>1e-7:
                uniques.append(q)
        return uniques
    return ray

DISC_PROFILE=((.10,0),(.25,0),(.45,.002),(.66,.006),(.80,.016),(.91,.06),
              (.99,.18),(1.,.35),(1.,.66),(.99,.82),(.93,.94),(.85,.98),
              (.68,.994),(.47,1),(.26,1),(.10,1))

def disc_height(i,x,z):
    superior,inferior=DISC_LEVELS[i]
    sup,inf=projection(superior)(x,z),projection(inferior)(x,z)
    if len(sup)<2 or len(inf)<2:
        raise ValueError(("missing cortical disc fitting ray",i,x,z,sup,inf))
    lo,hi=inf[-1],sup[0]
    if hi-lo<.0012:
        raise ValueError(("insufficient interbody interval",i,x,z,lo,hi))
    return lo+.00036,hi-.00036

def disc_dimensions(i):
    return ((.0201,.0097,.0112),(.0203,.0092,.0089))[i]

def disc_profiles(i, core=False, height=disc_height):
    width,depth,centre=disc_dimensions(i)
    rings=[]
    for radius,frac in DISC_PROFILE:
        if core:
            radius*=.55
            frac=.24+.52*frac
        ring=[]
        for j in range(64):
            a=-j*2*pi/64
            x=radius*width*cos(a)*(.94+.045*sin(a)+.03*cos(3*a))
            z=centre+radius*depth*sin(a)+.0014*radius*max(0.,-sin(a))**5
            lo,hi=height(i,x,z)
            ring.append((x,lo+(hi-lo)*frac,z))
        rings.append(ring)
    return rings

def metrics():
    def incline(i,end):
        width,depth,z=disc_dimensions(i)
        za,zb=z-.55*depth,z+.55*depth
        y1,y2=disc_height(i,0,za)[end],disc_height(i,0,zb)[end]
        return degrees(atan2(y2-y1,zb-za))
    result={}
    for i,key in enumerate(("l4-l5","l5-s1")):
        a,b=incline(i,0),incline(i,1)
        result[key]={"inferiorEndplateInclinationDeg":a,"superiorEndplateInclinationDeg":b,
                     "discWedgeAngleDeg":abs(a-b),
                     "apDiameterM":2*disc_dimensions(i)[1],"centreIntervalYMetres":disc_height(i,0,disc_dimensions(i)[2])}
    print(result,flush=True)
    return result

def discs(rows, indices=(0,1), height=disc_height):
    for i in indices:
        atlas.loft(rows,"disc_"+str(i),disc_profiles(i,height=height))
    return ["disc_"+str(i) for i in indices]

def disc_stage(i,state):
    section=("l4-l5","l5-s1")[i]
    rows=atlas.HEADER.copy()
    preparation=os.environ.get("W79_PREPARATION","fit")
    flat=i==1 and preparation in {"flatfit3","finitefit3","separablefit"}
    if flat:
        from assembly import authored_joint
        authored=lambda core=False:authored_joint().disc(i,core)
    else:
        authored=lambda core=False:disc_profiles(i,core)
    if preparation=="separablefit":
        from assembly import register_chart
        raw=authored
        authored=lambda core=False:register_chart("disc",raw(core))
    if state=="core":
        core=atlas.loft(rows,"occupied_filling_core",authored(True))
        rows.append(atlas.invoke("core","manifold.compile_10d",
            '{mesh:'+core+',entity_iri:'+atlas.sq(ASSET+"#"+section+"-solid-nucleus-pulposus")+'}'))
        exports={"filling-core.10d":"core"}
    else:
        mesh=atlas.loft(rows,"disc_"+str(i),authored())
        iri=atlas.NEUTRAL
        if state=="enucleation":
            removed=atlas.loft(rows,"removed_filling_boundary",authored(True),inside=True)
            mesh=atlas.combine(rows,"annular_dissection",[mesh,removed])
            iri=TARGETS["nucleus"] if i==1 else ASSET+"#l4-l5-nucleus-pulposus-teaching-dissection"
        exports=atlas.seal_mesh(rows,mesh,"disc",iri,48)
    atlas.execute_vibe(HERE/("native-"+section+"-"+state+("-"+preparation if flat or preparation=="separablefit" else "")),atlas.source(rows,exports),"disc.hmc")

if __name__=="__main__":
    import sys
    if sys.argv[1:]==["fit"]:
        metrics()
        print([len(disc_profiles(i)) for i in range(2)])
    else:
        disc_stage(int(sys.argv[1]),sys.argv[2])
