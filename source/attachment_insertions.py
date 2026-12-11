# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Measured peripheral endplate and capsular insertion layers for the existing native surfaces."""
from collections import defaultdict
from functools import lru_cache
from math import floor
from author import HERE,atlas
from foramen_union import parts

FIT=HERE/"native-fit-pair-gross/export/pair-reference.10d"
X0=.01690
HALF_SPAN=.00068
LAYERS=(
    ("upper_annular_entheseal_cartilage","l5-s1-disc","l5",.0098,.00078),
    ("lower_annular_entheseal_cartilage","sacrum","l5-s1-disc",.0098,.00078),
    ("upper_capsular_insertion",None,"l5",-.0191,.00052),
    ("lower_capsular_insertion","sacrum",None,-.0188,.00063),
)
GAP=.000004

@lru_cache(maxsize=1)
def references():
    return parts(FIT)

@lru_cache(maxsize=None)
def exact_y_reference(key):
    points,faces=references()[key]
    bins=defaultdict(list)
    bin_width=.001
    for f in faces:
        p,q,r=[points[i] for i in f]
        u=[b-a for a,b in zip(p,q)]
        v=[b-a for a,b in zip(p,r)]
        d=u[0]*v[2]-u[2]*v[0]
        if abs(d)<1e-15:
            continue
        for i in range(floor(min(p[0],q[0],r[0])/bin_width),floor(max(p[0],q[0],r[0])/bin_width)+1):
            for j in range(floor(min(p[2],q[2],r[2])/bin_width),floor(max(p[2],q[2],r[2])/bin_width)+1):
                bins[i,j].append((p,u,v,d))
    def passes(x,z):
        result=[]
        for p,u,v,d in bins[floor(x/bin_width),floor(z/bin_width)]:
            xx=x-p[0]
            zz=z-p[2]
            s=(xx*v[2]-zz*v[0])/d
            t=(u[0]*zz-u[2]*xx)/d
            if min(s,t)>=-1e-9 and s+t<=1+1e-9:
                result.append(p[1]+s*u[1]+t*v[1])
        return sorted(result)
    return passes

def layer(i,side,sign):
    name,low,high,zc,rad=LAYERS[i]
    low=low or side+"-capsule"
    high=high or side+"-capsule"
    a,b=exact_y_reference(low),exact_y_reference(high)
    rings=[]
    for station in range(9):
        u=-1.+2*station/8
        x=sign*(X0+u*HALF_SPAN)
        shrink=1.-.28*abs(u)**5
        ls,hs=[],[]
        for j in range(24):
            z=zc+rad*shrink*(-1.+2*j/23)
            lo,hi=a(x,z),b(x,z)
            if len(lo)<2 or len(hi)<2 or hi[0]-lo[-1] <= 2*GAP:
                raise ValueError((side,name,x,z,lo,hi))
            ls.append((x,lo[-1]+GAP,z))
            hs.append((x,hi[0]-GAP,z))
        ring=ls+list(reversed(hs))
        rings.append(ring if sign>0 else ring[::-1])
    return rings

def add_insertion_tissue(rows):
    added=[]
    for side,sign in (("right",-1),("left",1)):
        for i,(name,*_) in enumerate(LAYERS):
            key=side+"_"+name
            atlas.loft(rows,key,layer(i,side,sign))
            added.append(key)
    return added

if __name__=="__main__":
    for side,sign in (("right",-1),("left",1)):
        for i,(name,*_) in enumerate(LAYERS):
            try:
                print(side,name,len(layer(i,side,sign)))
            except ValueError as ex:
                print(ex)
