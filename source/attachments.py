# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Articular and ligament footprints fit to registered native cortex."""
from math import cos,pi,sin
from author import atlas
from discs import projection

SIDES=(("right",-1),("left",1))
CAPSULES=(
    ("l4_l5","l4","l5",.0152,-.0188,.0023,.0019),
    ("l5_s1","l5","sacrum",.0177,-.0187,.00260,.00285),
)
BANDS=(
    ("iliolumbar_superior","l5",(-.0648,-.0095),(-.093,.019),(.0011,.00125),(.0023,.0028)),
    ("iliolumbar_inferior","l5",(-.0690,-.0130),(-.106,.024),(.0010,.00135),(.0023,.0028)),
    ("sacroiliac_anterior","sacrum",(-.1135,.0092),(-.1135,.0092),(.0017,.00125),(.0020,.00135)),
    ("sacroiliac_interosseous","sacrum",(-.1115,.0032),(-.1115,.0032),(.0016,.00110),(.0018,.00120)),
)
END_CLEARANCE=.00040
INTERIOR_PROFILE=((0.,.15),(0.,.40),(0.,.72),(0.,.90),(.15,1.),(.31,1.),
                  (.5,.97),(.69,1.),(.84,1.),(1.,.90),(1.,.72),(1.,.40),(1.,.15))

def capsule(i,sign):
    _,upper,lower,x0,z0,rx,rz=CAPSULES[i]
    host=[]
    for j in range(64):
        a=j*2*pi/64
        for r in (0.,.25,.50,.75,1.02):
            x=sign*x0+r*rx*cos(a)
            z=z0+r*rz*sin(a)+.0003*r*cos(a)
            high,low=projection(upper)(x,z),projection(lower)(x,z)
            if len(high)<2 or len(low)<2:
                raise ValueError(("indeterminate capsule endplate",i,x,z))
            host.append((low[-1],high[0]))
    lo,hi=max(a for a,b in host)+END_CLEARANCE,min(b for a,b in host)-END_CLEARANCE
    if hi-lo<.001:
        raise ValueError(("insufficient finite capsule space",i,sign,lo,hi))
    rings=[]
    for u,r in INTERIOR_PROFILE:
        ring=[]
        for j in range(48):
            a=-2*pi*j/48
            x=sign*x0+r*rx*cos(a)
            z=z0+r*rz*sin(a)+.0003*r*cos(a)
            ring.append((x,(1-u)*lo+u*hi,z))
        rings.append(ring)
    return rings

def band(spec,side,sign):
    _,bone,a,b,r1,r2=spec
    receiver=side+"_ilium_context"
    host=[]
    for j in range(64):
        t=j*2*pi/64
        for r in (0.,.25,.50,.75,1.03):
            pa=(a[0]+r*r1[0]*cos(t),a[1]+r*r1[1]*sin(t))
            pb=(b[0]+r*r2[0]*cos(t),b[1]+r*r2[1]*sin(t))
            xa,xb=projection(bone,0)(*pa),projection(receiver,0)(*pb)
            if len(xa)<2 or len(xb)<2:
                raise ValueError(("indeterminate ligament insertion",spec[0],side,pa,pb))
            host.append((max(sign*v for v in xa),min(sign*v for v in xb)))
    start=max(x for x,y in host)+END_CLEARANCE
    end=min(y for x,y in host)-END_CLEARANCE
    if end-start<.001:
        raise ValueError(("invalid ligament length",spec[0],side,start,end))
    rings=[]
    for u,r in INTERIOR_PROFILE:
        ring=[]
        for j in range(48):
            theta=-sign*j*2*pi/48
            ay,az=a[0]+r*r1[0]*cos(theta),a[1]+r*r1[1]*sin(theta)
            by,bz=b[0]+r*r2[0]*cos(theta),b[1]+r*r2[1]*sin(theta)
            x=sign*((1-u)*start+u*end)
            y=(1-u)*ay+u*by+.0005*sin(pi*u)
            z=(1-u)*az+u*bz-.0005*sin(pi*u)
            ring.append((x,y,z))
        rings.append(ring)
    return [r[:1]+r[:0:-1] for r in rings]

def registered_soft_tissue(rows):
    parts=[]
    for side,sign in SIDES:
        for i,(key,*_) in enumerate(CAPSULES):
            name=side+"_zygapophyseal_capsule_"+key
            atlas.loft(rows,name,capsule(i,sign))
            parts.append(name)
        for spec in BANDS:
            name=side+"_"+spec[0]
            atlas.loft(rows,name,band(spec,side,sign))
            parts.append(name)
    return parts

if __name__=="__main__":
    for side,sign in SIDES:
        print(side)
        for i,cap in enumerate(CAPSULES):
            try:
                print(cap[0],len(capsule(i,sign)))
            except ValueError as ex:
                print(ex)
        for spec in BANDS:
            try:
                print(spec[0],len(band(spec,side,sign)))
            except ValueError as ex:
                print(ex)
