# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Finite monotone endplate and facet apposition trial."""
from functools import lru_cache
from math import cos,hypot,pi,sin
from apposition_trial import endplate_reference,smooth
from attachments import CAPSULES, INTERIOR_PROFILE, SIDES
from discs import DISC_PROFILE, disc_dimensions, projection

@lru_cache(maxsize=2)
def caps_endpoints(sign):
    _,_,_,x,z,rx,rz=CAPSULES[1]
    upper=projection("l5")(sign*x,z)[0]+.003
    lower=projection("sacrum")(sign*x,z)[-1]-.004
    return lower,upper

def disc_seat(x,z):
    cz,anchors,slopes=endplate_reference()
    return anchors[0]+slopes[0]*(z-cz)-.0020,anchors[1]+slopes[1]*(z-cz)+.0023

def shape(level,point):
    x,y,z=point
    if level not in {"l5","sacrum"}:
        return point
    superior=level=="l5"
    for _,sign in SIDES:
        _,_,_,cx,cz,rx,rz=CAPSULES[1]
        t=hypot((x-sign*cx)/rx,(z-cz)/rz)
        if t<2.2:
            lower,upper=caps_endpoints(sign)
            clipped=max(y,upper) if superior else min(y,lower)
            return x,y+smooth((2.2-t)/.82)*(clipped-y),z
    width,depth,cz=disc_dimensions(1)
    t=hypot(x/width,(z-cz)/depth)
    if t<1.72:
        lower,upper=disc_seat(x,z)
        clipped=max(y,upper) if superior else min(y,lower)
        return x,y+smooth((1.72-t)/.51)*(clipped-y),z
    return point

def shaped_capsule(sign):
    _,_,_,x,z,rx,rz=CAPSULES[1]
    lower,upper=caps_endpoints(sign)
    profile=[(u,max(r,.96) if u in {0.,1.} and r>.85 else r) for u,r in INTERIOR_PROFILE]
    return [[(sign*x+r*rx*cos(-j*2*pi/64),lower+u*(upper-lower),
             z+r*rz*sin(-j*2*pi/64)+.0003*r*cos(-j*2*pi/64))
            for j in range(64)] for u,r in profile]

def shaped_disc(i):
    assert i==1
    width,depth,centre=disc_dimensions(i)
    profile=[(max(r,.964),u) if ((.81<r<.98) and (u<.02 or u>.97)) else (r,u) for r,u in DISC_PROFILE]
    profile=[(r,0. if u<=.016 else 1. if u>=.98 else u) for r,u in profile]
    rings=[]
    for r,u in profile:
        ring=[]
        for j in range(64):
            a=-j*2*pi/64
            x=r*width*cos(a)*(.94+.045*sin(a)+.03*cos(3*a))
            z=centre+r*depth*sin(a)+.0014*r*max(0.,-sin(a))**5
            low,high=disc_seat(x,z)
            ring.append((x,low+u*(high-low),z))
        rings.append(ring)
    return rings
