# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Experimental finite L5/S1 host contact patches within native articular footprints."""
from functools import lru_cache
from math import hypot
from attachments import capsule, CAPSULES, SIDES
from discs import projection, disc_dimensions, disc_height

def smooth(x):
    t=min(1,max(0,x))
    return t*t*(3-2*t)

@lru_cache(maxsize=None)
def contacts():
    _,_,_,x,z,rx,rz=CAPSULES[1]
    out=[]
    for side,sign in SIDES:
        rings=capsule(1,sign)
        lo,hi=rings[0][0][1],rings[-1][0][1]
        out.append((side,sign,x,z,rx,rz,lo,hi))
    return out

@lru_cache(maxsize=1)
def endplate_reference():
    _,depth,centre=disc_dimensions(1)
    core=disc_height(1,0,centre)
    posterior=disc_height(1,0,centre-.55*depth)
    anterior=disc_height(1,0,centre+.55*depth)
    slope=[(b-a)/(1.10*depth) for a,b in zip(posterior,anterior)]
    return centre,core,slope

def apposed_disc_height(x,z):
    centre,anchors,slopes=endplate_reference()
    return tuple(y+k*(z-centre) for y,k in zip(anchors,slopes))

def patch_spinal_vertex(level,point):
    x,y,z=point
    if level not in {"l5","sacrum"}:
        return point
    for _,sgn,cx,cz,rx,rz,lo,hi in contacts():
        t=hypot((x-sgn*cx)/rx,(z-cz)/rz)
        if t>=2.0:
            continue
        spatial=smooth((2.0-t)/.72)
        q=projection(level)(x,z)
        if len(q)<2:
            continue
        if level=="l5":
            axial=smooth((q[0]+.008-y)/.0078)
            target=hi
        else:
            axial=smooth((y-q[-1]+.010)/.0098)
            target=lo
        return x,y+spatial*axial*(target-y),z
    cx,cz=0.,disc_dimensions(1)[2]
    t=hypot((x-cx)/.0208,(z-cz)/.0100)
    if t<1.45:
        q=projection(level)(x,z)
        if len(q)>=2:
            lo,hi=apposed_disc_height(x,z)
            spatial=smooth((1.45-t)/.42)
            if level=="l5":
                axial=smooth((q[0]+.007-y)/.0068)
                target=hi
            else:
                axial=smooth((y-q[-1]+.008)/.0078)
                target=lo
            return x,y+spatial*axial*(target-y),z
    return point
