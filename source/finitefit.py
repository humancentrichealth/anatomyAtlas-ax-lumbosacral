# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Expanded finite tissue-face seating while retaining the midsagittal wedge."""
from math import cos,pi,sin
from apposition_trial import smooth
from attachments import CAPSULES, INTERIOR_PROFILE
from discs import DISC_PROFILE,disc_dimensions

UPPER_DISC=-.0810
LOWER_DISC=-.1040
UPPER_FACET=-.0718
LOWER_FACET=-.0920

def clip(level,point):
    x,y,z=point
    if level not in {"l5","sacrum"}:
        return point
    anterior=smooth((z+.011)/.008)
    if level=="l5":
        threshold=UPPER_FACET+anterior*(UPPER_DISC-UPPER_FACET)
        gate=smooth((z+.02374)/.0009)
        return x,y+gate*(max(y,threshold)-y),z
    threshold=LOWER_FACET+anterior*(LOWER_DISC-LOWER_FACET)
    anterior_edge=.0222-.0032*smooth((abs(x)-.0085)/.003)
    promontory_gate=smooth((anterior_edge-z)/.0022)
    return x,y+promontory_gate*(min(y,threshold)-y),z

PROFILE=((.10,0),(.24,0),(.39,0),(.54,0),(.68,0),(.81,0),(.90,0),(.952,0),
         (.983,.11),(.999,.29),(1.,.64),(.990,.84),(.96,1.),(.90,1.),(.81,1.),
         (.68,1.),(.54,1.),(.39,1.),(.24,1.),(.10,1.))

def disc(i,core=False):
    width,depth,centre=disc_dimensions(i)
    if i!=1:
        from discs import disc_profiles
        return disc_profiles(i,core)
    out=[]
    for r,u in (DISC_PROFILE if core else PROFILE):
        if core:
            r*=.55
            u=.24+.52*u
        ring=[]
        for j in range(64):
            a=-j*2*pi/64
            x=r*width*cos(a)*(.94+.045*sin(a)+.03*cos(3*a))
            z=centre+r*depth*sin(a)+.0014*r*max(0.,-sin(a))**5
            inner=smooth(1-abs(x)/.009)
            posterior=smooth((centre+.8*depth-z)/(1.8*depth))
            low=LOWER_DISC+.0030*posterior*inner
            high=UPPER_DISC-.0037*posterior*inner
            ring.append((x,low+u*(high-low),z))
        out.append(ring)
    return out

def capsule(sign):
    _,_,_,x,z,rx,rz=CAPSULES[1]
    rings=[]
    for u,r in INTERIOR_PROFILE:
        ring=[]
        for j in range(64):
            a=-j*2*pi/64
            ring.append((sign*x+rx*r*cos(a),LOWER_FACET+u*(UPPER_FACET-LOWER_FACET),
                         z+rz*r*sin(a)+.0003*r*cos(a)))
        rings.append(ring)
    return rings
