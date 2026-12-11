# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Exact coplanar contacts using separated anterior and dorsal cortical support pads."""
from math import cos,pi,sin
from apposition_trial import smooth
from attachments import CAPSULES, INTERIOR_PROFILE
from discs import DISC_PROFILE,disc_dimensions

UPPER_DISC=-.0822
LOWER_DISC=-.1034
UPPER_FACET=-.0718
LOWER_FACET=-.0880

def clip(level,point,gate=.02374):
    x,y,z=point
    if level not in {"l5","sacrum"}:
        return point
    anterior=smooth((z+.011)/.008)
    upper=UPPER_FACET+anterior*(UPPER_DISC-UPPER_FACET)
    lower=LOWER_FACET+anterior*(LOWER_DISC-LOWER_FACET)
    # A monotone clamp gives exact half-space separation throughout each pad.
    if level=="l5":
        posterior_gate=smooth((z+gate)/.0009)
        return x,y+posterior_gate*(max(y,upper)-y),z
    return x,min(y,lower),z

def disc(i,core=False):
    width,depth,centre=disc_dimensions(i)
    if i!=1:
        from discs import disc_profiles
        return disc_profiles(i,core)
    profile=[(r,u) for r,u in DISC_PROFILE if u not in (.015,.98)]
    profile[3]=(.900,0.)
    profile[-4]=(.904,1.)
    if core:
        profile=DISC_PROFILE
    out=[]
    for r,u in profile:
        if core:
            r*=.55
            u=.24+.52*u
        ring=[]
        for j in range(64):
            a=-j*2*pi/64
            x=r*width*cos(a)*(.94+.045*sin(a)+.03*cos(3*a))
            z=centre+r*depth*sin(a)+.0014*r*max(0.,-sin(a))**5
            # The midsagittal wedge opens anteriorly. Bilateral lateral seats
            # contact the load-bearing cortex at the native quantized planes.
            centre_strip=smooth(1-abs(x)/.0135)
            posterior=smooth((centre+.8*depth-z)/(1.8*depth))
            low=LOWER_DISC+.0024*posterior*centre_strip
            high=UPPER_DISC-.0028*posterior*centre_strip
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
