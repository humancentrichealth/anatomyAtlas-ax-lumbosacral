# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""More conservative articular seating with smaller radicular anteroposterior clearance."""
from math import cos,exp,pi,sin
from apposition_trial import smooth
from attachments import CAPSULES, INTERIOR_PROFILE
from discs import DISC_PROFILE,disc_dimensions
from finitefit import PROFILE

UPPER_DISC=-.0840
LOWER_DISC=-.0985
UPPER_FACET=-.0731
LOWER_FACET=-.0858

def clip(level,point):
    x,y,z=point
    if level not in {"l5","sacrum"}:
        return point
    anterior=smooth((z+.0099)/.0068)
    if level=="l5":
        threshold=UPPER_FACET+anterior*(UPPER_DISC-UPPER_FACET)
        gate=smooth((z+.02374)/.0009)
        return x,y+gate*(max(y,threshold)-y),z
    # The measured chart correction is confined to the cranial central S1
    # process/endplate block and leaves lateral iliac attachments unchanged.
    axial=exp(-((y+.100)/.0165)**2)
    lateral=smooth((.039-abs(x))/.014)
    depth=exp(-((z-.003)/.024)**4)
    h=y+.0070*axial*lateral*depth
    threshold=LOWER_FACET+anterior*(LOWER_DISC-LOWER_FACET)
    pad=smooth((.0214-z)/.0016)
    return x,h+pad*(min(h,threshold)-h),z

def disc(i,core=False):
    width,_,_=disc_dimensions(i)
    centre=.0079
    depth=.01065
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
            low=LOWER_DISC+.0024*posterior*inner
            high=UPPER_DISC-.0032*posterior*inner
            ring.append((x,low+u*(high-low),z))
        out.append(ring)
    return out

def capsule(sign):
    _,_,_,x,_,rx,rz=CAPSULES[1]
    z=-.01435
    rings=[]
    for u,r in INTERIOR_PROFILE:
        ring=[]
        for j in range(64):
            a=-j*2*pi/64
            ring.append((sign*x+rx*r*cos(a),LOWER_FACET+u*(UPPER_FACET-LOWER_FACET),
                         z+rz*r*sin(a)+.0003*r*cos(a)))
        rings.append(ring)
    return rings
