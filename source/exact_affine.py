# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Exact native piecewise-affine registration of interlevel cortical and soft tissue geometry."""
from math import inf
import os
from author import atlas

# Slabs meet continuously. Only the interlevel Y interval and anatomically
# relevant AP interval contract. The outer landmarks retain their envelope slopes.
JITTER=float(os.environ.get("W79_AFFINE_JITTER","0"))
DX=float(os.environ.get("W79_AFFINE_DX","0"))
DY=float(os.environ.get("W79_AFFINE_DY","0"))
DZ=float(os.environ.get("W79_AFFINE_DZ","0"))
Y_BREAKS=(-.107+JITTER,-.071-JITTER*.51)
Y_SCALES=(1.,.56,1.)
Z_BREAKS=(-.024+JITTER*.7,-.016-JITTER*.52,-.004+JITTER*.66,.012-JITTER*.79)
Z_SCALES=(1.,.27,.70,.23,1.)

def segments(breaks,scales):
    compressed=sum((b-a)*(1-s) for a,b,s in zip(breaks,breaks[1:],scales[1:]))
    offset=compressed/2
    results=[]
    for j,(a,b,s) in enumerate(zip((-inf,*breaks),(*breaks,inf),scales)):
        if j:
            ps,po=results[-1][2:]
            offset=(ps-s)*a+po
        results.append((a,b,s,offset))
    return results

Y=segments(Y_BREAKS,Y_SCALES)
Z=segments(Z_BREAKS,Z_SCALES)

def map_axis(v,segments):
    _,_,scale,shift=next(s for s in segments if s[0]<=v<=s[1])
    return scale*v+shift

def metre(p):
    x,y,z=p
    return x+DX,map_axis(y,Y)+DY,map_axis(z,Z)+DZ

def clip(rows,out,source,axis,pos,upper):
    o=[0.,0.,0.]
    o[axis]=pos
    n=[0.,0.,0.]
    n[axis]=1. if upper else -1.
    rows.append(atlas.invoke(out,"manifold.bisect_plane",
        '{mesh:'+source+',plane_origin:'+atlas.vibe_data(o)+',plane_normal:'+atlas.vibe_data(n)+
        ',clear_outer:true,clear_inner:false,fill_cap:false}'))
    return out

def transform(rows,name,source,axis,levels,min_value,max_value):
    pieces=[]
    for j,(lo,hi,s,offset) in enumerate(levels):
        if min_value>=hi or max_value<=lo:
            continue
        key=name+"_"+str(j)
        part=source
        if lo>min_value:
            part=clip(rows,key+"_min",part,axis,lo,False)
        if hi<max_value:
            part=clip(rows,key+"_max",part,axis,hi,True)
        scale=[1.,1.,1.]
        translation=[0.,0.,0.]
        scale[axis]=s
        translation[axis]=offset
        rows.append(atlas.invoke(key,"manifold.realize_instances",
           '{instances:{prototype:'+part+',instances:[{scale:'+atlas.vibe_data(scale)+
           ',position:'+atlas.vibe_data(translation)+'}]}}'))
        pieces.append(key)
    if len(pieces)==1:
        return pieces[0]
    return atlas.combine(rows,name,pieces)

def component(rows,name,source,bounds):
    ym=transform(rows,name+"_y",source,1,Y,*bounds[0])
    if os.environ.get("W79_AFFINE_WELD_Y")=="1":
        yfix=name+"_ystitched"
        rows.append(atlas.invoke(yfix,"manifold.realize_instances",
            '{instances:{prototype:'+ym+',points:[[0.0,0.0,0.0]]}}'))
        ym=yfix
    zm=transform(rows,name+"_z",ym,2,Z,*bounds[1])
    out=name+"_stitched"
    rows.append(atlas.invoke(out,"manifold.realize_instances",
        '{instances:{prototype:'+zm+',points:'+atlas.vibe_data([[DX,DY,DZ]])+'}}'))
    return out

PAIR_RANGES={
 "l5":((-.093,-.047),(-.043,.034)),
 "sacrum":((-.214,-.089),(-.042,.0239)),
 "disc_1":((-.104,-.081),(-.001,.0194)),
 "right_l5_s1_actual_capsule":((-.092,-.0718),(-.022,-.0152)),
 "left_l5_s1_actual_capsule":((-.092,-.0718),(-.022,-.0152)),
}
