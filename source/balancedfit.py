# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native tissue registration constrained to the bilateral lumbosacral interlevel corridor."""
from math import tanh
from apposition_trial import smooth

def longitudinal(y):
    return y-.0069*tanh((y+.088)/.014)

def landmark(p):
    x,y,z=p
    bilateral=smooth((abs(x)-.004)/.007)*smooth((.041-abs(x))/.014)
    interlevel=smooth((y+.136)/.018)*smooth((-.053-y)/.014)
    return x,longitudinal(y),z-.0102*bilateral*interlevel*tanh((z+.0045)/.0125)

def rings(profiles):
    return [[landmark(p) for p in ring] for ring in profiles]

def mapped_refinement(source,level,reverse=False,transform=landmark):
    """Subdivide the original native two-triangle loft strip before registration."""
    if reverse:
        source=[r[:1]+r[:0:-1] for r in source]
    count=len(source[0])
    out=[]
    for j in range((len(source)-1)*level+1):
        start=min(j//level,len(source)-2)
        t=(j-start*level)/level
        upper,lower=source[start:start+2]
        row=[]
        for i in range(count*level):
            k=i//level
            s=(i-k*level)/level
            new=(k+1)%count
            a,b,c,d=upper[k],upper[new],lower[k],lower[new]
            pts,weight=([a,b,d],(1-s,s-t,t)) if s>=t else ([a,c,d],(1-t,t-s,s))
            row.append(transform(tuple(sum(q[axis]*f for q,f in zip(pts,weight)) for axis in range(3))))
        out.append(row)
    return [r[:1]+r[:0:-1] for r in out] if reverse else out
