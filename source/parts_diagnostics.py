# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
import json
from collections import Counter
from bisect import bisect_right
from itertools import accumulate
from author import HERE,atlas
from sections import GROSS
from assembly import PARTS
from attachments import CAPSULES,BANDS,SIDES
names=(*PARTS,"disc-0","disc-1",*(side+"_"+k[0] for side,_ in SIDES for k in (*CAPSULES,*BANDS)),"core-0","core-1")
limits=list(accumulate([3200,3200,21248,864,3072,3072,2048,2048,*([1248]*12),2048,2048]))
points,faces=atlas.decode_geometry(GROSS)
def volume(lo,hi):
    total=0
    for face in faces[lo:hi]:
        a,b,c=(points[i] for i in face)
        total+=a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0])
    return round(total*1e9/6,2)
print([(n,volume(lo,hi)) for n,lo,hi in zip(names,[0,*limits],limits)])
r=json.loads((HERE/"gross-cortical-and-articular-topology.json").read_text(encoding="utf8"))["properCrossingScreen"]
hits=r["firstCrossings"]
print(hits[:2])
print(Counter(tuple(names[bisect_right(limits,i)] for i in pair["triangles"]) for pair in hits))

