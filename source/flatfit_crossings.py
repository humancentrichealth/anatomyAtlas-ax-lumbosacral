# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Classify actual coplanar articular contact vs true surface penetration."""
from bisect import bisect_right
from collections import Counter
from itertools import accumulate
import sys
from author import HERE,PRODUCTION,atlas,load
from foramen_union import KEYS
from flatfit import UPPER_DISC,LOWER_DISC,UPPER_FACET,LOWER_FACET

NATIVE=HERE/"native-flatfit-pair-gross/export/pair-reference.10d"
COUNTS=(3200,21248,1920,1664,1664)
CONTACTS={
    ("l5","l5-s1-disc"):(UPPER_DISC,1),
    ("sacrum","l5-s1-disc"):(LOWER_DISC,-1),
    ("l5","right-capsule"):(UPPER_FACET,1),
    ("l5","left-capsule"):(UPPER_FACET,1),
    ("sacrum","right-capsule"):(LOWER_FACET,-1),
    ("sacrum","left-capsule"):(LOWER_FACET,-1),
}

def main():
    filename=sys.argv[1] if len(sys.argv)>1 else "flatfit-crossings.json"
    path=HERE/("native-"+sys.argv[2]+"-pair-gross/export/pair-reference.10d") if len(sys.argv)>2 else NATIVE
    contacts=CONTACTS
    counts=COUNTS
    if "finitefit" in str(path) or "narrowfit" in str(path) or "balancedfit" in str(path) or "separablefit" in str(path):
        import importlib
        setup=importlib.import_module("narrowfit" if "narrowfit" in str(path) else "finitefit")
        UD,LD,UF,LF=(getattr(setup,n) for n in ("UPPER_DISC","LOWER_DISC","UPPER_FACET","LOWER_FACET"))
        contacts={k:((UD if k[0]=="l5" else LD) if k[1]=="l5-s1-disc" else (UF if k[0]=="l5" else LF),v[1]) for k,v in CONTACTS.items()}
        if "balancedfit" in str(path) or "separablefit" in str(path):
            longitudinal=importlib.import_module("separablefit" if "separablefit" in str(path) else "balancedfit").longitudinal
            contacts={k:(longitudinal(y),s) for k,(y,s) in contacts.items()}
        counts=(*COUNTS[:2],2560,1664,1664)
        if "balancedfit2" in str(path) or "balancedfit3" in str(path) or "separablefit2" in str(path) or "separablefit3" in str(path):
            q=3 if "fit3" in str(path) else 2
            counts=(3200*q*q,21248*q*q,19*128*q*q+128*q,12*128*q*q+128*q,12*128*q*q+128*q)
    points,faces=atlas.decode_geometry(path)
    cross=load("contact_crossings",PRODUCTION/"anatomy-wave74/dev-term-placenta-cord-r3/crossings.py")
    data=cross.surface_pair_screen(points,faces,report_limit=10000)
    extent=list(accumulate(counts))
    accepted,rejected=Counter(),Counter()
    examples=[]
    for witness in data["firstCrossings"]:
        nomen=tuple(KEYS[bisect_right(extent,i)] for i in witness["triangles"])
        a,b=witness["triangleVertices"]
        z=sum(q[2] for t in (a,b) for q in t)/6
        cap=contacts.get(nomen)
        ok=False
        if cap:
            target,sign=cap
            actual=min((p[1] for triangle in (a,b) for p in triangle),key=lambda y:abs(y-target))
            if abs(actual-target)<.000005:
                ok=all((p[1]-actual)*sign>=0 for p in a) and all((p[1]-actual)*sign<=0 for p in b) and any(p[1]==actual for p in a) and any(p[1]==actual for p in b)
        if ok:
            accepted["+".join(nomen)]+=1
        else:
            rejected["+".join(nomen)]+=1
            if len(examples)<50:
                examples.append(dict(parts=nomen,meanZ=z,event=witness))
    atlas.save(HERE/filename,dict(source=atlas.pin(path),mesh=atlas.inspect_leaf(path),allCandidates=data["crossingPairs"],
        admittedExactSharedQuantizedPlane=dict(accepted),unapproved=dict(rejected),firstUnapproved=examples,
        signedContactPlanes=[{"parts":pair,"planeYMetres":v[0]} for pair,v in contacts.items()]))
    print("accepted",accepted,"rejected",rejected,flush=True)

if __name__=="__main__":
    main()
