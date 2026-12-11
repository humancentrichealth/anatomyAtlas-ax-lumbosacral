# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Screen the full registered articular realization and quantify the actual finite contact patches."""
from bisect import bisect_right
from collections import Counter
from hashlib import sha256
from pathlib import Path
import ast
from author import HERE,ASSET,PRODUCTION,atlas,load
from assembly import PRIMARY,PREPARATION,REGISTRATION,authored_joint,prepare,tagged_parts
from sections import GROSS
from foramen_union import parts
from strata import material_ranges
from flatfit_crossings import CONTACTS as BASE_CONTACTS

joint=authored_joint()
CONTACTS={key:((joint.UPPER_DISC if key[0]=="l5" else joint.LOWER_DISC) if key[1]=="l5-s1-disc"
               else (joint.UPPER_FACET if key[0]=="l5" else joint.LOWER_FACET),old[1])
          for key,old in BASE_CONTACTS.items()}
if REGISTRATION:
    from separablefit import longitudinal
    CONTACTS={k:(longitudinal(y),direction) for k,(y,direction) in CONTACTS.items()}

def touching(witness,nomen):
    cap=CONTACTS.get(nomen)
    a,b=witness["triangleVertices"]
    if cap is None:
        return False
    target,sign=cap
    actual=min((p[1] for triangle in (a,b) for p in triangle), key=lambda y:abs(y-target))
    return (abs(actual-target)<.000005 and all((p[1]-actual)*sign>=0 for p in a)
        and all((p[1]-actual)*sign<=0 for p in b)
        and any(p[1]==actual for p in a) and any(p[1]==actual for p in b))

def planar_contacts():
    exact=HERE/("native-"+PREPARATION+"-pair-gross/export/pair-reference.10d")
    poses=parts(exact)
    p=PRODUCTION/"anatomy-wave77/ax-thoracic-t1-t12-complete-r4/apposition.py"
    syntax=ast.parse(p.read_text(encoding="utf8"))
    names=("shave","area","cross","ordered")
    env={}
    for fn in syntax.body:
        if isinstance(fn,ast.FunctionDef) and fn.name in names:
            exec(compile(ast.Module(body=[fn],type_ignores=[]),str(p),"exec"),env)
    def geometry_at(pose,plane):
        vertices,faces=poses[pose]
        return [[(vertices[i][0],vertices[i][2]) for i in triangle] for triangle in faces
                         if all(vertices[i][1]==plane for i in triangle)]
    out=[]
    for (a,b),(plane,sign) in CONTACTS.items():
        vv,ff=poses[b]
        yz={vv[i][1] for triangle in ff for i in triangle}
        actual=min(yz,key=lambda n:abs(n-plane))
        lo,hi=geometry_at(a,actual),geometry_at(b,actual)
        area=sum(env["shave"](i,j) for i in lo for j in hi if env["area"](i)>1e-14 and env["area"](j)>1e-14)
        if area<=1e-7:
            raise ValueError(("insufficient exact finite contact area",a,b,area))
        out.append(dict(cortex=a,softTissue=b,commonQuantizedYMetres=actual,contactAreaMm2=area*1e6,
            nativeCorticalAreaTriangleCount=len(lo),nativeSoftTissueAreaTriangleCount=len(hi)))
    return out

def main():
    points,faces=atlas.decode_geometry(GROSS)
    sections,_=material_ranges(GROSS)
    v=atlas.HEADER.copy()
    _,parts_for_native=prepare(v)
    expected=tagged_parts(v,parts_for_native)
    names={}
    simple={"disc-1":"l5-s1-disc","right-zygapophyseal-capsule-l5-s1":"right-capsule","left-zygapophyseal-capsule-l5-s1":"left-capsule"}
    indexed=sorted(sections.values(),key=lambda entry:entry["firstIndex"])
    if len(indexed)!=len(expected):
        raise ValueError("Native material count drift")
    for (_,key,_),native in zip(expected,indexed):
        names[native["firstIndex"]//3]=simple.get(key,key)
    offsets=sorted(names)
    cross=load("full_mesh_contacts",PRODUCTION/"anatomy-wave74/dev-term-placenta-cord-r3/crossings.py")
    data=cross.surface_pair_screen(points,faces,report_limit=15000)
    if data["crossingPairs"]!=len(data["firstCrossings"]):
        raise RuntimeError("Complete crossing witnesses required")
    accepted,rejected=Counter(),Counter()
    failures=[]
    for item in data["firstCrossings"]:
        pair=tuple(names[offsets[bisect_right(offsets,i)-1]] for i in item["triangles"])
        if touching(item,pair):
            accepted["+".join(pair)]+=1
        else:
            rejected["+".join(pair)]+=1
            if len(failures)<100:
                failures.append(dict(pair=pair,witness=item))
    proof=dict(source=atlas.pin(GROSS),topology=atlas.inspect_leaf(GROSS),meshSectionSHA256=atlas.sha_mesh(GROSS),
        testedPairs=data["testedPairs"],allCrossingCandidates=data["crossingPairs"],
        admittedAppositionOnly=dict(accepted),unapproved=dict(rejected),firstUnapproved=failures,
        finiteMeasuredContacts=planar_contacts(),
        scope="Accepted events are exact shared quantized Y interfaces. Both parts occupy opposite closed halfspaces at every accepted event.")
    atlas.save(HERE/(PREPARATION+"-whole-and-contact-verification.json"),proof)
    print(proof["testedPairs"],accepted,rejected,proof["finiteMeasuredContacts"],flush=True)

if __name__=="__main__":
    main()
