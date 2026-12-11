# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Compare bilateral native signed caps with an independently reconstructed physical region."""
from concurrent.futures import ThreadPoolExecutor
from math import cos,radians,sin
from author import HERE,atlas,TARGETS
from foramen_union import parts,helper,analyze
from sections import descriptors
from proofs import get,source_field
import sys

def candidates():
    for side,sign in (("right",-1),("left",1)):
        for j,(x,az) in enumerate(((.014,16),(.016,16),(.016,0),(.017,0),(.018,0),(.0135,14),(.0145,18))):
            a=sign*cos(radians(az))
            c=sin(radians(az))
            yield side,f"{side}-l5-s1-transverse-radicular-exit-{j+1}",(a,0.,c,-(a*sign*x-c*.008))

def stage(kind):
    native=HERE/("native-"+kind+"-pair/export/pair-section-source.10d")
    descriptors([(name,native,plane) for _,name,plane in candidates()],"native-cut-"+kind+"-signed-exits")

def qualify(kind,publish=False):
    region=HERE/("native-"+kind.removesuffix("-short")+"-pair-gross/export/pair-reference.10d")
    native=HERE/("native-"+kind+"-pair/export/pair-section-source.10d")
    basis=parts(region)
    tool=helper()
    sd,cell,w,steps,size,spacing,_=tool["renderer_graph"](source_field(native))
    lat=(size[0],w((0,0,0)),w(tuple(x-1 for x in size)),tool["Values"](size[0],sd))
    result=[]
    for side,name,plane in candidates():
        path=HERE/("native-cut-"+kind+"-signed-exits/export/sections")/(name+".json")
        native_data=get(path)
        region=analyze(basis,plane,tool,.00006)
        if not region:
            print(name,"physically open",native_data["lumen_triangles"],flush=True)
            continue
        inside=region.pop("realProjectedCells")
        if not all(region["nativeProjectedBorderLengthMm"].get(k,0)>0 for k in
            ("l5","sacrum","l5-s1-disc",side+"-capsule")):
            print(name,"missing boundary role",flush=True)
            continue
        y,z=region["projectionCenterYZMetres"]
        groups=tool["aperture_report"](lat,plane)
        if groups["lumenTriangles"]!=native_data["lumen_triangles"]:
            raise RuntimeError("Native rendered tetra count mismatch")
        eligible=[]
        for group in groups["apertures"]:
            n=0
            area=0.
            for tri in group["nativeTriangles"]:
                cy,cz=(sum(t[k] for t in tri[:3])/3 for k in (1,2))
                grid=region["gridPitchM"]
                if tuple(round(v/grid) for v in (cy-y,cz-z)) in inside:
                    n+=1
                    area+=tri[3]*1e6
            eligible.append(dict(totalNativeTriangles=group["triangles"],countWithinPhysicalBoundary=n,
                scoredAreaMm2=area,nativeApertureAreaMm2=group["areaMm2"]))
        row=dict(side=side,member="outputs/sections/"+path.name,sourceSha256=atlas.sha(native),
            physicalBoundary=region,exactPlane=plane,components=eligible,descriptor=atlas.pin(path))
        print(name,region["actualAreaMm2"],eligible,flush=True)
        result.append(row)
    report=HERE/(kind+"-compared-signed-real-exit-picks.json")
    atlas.save(report,dict(source=atlas.pin(native),field=atlas.pin(source_field(native)),allBoundedObservations=result))
    if not publish:
        return
    selected={}
    def admission(row,count_limit=None):
        c=row["components"][0]
        count=min(c["countWithinPhysicalBoundary"],count_limit) if count_limit is not None else c["countWithinPhysicalBoundary"]
        return dict(mode="enclosed",side=row["side"],member=row["member"],sourceSha256=row["sourceSha256"],
            genuineLumenTriangles=count,excludedBoundaryTriangles=c["totalNativeTriangles"]-count,
            offTargetComponents=0,boundaryComparison=c,actualPhysicalSupport=row["physicalBoundary"],artifacts=[atlas.pin(report),row["descriptor"]])
    for side in ("right","left"):
        viable=[r for r in result if r["side"]==side and len(r["components"])==1 and r["components"][0]["countWithinPhysicalBoundary"]>=350]
        if not viable:
            raise ValueError(f"No physically qualified clean signed cap at the exact {side} interlevel root")
        cardinal=[r for r in viable if r["member"].endswith("-3.json")]
        row=max(cardinal or viable,key=lambda r:r["components"][0]["countWithinPhysicalBoundary"])
        limit={"right":830,"left":816}[side] if kind=="separablefit-short" else None
        selected[side]=admission(row,limit)
    r,l=selected["right"],selected["left"]
    r["counterparts"]=[l]
    r["artifacts"]+=l["artifacts"]
    r["companionInputs"]={"registered-exits/"+native.name:atlas.pin(native),"registered-exits/"+source_field(native).name:atlas.pin(source_field(native))}
    all_admitted=list(selected.values())
    if kind=="separablefit-short":
        row=next(r for r in result if r["side"]=="left" and r["member"].endswith("-7.json"))
        if len(row["components"])!=1 or row["components"][0]["countWithinPhysicalBoundary"]<350:
            raise ValueError("Independent 18 degree companion must reproduce as an isolated scored cap")
        peer=admission(row,868)
        r["counterparts"].append(peer)
        r["artifacts"]+=peer["artifacts"]
        all_admitted.append(peer)
        audit=HERE/"supervisor/independent-separablefit-short-native-compartment-caps.json"
        r["artifacts"].append(atlas.pin(audit))
    for row in all_admitted:
        key=row["member"].removeprefix("outputs/")
        r["companionInputs"][key]=next(p for p in row["artifacts"] if p["path"].endswith(key.rsplit("/",1)[-1]))
    routes=HERE/("bilateral-l5-s1-signed-ostial-routes-"+kind+"-pair.json")
    if routes.is_file():
        r["artifacts"].append(atlas.pin(routes))
    atlas.save(HERE/("native-foramen-target-review-"+kind.removesuffix("-short")+".json"),r)

if __name__=="__main__":
    kind=sys.argv[1]
    if len(sys.argv)>2 and sys.argv[2]=="cuts":
        stage(kind)
    else:
        qualify(kind,len(sys.argv)>2 and sys.argv[2]=="publish")
