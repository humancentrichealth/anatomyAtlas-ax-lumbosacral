# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Build exact native canal evidence for the natural open longitudinal route."""
from concurrent.futures import ThreadPoolExecutor
from author import HERE, TARGETS, atlas
from named_sections import source
from assembly import PREPARATION,APPOSITION
from proofs import POSITIVE,command,get,source_field

def choose(which):
    trial={"l5":("l5-axial-69",.069),"sacrum":("sacrum-axial-105",.105)}
    name,y=trial[which]
    src=source(which)
    directory="native-canal-and-foramen-cut-probes"+("-"+PREPARATION if APPOSITION else "")
    section=HERE/directory/"export/sections"/(name+".json")
    desc=get(section)
    plane=desc["plane_abcd"]
    measured=command(POSITIVE,src,source_field(src),*plane)
    groups=measured["connectedPositiveCapGroups"]
    classified={"analyticalSource":atlas.pin(src),"nativeField":atlas.pin(source_field(src)),
                "descriptor":atlas.pin(section),"actualNativeReplay":measured}
    result=HERE/(which+"-central-canal-positive-replay"+("-"+PREPARATION if APPOSITION else "")+".json")
    atlas.save(result,classified)
    print(which,[(q["triangles"],q["exactContourCentroids"]) for q in groups],flush=True)
    if len(groups)!=1 or groups[0]["exactContourCentroids"]<350 or measured["rawLumenTriangles"]!=desc["lumen_triangles"]:
        return None
    row=groups[0]
    return dict(mode="enclosed",member="outputs/sections/"+section.name,sourceSha256=atlas.sha(src),
        genuineLumenTriangles=row["exactContourCentroids"],excludedBoundaryTriangles=desc["lumen_triangles"]-row["exactContourCentroids"],
        offTargetComponents=0,boundaryComparison=row,artifacts=[atlas.pin(result),atlas.pin(section)])

if __name__=="__main__":
    with ThreadPoolExecutor(max_workers=2) as pool:
        a,b=pool.map(choose,("l5","sacrum"))
    if not a:
        raise ValueError("L5 exact physical canal has no genuine qualifying native cut")
    if b:
        a["counterparts"]=[b]
        a["artifacts"]+=b["artifacts"]
    atlas.save(HERE/("native-canal-target-review"+("-"+PREPARATION if APPOSITION else "")+".json"),a)
