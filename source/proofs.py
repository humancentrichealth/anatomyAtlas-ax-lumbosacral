# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Replay native tissue classification against exact indexed disc and physical core."""
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
from itertools import product
from math import dist, floor
import json
from pathlib import Path
import subprocess
import sys
from author import ASSET, HERE, PRODUCTION, TARGETS, atlas
from assembly import PRIMARY,PREPARATION,APPOSITION,REGISTRATION
from discs import disc_dimensions
from sections import LEVELS, disc_plane, disc_source

NEGATIVE=PRODUCTION/"anatomy-wave76/neuro-cranial-autonomic-plexuses-r3/supervisor/independent-target-tissue.py"
POSITIVE=PRODUCTION/"anatomy-wave73/sense-bilateral-visual-chiasm-r3/supervisor/independent-native-cap-replay.py"
OCCUPANCY="tissue-occupied-dissection-interface"

def command(path,*args):
    result=subprocess.run([sys.executable,"-B",str(path),*map(str,args)],cwd=PRODUCTION.parent,
        encoding="utf8",capture_output=True,check=True)
    return json.loads(result.stdout)

def get(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))

def source_field(path):
    return path.with_name(path.name.replace("-section-source","")).with_suffix(".sdfb")

def max_residual(a,b):
    cell=lambda p:tuple(floor(v/.0001) for v in p)
    buckets=defaultdict(list)
    for point in b:
        buckets[cell(point)].append(point)
    offsets=tuple(product((-1,0,1),repeat=3))
    def nearest(p):
        q=cell(p)
        return min((dist(p,hit) for delta in offsets for hit in buckets.get(tuple(i+d for i,d in zip(q,delta)),())),
                   default=float("inf"))
    return max(nearest(p) for p in a)

def disc_proof(i):
    key=LEVELS[i]
    optic=disc_source(i,"full-optic")
    intact=disc_source(i,"intact")
    enuc=disc_source(i,"enucleation")
    suffix="-"+PREPARATION if APPOSITION else ""
    physical=HERE/("native-"+key+"-core"+(suffix if REGISTRATION or i==1 else ""))/"export"/"filling-core.10d"
    plane=disc_plane(i)
    comparison=HERE/(key+"-cap-reconstruction"+suffix+".json")
    if comparison.is_file():
        replay=get(comparison)
    else:
        with ThreadPoolExecutor(max_workers=2) as pool:
            n=pool.submit(command,NEGATIVE,optic,source_field(optic),physical,*plane)
            p=pool.submit(command,POSITIVE,enuc,source_field(enuc),*plane)
            replay=dict(intact=n.result(),enucleation=p.result())
        atlas.save(comparison,replay)
    negative,positive=replay["intact"],replay["enucleation"]
    groups=positive["connectedPositiveCapGroups"]
    if len(groups)!=1:
        raise ValueError(f"{key} has {len(groups)} positive cap groups")
    filling=negative["qualifiedTissueTriangles"]
    aperture=groups[0]["exactContourCentroids"]
    if min(filling,200)<200 or aperture<350:
        raise ValueError(f"{key} exact qualified triangle floors fail {filling}/{aperture}")
    shape,step,sdf,world,index=atlas.decode_field(source_field(enuc))
    origin=(0.,-plane[3],disc_dimensions(i)[2])
    if REGISTRATION:
        from separablefit import landmark
        origin=(origin[0],origin[1],landmark(origin)[2])
    coord=index(origin)
    flood=atlas.flood_14(coord,shape,sdf,world)
    if flood["boundaryEscape"]:
        raise ValueError(f"{key} local enucleated boundary leaks")
    sign={}
    for name,path in (("intact",optic),("enucleation",enuc)):
        _,spacing,query,xyz,idx=atlas.decode_field(source_field(path))
        q=idx(origin)
        sign[name]=dict(point=xyz(q),distanceM=query(q),spacing=spacing)
    if not sign["intact"]["distanceM"]<0<sign["enucleation"]["distanceM"]:
        raise ValueError(f"{key} physical tissue/removed boundary polarity")
    exact_mesh=atlas.sha_mesh(optic)==atlas.sha_mesh(PRIMARY)
    if not exact_mesh or atlas.sha(source_field(optic))!=atlas.sha(source_field(intact)):
        raise ValueError(f"{key} no exact primary mesh or sampled intact optic correspondence")
    vertices=lambda p:atlas.decode_geometry(p)[0]
    outer=max_residual(vertices(intact),vertices(enuc))
    core=max_residual(vertices(physical),vertices(enuc))
    primary=max_residual(vertices(physical),vertices(PRIMARY))
    if max(outer,core,primary)>.000040:
        raise ValueError(f"{key} exact native boundary residual above 40 µm: {outer}/{core}/{primary}")
    folder=HERE/("native-disc-section-full"+suffix)/"export/sections"
    selected=folder/(key+"-enucleation.json")
    intact_desc=folder/(key+"-full-optic.json")
    raw,wall=get(selected),get(intact_desc)
    if raw["lumen_triangles"]!=positive["rawLumenTriangles"] or wall["cut_wall_triangles"]<200:
        raise ValueError(f"{key} exact descriptor and signed replay disagree")
    receipt=HERE/(key+"-occupied-native-disc-proof"+suffix+".json")
    atlas.save(receipt,dict(target=TARGETS["nucleus"] if i==1 else ASSET+"#l4-l5-nucleus-pulposus-teaching-dissection",
        compartmentOccupancy=OCCUPANCY,primary=atlas.pin(PRIMARY),wholeIntactFocusedSource=atlas.pin(optic),
        signedIntactOptic=atlas.pin(source_field(optic)),physicalNucleus=atlas.pin(physical),
        separatelySealedIntact=atlas.pin(intact),enucleatedSource=atlas.pin(enuc),signedDissection=atlas.pin(source_field(enuc)),
        intrinsicRadialDepth=[0,.55],coreAxialFraction=[.24,.76],exactPlane=plane,anchor=origin,
        signedWitnesses=sign,positiveComponent=flood,qualifiedIntactCoreCentroids=filling,qualifiedTeachingInterfaceCentroids=aperture,
        registrationMetres=dict(intactOuterToDissection=outer,exactNucleusToDissection=core,exactNucleusToIndexedPrimary=primary),
        exactNativeCapReadback=atlas.pin(comparison)))
    return dict(mode="occupied-interface",member="outputs/sections/"+selected.name,sourceSha256=atlas.sha(enuc),
        genuineLumenTriangles=aperture,excludedBoundaryTriangles=raw["lumen_triangles"]-aperture,
        offTargetComponents=0,boundaryComparison=groups[0],intactPrimarySha256=atlas.sha(PRIMARY),
        intactTissueSourceSha256=atlas.sha(optic),intactTissueSection="outputs/sections/"+intact_desc.name,
        intactTissueIri=atlas.WALL,qualifiedIntactTissueTriangles=filling,radialDepth=[0,.55],
        registeredLocalMember="outputs/registered-"+key+"/intact/"+intact.name,
        registeredLocalSha256=atlas.sha(intact),
        intactRegistrationEvidence=atlas.pin(receipt),sameCoordinateInterfaceProof=atlas.pin(receipt),
        cutawayReceipt=atlas.pin(receipt),artifacts=[atlas.pin(receipt),atlas.pin(comparison)])

if __name__=="__main__":
    with ThreadPoolExecutor(max_workers=2) as pool:
        evidence=dict(zip(LEVELS,pool.map(disc_proof,range(2))))
    atlas.save(HERE/("two-native-disc-interfaces"+("-"+PREPARATION if APPOSITION else "")+".json"),dict(intervertebralNuclei=evidence))
