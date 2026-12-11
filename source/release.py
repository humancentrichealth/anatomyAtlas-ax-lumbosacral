# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Wave 79 native semantics, canonical binding, strict replay and flat handoff."""
import ast
import json
import os
from decimal import Decimal
from math import cos,sin,dist
from pathlib import Path
from struct import unpack_from
from author import HERE,PRODUCTION,atlas,ASSET,SLUG,TARGETS,JOB,PRODUCER,GOLD
from assembly import PRIMARY,PREPARATION,APPOSITION,REGISTRATION
from discs import BONES,metrics
from proofs import get,OCCUPANCY,source_field
from sections import CONTROLS,LEVELS,disc_source
from named_sections import source as canal_source

NS=atlas.NS
SUFFIX="-"+PREPARATION if APPOSITION else ""
RUN=HERE/("canonical"+SUFFIX)
PREFIX=atlas.NOTICE+f"""@prefix a: <{NS}> .
@prefix dct: <http://purl.org/dc/terms/> .
@prefix sh: <http://www.w3.org/ns/shacl#> .
@prefix skos: <http://www.w3.org/2004/02/skos/core#> .
@prefix xsd: <http://www.w3.org/2001/XMLSchema#> .

"""
SCOPE=("Female-reference L4–L5–S1 with articulated total sacrum, coccyx and bilateral iliac attachment context. "
       "Both interbody discs contain native indexed solid nuclei. The system includes the paired zygapophyseal capsule envelopes, "
       "iliolumbar superior/inferior bands and sacroiliac anterior/interosseous bands, with measured canal and paired radicular cut evidence.")
HOLD=("Procedural teaching anatomy in a common register. Endplate inclinations, capsular seating and enthesis clearances are specific to the model. "
      "Same-plane modeled root exit area is comparable to the published cohort means, with more elongated superoinferior bounds. "
      "Selected signed routes are limited to the geometry and cut extents. Endplate material and rig limits are engineering demonstrations. "
      "Patient-specific alignment, applied ligament forces, variable loading and clinical validation remain open.")
SHAPES=PREFIX+"""
a:ReferenceShape a sh:NodeShape ; sh:targetClass a:LumbosacralReference ; sh:property a:ThreeTargets, a:TwoDiscs .
a:ThreeTargets a sh:PropertyShape ; sh:path a:registeredCavity ; sh:class a:AnatomicalTarget ; sh:minCount 3 ; sh:maxCount 3 .
a:TwoDiscs a sh:PropertyShape ; sh:path a:intactDisc ; sh:class a:IntervertebralDisc ; sh:minCount 2 ; sh:maxCount 2 .
a:OccupancyShape a sh:NodeShape ; sh:targetClass a:OccupiedInterface ; sh:property a:Tissue, a:Primary, a:Optic, a:Dissection, a:DMin, a:DMax .
a:Tissue sh:path a:compartmentOccupancy ; sh:minCount 1 ; sh:maxCount 1 ; sh:hasValue "tissue-occupied-dissection-interface" .
a:Primary sh:path a:intactPrimarySha256 ; sh:minCount 1 ; sh:maxCount 1 .
a:Optic sh:path a:intactTissueSourceSha256 ; sh:minCount 1 ; sh:maxCount 1 .
a:Dissection sh:path a:dissectionSourceSha256 ; sh:minCount 1 ; sh:maxCount 1 .
a:DMin sh:path a:dMin ; sh:minCount 1 .
a:DMax sh:path a:dMax ; sh:minCount 1 .
"""
SHEX=atlas.NOTICE+f"""PREFIX a: <{NS}>
PREFIX xsd: <http://www.w3.org/2001/XMLSchema#>
a:LumbosacralReference {{ a:registeredCavity IRI {{3}} ; a:intactDisc IRI {{2}} }}
a:OccupiedInterface {{
 a:compartmentOccupancy ["{OCCUPANCY}"] ;
 a:intactPrimarySha256 xsd:string ;
 a:intactTissueSourceSha256 xsd:string ;
 a:dissectionSourceSha256 xsd:string ;
 a:dMin xsd:decimal ;
 a:dMax xsd:decimal
}}
"""

REFERENCES={
 "FMA":(Path("C:/github/ontology/biomedical/FMA/fma.q42"),{
    "l5":"http://purl.org/sig/ont/fma/fma13076","sacrum":"http://purl.org/sig/ont/fma/fma16202"}),
 "UBERON":(Path("C:/github/ontology/biomedical/uberon/uberon.q42"),{
    "l5":"http://purl.obolibrary.org/obo/UBERON_0004621",
    "disc-0":"http://purl.obolibrary.org/obo/UBERON_0007255",
    "disc-1":"http://purl.obolibrary.org/obo/UBERON_0007255"}),
}

def semantic_files(run,report,regions,rig):
    c,i,s=atlas.claim,atlas.iri,atlas.sq
    rights=c(ASSET,"dct:creator",s("Timothy Charles Holborn"))+c(ASSET,"dct:rights",s(atlas.RIGHTS["copyright"]))+c(ASSET,"dct:license",i(atlas.RIGHTS["licenseUrl"]))
    n3=PREFIX+rights+c(ASSET,"a","a:LumbosacralReference")+c(ASSET,"a:scope",s(SCOPE))+c(ASSET,"a:openScope",s(HOLD))
    refs={}
    for vocab,(vault,listed) in REFERENCES.items():
        for part,iri in listed.items():
            q=f"SELECT ?label WHERE {{ {i(iri)} <http://www.w3.org/2000/01/rdf-schema#label> ?label }}"
            labels=atlas.sparql(run,vault,q,part+"-"+vocab)
            if not labels or (part.startswith("disc-") and
                    not any(r["?label"].removesuffix("@en")=="intervertebral disk of lumbar vertebra" for r in labels)):
                raise ValueError(f"Cannot verify native anatomical term {iri}")
            n3+=c(ASSET+"#"+part,"skos:broadMatch" if part.startswith("disc-") else "skos:exactMatch",i(iri))
            refs[iri]=labels
    for key,iri in TARGETS.items():
        n3+=c(ASSET,"a:registeredCavity",i(iri))+c(iri,"a","a:AnatomicalTarget")
        if key!="nucleus":
            n3+=c(iri,"a:compartmentOccupancy",s("naturally-open-anatomical-space"))
    expectation={}
    for j,key in enumerate(LEVELS):
        disc=ASSET+"#disc-"+str(j)
        core=ASSET+"#"+key+"-solid-nucleus-pulposus"
        iri=TARGETS["nucleus"] if j==1 else ASSET+"#l4-l5-nucleus-pulposus-teaching-dissection"
        superior,inferior=(("l4","l5"),("l5","sacrum"))[j]
        data=report[key]
        n3+=c(ASSET,"a:intactDisc",i(disc))+c(disc,"a","a:IntervertebralDisc")
        n3+=c(disc,"a:superiorEndplate",i(ASSET+"#"+superior))+c(disc,"a:inferiorEndplate",i(ASSET+"#"+inferior))
        n3+=c(disc,"a:hasIntactNucleus",i(core))+c(core,"a","a:NativeNucleusPulposusTissue")
        n3+=c(disc,"a:occupiedTeachingInterface",i(iri))+c(iri,"a","a:OccupiedInterface")
        expectation[iri]={"compartmentOccupancy":OCCUPANCY,"intactPrimarySha256":data["intactPrimarySha256"],
            "intactTissueSourceSha256":data["intactTissueSourceSha256"],"dissectionSourceSha256":data["sourceSha256"],
            "dMin":"0.0","dMax":"0.55"}
        for p,v in expectation[iri].items():
            n3+=c(iri,"a:"+p,s(v)+("^^xsd:decimal" if p in {"dMin","dMax"} else ""))
        native=regions[key]["nucleusIndexRange"]
        n3+=c(core,"a:primaryFirstIndex",str(native["firstIndex"]))+c(core,"a:primaryIndexCount",str(native["indexCount"]))
        n3+=c(core,"a:primaryMaterialSemanticHash",s(native["semanticHashHex"]))
        n3+=c(core,"a:primaryMaterialRecordSha256",s(native["materialRecordSHA256"]))
        n3+=c(core,"a:dMin",s("0.0")+"^^xsd:decimal")+c(core,"a:dMax",s("0.55")+"^^xsd:decimal")
    for iri,slot in rig["skl2"].items():
        n3+=c(iri,"a:skl2Slot",str(slot))
    if REGISTRATION:
        measure=get(HERE/"morphometry-and-local-registration.json")
        angle=measure["midsagittal"]
        n3+=c(ASSET,"a:morphometricReference",i(measure["reference"]["study"]))
        n3+=c(ASSET+"#disc-1","a:midsagittalDiscWedgeDeg",s(str(round(angle["discWedgeAngleDeg"],8)))+"^^xsd:decimal")
        n3+=c(ASSET+"#sacrum","a:modeledPromontoryAngleDeg",s(str(round(angle["teachingPromontoryAngleDeg"],8)))+"^^xsd:decimal")
    manifest=atlas.NOTICE+"schema: yaml-ld-q42/v2\nid: "+s(ASSET)+"\nstrata:\n"
    for k,v in zip(("L0","L1","L2","L3","L4","L5","L6QuantumPhysics"),
        ("Registered native solid and signed space","Bounded nutation and flexion","Solid articular tissue and indexed strata",
         "Outside scope","Adult axial teaching reference","Human teaching model","Outside scope")):
        manifest+=f"  {k}: {s(v)}\n"
    docs={"element.n3":n3,"element.shacl.ttl":SHAPES,"element.shex":SHEX,"authorship.n3":PREFIX+rights,
          "manifest.q42.yaml":manifest,"species.md":atlas.NOTICE+SCOPE+"\n\n"+HOLD+"\n"}
    for name,text in docs.items():
        atlas.write_doc(run,name,text)
    out={}
    for stem in ("element",SLUG):
        vault=run/(stem+".q42")
        if not vault.is_file():
            atlas.native(["compile","--source",run/"element.n3","--out",vault,"--format","n3"],run/("compile-"+stem+".log"))
        triples=atlas.sparql(run,vault,"SELECT ?s ?p ?o WHERE { ?s ?p ?o }",stem+"-native-graph",limit=512)
        def values(subject,predicate):
            return [r["?o"] for r in triples if r["?s"]==subject and r["?p"]==NS+predicate]
        targets,discs=values(ASSET,"registeredCavity"),values(ASSET,"intactDisc")
        if set(targets)!=set(TARGETS.values()) or set(discs)!={ASSET+"#disc-0",ASSET+"#disc-1"}:
            raise ValueError("Native target or solid disc set changed")
        for iri,record in expectation.items():
            for prop,value in record.items():
                seen=values(iri,prop)
                local_match=(len(seen)==1 and Decimal(seen[0])==Decimal(value)) if prop in {"dMin","dMax"} else seen==[value]
                if not local_match:
                    raise ValueError((iri,prop,value,seen))
        for key,record in regions.items():
            native=record["nucleusIndexRange"]
            if values(record["nucleusIRI"],"primaryIndexCount")!=[str(native["indexCount"])] or values(record["nucleusIRI"],"primaryMaterialSemanticHash")!=[native["semanticHashHex"]]:
                raise ValueError(f"{key} Q42 native material region changed")
        compact=lambda t,d,o:len(set(t))==3 and len(set(d))==2 and len(set(o))==2
        assert compact(targets,discs,expectation) and not compact(targets,discs[:-1],expectation) and not compact(targets,discs,{})
        out[stem]=dict(nativeVault=atlas.pin(vault),targets=targets,occupiedInterfaces=expectation,
                       twoIntactDiscs=discs,materialReadbacks=regions,compactShExNegativeControls=["missing-disc","missing-interface"])
    atlas.save(run/"ontology-verification.json",dict(externalVaultTerms=refs,actualQ42Readbacks=out))
    return n3

def proof_rig(run):
    from assembly import prepare,tagged_parts,joint_table
    rows=atlas.HEADER.copy()
    _,parts=prepare(rows)
    rows=joint_table(tagged_parts(rows,parts))
    atlas.rig_entries=lambda:rows
    body=PRIMARY.read_bytes()
    table,count=unpack_from("<II",body,56)
    start=next(unpack_from("<I",body,k+4)[0] for k in range(table,table+24*count,24) if body[k]==16)
    slots={}
    for j,row in enumerate(rows):
        key,parent=unpack_from("<QH",body,start+32+64*j)
        if key!=atlas.q_hash(row["iri"]) or parent!=row.get("parent",65535):
            raise ValueError("Native SKL2 candidate has inconsistent address or parent")
        slots[row["iri"]]=j
    result={"skl2":slots}
    fittings=get(HERE/"morphometry-and-local-registration.json")["midsagittal"] if REGISTRATION else metrics()
    def geom(a,b,op):
        pos=(0.,a,0.)
        length=b-a
        slot=result["skl2"][ASSET+"#"+op]
        limit=unpack_from("<f",body,start+32+64*slot+16)[0]
        probes=[]
        for demand in (-.2,0.,.2):
            admitted=max(-limit,min(limit,demand))
            site=(0.,a+length*cos(admitted),length*sin(admitted))
            assert abs(dist(pos,site)-abs(length))<1e-12
            probes.append(dict(requestedRad=demand,acceptedRad=admitted,anchorM=site))
        return dict(skl2Slot=slot,exactLimitRadians=limit,demos=probes)
    if REGISTRATION:
        from separablefit import longitudinal
    else:
        longitudinal=lambda x:x
    result["fixedLengthNutationAndFlexion"]={k:geom(longitudinal(a),longitudinal(b),level) for k,a,b,level in
        (("sacral-nutation",-.15,-.099,"sacrum"),("l5-s1-flexion",-.099,-.069,"l5"),("l4-l5-flexion",-.069,-.034,"l4"))}
    result["registeredSagittalEndplateMeasurements"]=fittings
    return result,rows

def preflight(run,n3,rows):
    source=PRODUCTION/"anatomy-wave76/neuro-cranial-autonomic-plexuses-r3/finalize.py"
    syntax=ast.parse(source.read_text(encoding="utf-8"))
    routine=next(n for n in syntax.body if isinstance(n,ast.FunctionDef) and n.name=="validate_model")
    for item in ast.walk(routine):
        if isinstance(item,ast.Constant) and isinstance(item.value,str) and item.value.startswith("Bounded passive neural"):
            item.value="Finite, mechanically uncalibrated lumbosacral nutation and flexion with paired anatomical attachment limits"
    env=dict(json=json,os=os,atlas=atlas,HERE=HERE,ASSET=ASSET,PRODUCER=PRODUCER,
             SHAPES=SHAPES,TARGETS={"plexal":TARGETS["nucleus"]},textfile=atlas.write_doc)
    exec(compile(ast.Module(body=[routine],type_ignores=[]),str(source),"exec"),env)
    return env["validate_model"](run,PRIMARY,n3,{"rig":rows})

def core_prepare(run):
    from strata import prove
    materials=HERE/("lumbosacral-native-material-and-radial-strata"+SUFFIX+".json")
    if not materials.is_file():
        prove()
    discs=get(HERE/("two-native-disc-interfaces"+SUFFIX+".json"))["intervertebralNuclei"]
    regions=get(materials)["regions"]
    run.mkdir(exist_ok=True)
    rig,rows=proof_rig(run)
    n3=semantic_files(run,discs,regions,rig)
    rig["validatedCBLDAndQ42Proof"]=atlas.native_rig(PRIMARY,run)
    atlas.save(run/"native-rig-and-promontory.json",rig)
    atlas.save(run/"native-model-validation.json",preflight(run,n3,rows))


def finish():
    run=RUN
    rig=run/"native-rig-and-promontory.json"
    if not rig.is_file():
        core_prepare(run)
    native_material=get(HERE/("lumbosacral-native-material-and-radial-strata"+SUFFIX+".json"))
    topology_path=HERE/(PREPARATION+"-whole-and-contact-verification.json" if APPOSITION else "gross-cortical-and-articular-topology.json")
    topology=get(topology_path)
    if topology["meshSectionSHA256"]!=atlas.sha_mesh(PRIMARY) or native_material["meshSectionSha256"]!=atlas.sha_mesh(PRIMARY):
        raise ValueError("Physical verification belongs to a different mesh")
    if topology.get("unapproved") or topology.get("properCrossingScreen",{}).get("crossingPairs",0):
        raise ValueError("Unapproved native tissue crossings remain")
    if not (run/"native-model-validation.json").is_file():
        raise ValueError("The native semantic preflight was not completed")
    proof=get(HERE/("native-canal-target-review"+SUFFIX+".json"))
    route=HERE/("axial-signed-route"+SUFFIX+".json")
    proof["artifacts"].append(atlas.pin(route))
    exits=get(HERE/("native-foramen-target-review"+SUFFIX+".json"))
    nuclei=get(HERE/("two-native-disc-interfaces"+SUFFIX+".json"))
    targets={TARGETS["canal"]:proof,TARGETS["nucleus"]:nuclei["intervertebralNuclei"]["l5-s1"],TARGETS["exit"]:exits}
    target_path=HERE/"target-reviews.json"
    atlas.save(target_path,dict(targetReviews=targets))
    bindings=[]
    evidence={}
    def add(resource,operand,kind=None):
        p=Path(operand)
        if not p.is_file():
            raise FileNotFoundError(p)
        bindings.append((resource,kind or p.suffix.lstrip("."),p))
        evidence[p.as_posix()]=atlas.pin(p)
    def add_source(label,src):
        add(label+"/"+src.name,src)
        add(label+"/"+source_field(src).name,source_field(src))
    for file in (PRIMARY,PRIMARY.with_suffix(".sdfb")):
        add(file.name,file)
    for name in ("element.n3","element.shacl.ttl","element.shex","authorship.n3","element.q42",SLUG+".q42",
                 "manifest.q42.yaml","species.md","ontology-verification.json","native-rig-and-promontory.json","native-model-validation.json"):
        add(name,run/name,"text" if name=="species.md" else None)
    for source in sorted(BONES.glob("*.10d")):
        add("source-chart-bones/"+source.name,source)
    paired=HERE/"native-separablefit-pair-gross/export/pair-reference.10d"
    add("registered-exits/complete-pair-reference.10d",paired)
    for j,key in enumerate(LEVELS):
        for state in ("intact","enucleation","full-optic"):
            add_source("registered-"+key+"/"+state,disc_source(j,state))
        suffix=SUFFIX if REGISTRATION or APPOSITION and j==1 else ""
        p=HERE/("native-"+key+"-core"+suffix+"/export/filling-core.10d")
        add("physical-core/"+key+".10d",p)
    for key,cut in (("l5","l5-axial-69"),("sacrum","sacrum-axial-105")):
        src=canal_source(key)
        add_source("registered-"+key,src)
        p=HERE/("native-canal-and-foramen-cut-probes"+SUFFIX+"/export/sections")/(cut+".json")
        add("sections/"+p.name,p)
    for file in sorted((HERE/("native-disc-section-full"+SUFFIX+"/export/sections")).glob("*.json")):
        folder="controls/" if file.stem in CONTROLS else "sections/"
        add(folder+file.name,file)
    for key in exits["companionInputs"]:
        select=exits["companionInputs"][key]
        add(key,select["path"])
        if atlas.sha(Path(select["path"]))!=select["sha256"]:
            raise ValueError("Selected foramen source changed")
    for src in sorted(HERE.glob("*.py")):
        add("authoring/"+src.name,src,"text")
    blocks={PRIMARY.parent.parent.name,"native-d-osseous","native-disc-section-full"+SUFFIX,
            canal_source("l5").parent.parent.name,canal_source("sacrum").parent.parent.name,
            "native-separablefit-pair-gross","native-separablefit-short-pair","native-cut-separablefit-short-signed-exits"}
    blocks.update(disc_source(j,state).parent.parent.name for j in range(2) for state in ("intact","enucleation","full-optic"))
    for block in sorted(blocks):
        add("authoring/"+block+".vibe",HERE/block/"source.vibe")
    evidence_files=[target_path,route,topology_path,HERE/("two-native-disc-interfaces"+SUFFIX+".json"),
                    HERE/("lumbosacral-native-material-and-radial-strata"+SUFFIX+".json"),
                    HERE/"morphometry-and-local-registration.json",HERE/"separablefit-crossings.json"]
    for record in (*targets.values(),*nuclei["intervertebralNuclei"].values()):
        evidence_files.extend(Path(i["path"]) for i in record["artifacts"])
    for p in sorted(set(evidence_files)):
        add("verification/"+p.name,p)
    keys=atlas.bind(run,bindings)
    bundle=run/(SLUG+".hmc")
    atlas.save(run/"member-verification.json",atlas.verify_hmc_members(bundle,run/"export",keys))
    strict=run/"strict"
    strict.mkdir(exist_ok=True)
    replay=strict/bundle.name
    if not replay.exists():
        atlas.native(["produce","--reopen",bundle,"--out",replay,"--export-dir",strict/"export"],run/"reopen.log")
    if atlas.sha(replay)!=atlas.sha(bundle):
        raise ValueError("Native byte-for-byte reopen changed archive")
    leaf=run/"export"/(SLUG+".10d")
    if not (run/"preview").is_dir():
        atlas.native(["preview","--asset",leaf,"--out",run/"preview","--hmc",bundle,"--asset-key",atlas.MEMBER],run/"preview.log")
    verified=json.loads(atlas.native(["verify-outputs",run/"export"],run/"verify.log").stdout)
    if verified["overall_technical_status"]!="pass":
        raise ValueError("Native output verification did not pass")
    info=atlas.inspect_leaf(leaf)
    if info["meshTriangles"]<6000 or not all(info[k] for k in ("hasHolo","hasSkl2","hasSdfb","hasCbld")):
        raise ValueError("Missing required inline seal sections")
    previews={role:atlas.pin(run/"preview"/(key+"-view-assumed.png")) for role,key in
        (("front","front"),("side","side"),("threeQuarter","three-quarter"))}
    files={k:atlas.pin(v) for k,v in dict(leaf=leaf,field=leaf.with_suffix(".sdfb"),bundle=bundle,
        elementVault=run/"element.q42",structureVault=run/(SLUG+".q42")).items()}
    import sys
    sys.path.insert(0,"C:/github/anatomy/working/medical-atlas/production-wave-79-dispatch")
    from release_sections import examine
    from intact_optic import verify_optic
    descriptors={r["member"]:r for r in examine(bundle)}
    full_mesh_check={}
    for key,row in nuclei["intervertebralNuclei"].items():
        full_mesh_check[key]=verify_optic({k:Path(v["path"]) for k,v in files.items()},row,descriptors[row["intactTissueSection"]])
    atlas.save(run/"official-intact-optic-cold-replay.json",dict(nuclei=full_mesh_check))
    planes={k:dict(member="outputs/controls/"+k+".json",reason="Exact full native plane retained with neutral mixed/open component attribution.")
            for k in CONTROLS}
    summary=dict(job=JOB,assetId=ASSET,producer=PRODUCER,scope=SCOPE,openScope=HOLD)
    selection=HERE/"selection.json"
    atlas.save(selection,dict(rows=[dict(**summary,mode="repaired",packageRoot=HERE.as_posix(),files=files,
        threeViews=previews,strictHmc=atlas.pin(replay),reviewEvidence=[atlas.pin(p) for p in sorted(set(evidence_files))])]))
    files_to_claim={p for p in run.rglob("*") if p.is_file() and "strict/export/" not in p.as_posix() and not p.name.endswith(".lock")}
    files_to_claim.update(Path(x) for x in evidence)
    files_to_claim.add(selection)
    morphology=HERE/"morphometry-and-local-registration.json"
    report=get(morphology)
    files_to_claim.add(Path(report["baselineMaterialSources"][-1]["path"]))
    measured={k:side["separable-selected"] for k,side in report["cutMeasure"].items()}
    atlas.save(HERE/"producer-handoff.json",dict(**summary,canonicalSlug=SLUG,candidateRun=run.as_posix(),
        package=files["bundle"],strict=atlas.pin(replay),reopenMatch=True,primarySha256=files["leaf"]["sha256"],primary=info,
        targetReviews=targets,planeReviews=planes,bothDiscInterfaces=nuclei["intervertebralNuclei"],
        separateNativeMorphometry=dict(fixtureAngles=report["midsagittal"],standardParasagittalDimensions=measured,
            wholeToInterlevelPairMetres=report["primaryToPairMaxNativeVertexResidualM"],
            wholePairToRostralCropMetres=report["uncroppedToCroppedMaxNativeVertexResidualM"],
            exactBiologicalComparator=report["reference"],evidence=atlas.pin(morphology)),
        artifacts=[atlas.pin(p) for p in sorted(files_to_claim)]))

if __name__=="__main__":
    import sys
    if len(sys.argv)>1 and sys.argv[1]=="semantics":
        core_prepare(RUN)
    else:
        finish()
