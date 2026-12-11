# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native complete gross system, signed primary and regional cavity proofs."""
import sys
import os
from author import HERE, ASSET, SLUG, TARGETS, atlas, add_lumbar, add_pelvis
from discs import discs, disc_profiles
from attachments import registered_soft_tissue

PREPARATION=os.environ.get("W79_PREPARATION","fit")
PRIMARY=HERE/("native-r4-"+PREPARATION+"-primary/export")/(SLUG+".10d")
APPOSITION=PREPARATION in {"flatfit3","finitefit3","separablefit"}
REGISTRATION=PREPARATION=="separablefit"
def authored_joint():
    from importlib import import_module
    return import_module("finitefit" if PREPARATION in {"finitefit3","separablefit"} else "flatfit")

def register_chart(part,chart):
    if REGISTRATION:
        from separablefit import landmark
        return [[landmark(p) for p in ring] for ring in chart]
    return chart
PARTS=("l4","l5","sacrum","coccyx","right_ilium_context","left_ilium_context")
COLORS={
    "bone":(.82,.75,.61,1),"disc":(.66,.44,.34,1),
    "nucleus":(.36,.59,.67,1),"capsule":(.38,.50,.61,1),
    "ligament":(.81,.66,.44,1),
}

def tagged_parts(rows,parts):
    pieces=[]
    for part in parts:
        kind=("bone" if part in PARTS else "disc" if part.startswith("disc_")
              else "capsule" if "capsule" in part else "ligament")
        semantic=part.replace("_","-")
        pieces.append((part,semantic,kind))
    for i,level in enumerate(("l4-l5","l5-s1")):
        if i==1 and APPOSITION:
            rings=authored_joint().disc(i,True)
        else:
            rings=disc_profiles(i,True)
        core=atlas.loft(rows,"embedded_nucleus_"+str(i),register_chart("core",rings))
        pieces.append((core,level+"-solid-nucleus-pulposus","nucleus"))
    parts_src=",".join("{key:"+atlas.sq(part)+",mesh:"+part+",semantic_id:"+atlas.sq(ASSET+"#"+semantic)
        +",color:"+atlas.vibe_data(COLORS[kind])+',shading:"smooth"}' for part,semantic,kind in pieces)
    rows.append(atlas.invoke("indexed_tissues","manifold.sweep_assembly_profile",
        '{title:"L4, L5, sacrum, coccyx and registered articular tissues",parts:['+parts_src+']}'))
    return pieces

def prepare(rows):
    if APPOSITION:
        joint=authored_joint()
        from attachments import SIDES, BANDS, band, capsule as fitted_capsule
        add_lumbar(rows,articular_patch=joint.clip,chart_map=register_chart)
        add_pelvis(rows,articular_patch=joint.clip,chart_map=register_chart)
        tissue=[atlas.loft(rows,"disc_0",register_chart("disc_0",disc_profiles(0)))]
        tissue.append(atlas.loft(rows,"disc_1",register_chart("disc_1",joint.disc(1))))
        for side,sign in SIDES:
            tissue.append(atlas.loft(rows,side+"_zygapophyseal_capsule_l4_l5",register_chart("capsule",fitted_capsule(0,sign))))
            tissue.append(atlas.loft(rows,side+"_zygapophyseal_capsule_l5_s1",register_chart("capsule",joint.capsule(sign))))
            for spec in BANDS:
                tissue.append(atlas.loft(rows,side+"_"+spec[0],register_chart("band",band(spec,side,sign))))
    else:
        add_lumbar(rows)
        add_pelvis(rows)
        tissue=discs(rows)+registered_soft_tissue(rows)
    parts=[*PARTS,*tissue]
    signed_bulk=atlas.combine(rows,"occupied_physical_tissue",parts)
    return signed_bulk,parts

def joint_table(parts):
    keys=[ASSET,ASSET+"#sacrum",ASSET+"#l5",ASSET+"#l4",ASSET+"#coccyx"]
    parents=[None,0,1,2,1]
    limits=[0,.062,.104,.122,.063]
    for _,key,_ in parts:
        named=ASSET+"#"+key
        if named in keys:
            continue
        keys.append(named)
        parents.append(3 if "l4-l5" in key else 2 if "l5-s1" in key or "iliolumbar" in key or key=="disc-1"
                       else 3 if key=="disc-0" else 1)
        limits.append(0)
    for key,target in TARGETS.items():
        keys.append(target)
        parents.append(1 if key=="canal" else 2)
        limits.append(0)
    return [dict(iri=k,swing_twist_rad=[a,a,-a,a],**({"parent":p} if p is not None else {}))
            for k,p,a in zip(keys,parents,limits)]

def whole(kind):
    rows=atlas.HEADER.copy()
    bulk,parts=prepare(rows)
    indexed=tagged_parts(rows,parts)
    if kind=="gross":
        exports={"native-whole-surface.10d":"indexed_tissues.container_10d"}
    else:
        rows.append(atlas.invoke("whole","manifold.seal_sdf_brick_10d",
            '{mesh:'+bulk+',base_10d:indexed_tissues.container_10d,wall_iri:'+atlas.sq(atlas.WALL)+
            ',lumen_iri:'+atlas.sq(atlas.NEUTRAL)+',resolution:56,padding:0.003,narrow_band_voxels:4.0}'))
        rows.append(atlas.invoke("rigged","kinetics.compile_skl2_rig",
            "{source:whole.asset,joints:"+atlas.vibe_data(joint_table(indexed))+"}"))
        exports={SLUG+".10d":"rigged.container_10d",SLUG+".sdfb":"whole.field"}
    atlas.execute_vibe(HERE/("native-r4-"+PREPARATION+"-"+kind),atlas.source(rows,exports),kind+".hmc")

if __name__=="__main__":
    whole(sys.argv[1])
