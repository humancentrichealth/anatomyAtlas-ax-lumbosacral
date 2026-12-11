# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Geometry-selected native controls and exact signed local section sources."""
import json
from math import cos, radians, sin
from pathlib import Path
import sys
from author import ASSET, HERE, SLUG, TARGETS, atlas, add_lumbar, add_pelvis
from assembly import PRIMARY, PREPARATION, APPOSITION, REGISTRATION, authored_joint, prepare, tagged_parts, register_chart
from attachments import capsule, SIDES
from discs import disc_dimensions, disc_height, discs

CONTROLS={
    "midsagittal-l4-l5-s1-promontory-discs":(1.,0.,0.,0.),
    "coronal-iliolumbar-ligaments-l5-s1-facets":(0.,0.,1.,.015),
    "axial-l5-s1-disc-and-foramina":(0.,1.,0.,.089),
}
if REGISTRATION:
    from separablefit import landmark
    CONTROLS["coronal-iliolumbar-ligaments-l5-s1-facets"]=(0.,0.,1.,-landmark((0.,0.,-.015))[2])
    CONTROLS["axial-l5-s1-disc-and-foramina"]=(0.,1.,0.,-landmark((0.,-.089,0.))[1])
LEVELS=("l4-l5","l5-s1")
GROSS=HERE/("native-r4-"+PREPARATION+"-gross/export/native-whole-surface.10d")

def disc_source(i,state):
    suffix="-"+PREPARATION if REGISTRATION or APPOSITION and (i==1 or state=="full-optic") else "-fitted" if state=="full-optic" else ""
    return HERE/("native-"+LEVELS[i]+"-"+state+suffix)/"export"/"disc-section-source.10d"

def disc_plane(i):
    if i==1 and APPOSITION:
        joint=authored_joint()
        y=(joint.UPPER_DISC+joint.LOWER_DISC)/2
    else:
        za=disc_dimensions(i)[2]
        a,b=disc_height(i,0,za)
        y=(a+b)/2
    if REGISTRATION:
        y=landmark((0.,y,0.))[1]
    return 0.,1.,0.,-y

def focus(i):
    rows=atlas.HEADER.copy()
    _,parts=prepare(rows)
    tagged_parts(rows,parts)
    name="disc_"+str(i)
    rows.append(atlas.invoke("focus","manifold.seal_sdf_brick_10d",
        '{mesh:'+name+',base_10d:indexed_tissues.container_10d,wall_iri:'+atlas.sq(atlas.WALL)+
        ',lumen_iri:'+atlas.sq(atlas.NEUTRAL)+',resolution:48,padding:0.003,narrow_band_voxels:4.0}'))
    atlas.execute_vibe(disc_source(i,"full-optic").parent.parent,
        atlas.source(rows,{"disc-section-source.10d":"focus.asset","disc.sdfb":"focus.field"}),"intact-optic.hmc")

def canal(which):
    rows=atlas.HEADER.copy()
    patch=authored_joint().clip if APPOSITION else None
    if which=="l5":
        add_lumbar(rows,{"l5":__import__("author").bone_profiles()["l5"]},articular_patch=patch,chart_map=register_chart)
    else:
        add_pelvis(rows,include_ilia=False,articular_patch=patch,chart_map=register_chart)
    exports=atlas.seal_mesh(rows,which,which+"_canal",TARGETS["canal"])
    name="native-"+which+"-canal"+("-"+PREPARATION if APPOSITION else "")
    atlas.execute_vibe(HERE/name,atlas.source(rows,exports),"regional-canal.hmc")

def pair(kind):
    rows=atlas.HEADER.copy()
    import author
    patch=None
    if kind.startswith("apposed") or kind.startswith("fully-apposed"):
        from apposition_trial import patch_spinal_vertex
        patch=patch_spinal_vertex
    if kind.startswith("seated"):
        from apposition_seats import shape
        patch=shape
    if kind.startswith("flatfit"):
        from flatfit import clip,disc as flat_disc,capsule as flat_capsule
        gate={"flatfit3":.02374,"flatfit4":.02410,"flatfit5":.02442}.get(kind.split("-")[0],.02374)
        patch=lambda level,p:clip(level,p,gate)
    exact=kind.startswith("affinefit")
    if kind.startswith(("finitefit","balancedfit","affinefit","separablefit")):
        from finitefit import clip as patch,disc as flat_disc,capsule as flat_capsule
    mapped=kind.startswith(("balancedfit","separablefit"))
    chart_map=None
    if mapped:
        import importlib
        from balancedfit import mapped_refinement
        map_fit=importlib.import_module("separablefit" if "separablefit" in kind else "balancedfit")
        longitudinal=map_fit.longitudinal
        resolution=3 if "fit3" in kind else 2 if "fit2" in kind else 1
        chart_map=lambda level,chart:mapped_refinement(chart,resolution,transform=map_fit.landmark)
    if kind.startswith("narrowfit"):
        from narrowfit import clip as patch,disc as flat_disc,capsule as flat_capsule
    add_lumbar(rows,{"l5":author.bone_profiles()["l5"]},articular_patch=patch,chart_map=chart_map)
    add_pelvis(rows,include_ilia=False,articular_patch=patch,chart_map=chart_map)
    if kind.startswith(("flatfit","finitefit","narrowfit","balancedfit","affinefit","separablefit")):
        chart=flat_disc(1)
        ends=[atlas.loft(rows,"disc_1",mapped_refinement(chart,resolution,reverse=True,transform=map_fit.landmark) if mapped else chart)]
    elif kind.startswith("seated"):
        from apposition_seats import shaped_disc,shaped_capsule
        ends=[atlas.loft(rows,"disc_1",shaped_disc(1))]
    elif kind.startswith("fully-apposed"):
        from apposition_trial import apposed_disc_height
        ends=discs(rows,(1,),height=lambda i,x,z:apposed_disc_height(x,z))
    else:
        ends=discs(rows,(1,))
    for side,sgn in SIDES:
        body=side+"_l5_s1_actual_capsule"
        chart=flat_capsule(sgn) if kind.startswith(("flatfit","finitefit","narrowfit","balancedfit","affinefit","separablefit")) else shaped_capsule(sgn) if kind.startswith("seated") else capsule(1,sgn)
        ends.append(atlas.loft(rows,body,mapped_refinement(chart,resolution,reverse=True,transform=map_fit.landmark) if mapped else chart))
    if kind.startswith("insertion"):
        from attachment_insertions import add_insertion_tissue
        ends.extend(add_insertion_tissue(rows))
    native_parts=["l5","sacrum",*ends]
    if exact:
        from exact_affine import component,PAIR_RANGES,metre
        native_parts=[component(rows,key+"_shared_affine",key,PAIR_RANGES[key]) for key in native_parts]
    if "short" in kind:
        sacral_source="registered_rostral_sacrum"
        cutoff=metre((0.,-.119,0.))[1] if exact else longitudinal(-.119) if mapped else -.119
        rows.append(atlas.invoke(sacral_source,"manifold.bisect_plane",
            '{mesh:'+native_parts[1]+',plane_origin:[0,'+str(cutoff)+',0],plane_normal:[0,-1,0],clear_outer:true,clear_inner:false,fill_cap:true}'))
        native_parts[1]=sacral_source
    pair_bulk=atlas.combine(rows,"l5_s1_assembled_foramen",native_parts)
    if kind.endswith("gross"):
        rows.append(atlas.invoke("pair","manifold.compile_10d",
            '{mesh:'+pair_bulk+',entity_iri:'+atlas.sq(ASSET+"#adjacent-l5-s1-registered-bones-disc-and-facets")+'}'))
        exports={"pair-reference.10d":"pair"}
        if exact:
            for i,handle in enumerate(native_parts):
                rows.append(atlas.invoke("native_pair_part_"+str(i),"manifold.compile_10d",
                    '{mesh:'+handle+',entity_iri:'+atlas.sq(ASSET+"#exact-affine-pair-part-"+str(i))+'}'))
                exports["part-"+str(i)+".10d"]="native_pair_part_"+str(i)
    else:
        bounds=[[-.027,-.107,-.027],[.027,-.072,.013]] if kind in {"pair","insertion-pair","flatfit-pair","flatfit2-pair"} else None
        exports=atlas.seal_mesh(rows,pair_bulk,"pair",TARGETS["exit"],48,refine=bounds)
    atlas.execute_vibe(HERE/("native-"+kind),atlas.source(rows,exports),"regional-foraminal-pair.hmc")

def contour_sweep():
    path=HERE/"native-pair-gross/export/pair-reference.10d"
    geom=atlas.decode_geometry(path)
    evidence=[]
    for side,sign in SIDES:
        for xmm in range(10,29):
            x=sign*xmm*.001
            for angle in (0,-12,12,-24,24):
                az=radians(angle)
                plane=(sign*cos(az),0.,sin(az),-(sign*cos(az)*x+sin(az)*-.009))
                loops=atlas.section_contours(geom,plane)
                for loop in loops:
                    if not loop["enclosedPositiveContour"]:
                        continue
                    bounds=loop["boundsM"]
                    mi=(bounds[0][0]+bounds[1][0])/2
                    if -.102<mi<-.072:
                        evidence.append(dict(side=side,xM=x,anglesDeg=[angle],plane=plane,contour=loop))
    atlas.save(HERE/"pair-exact-contour-search.json",dict(source=atlas.pin(path),acceptedCandidatePlanes=evidence))
    print([(e["side"],e["xM"],e["anglesDeg"],round(e["contour"]["areaM2"]*1e6,2)) for e in evidence],flush=True)

def descriptors(cuts,folder):
    rows=atlas.HEADER.copy()
    inputs=[]
    out={}
    for n,(name,path,plane) in enumerate(cuts):
        alias=f"view-source-{n}.10d"
        inputs.append((alias,"10d",path))
        rows.append(atlas.invoke(f"view_{n}","manifold.configure_interactive_cutaway",
            "{source:"+atlas.sq(alias)+",plane_abcd:"+json.dumps(plane)+"}"))
        out["sections/"+name+".json"]=f"view_{n}.descriptor"
    atlas.execute_vibe(HERE/folder,atlas.source(rows,out,[(a,k) for a,k,p in inputs]),"native-section-optics.hmc",inputs)

def selected_disc_controls(early):
    cuts=[]
    for i,level in enumerate(LEVELS):
        for state in ("intact","enucleation","full-optic"):
            src=disc_source(i,state)
            if early and not src.is_file():
                continue
            cuts.append((level+"-"+state,src,disc_plane(i)))
    if not early:
        cuts.extend((k,PRIMARY,p) for k,p in CONTROLS.items())
    flavor="-"+PREPARATION if APPOSITION else ""
    descriptors(cuts,"native-disc-section-"+("probe" if early else "full")+flavor)

if __name__=="__main__":
    action=sys.argv[1]
    if action in {"pair","pair-gross","apposed-pair-gross","apposed-pair","fit-pair-gross","fit-pair","fully-apposed-pair-gross","fully-apposed-pair","seated-pair-gross","seated-pair","insertion-pair-gross","insertion-pair"} or action.startswith(("flatfit","finitefit","narrowfit","balancedfit","affinefit","separablefit")):
        pair(action)
    elif action=="sweep":
        contour_sweep()
    elif action=="focus":
        focus(int(sys.argv[2]))
    elif action=="canal":
        canal(sys.argv[2])
    else:
        selected_disc_controls(action=="early")
