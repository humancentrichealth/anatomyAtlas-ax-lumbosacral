# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Measure actual native sagittal inclination, matching registration and portal morphometry."""
from math import atan2,degrees
import os
from author import HERE,PRODUCTION,PREVIOUS,PELVIS,GOLD,atlas
from assembly import PRIMARY
from foramen_union import parts, helper, analyze
from proofs import max_residual
from separablefit import landmark,longitudinal

REFERENCE="https://pmc.ncbi.nlm.nih.gov/articles/PMC11700277/#tbl6"

def limits(loops,axis,target):
    hits=[]
    for poly in loops:
        for a,b in zip(poly,poly[1:]+poly[:1]):
            if (a[axis]>target)==(b[axis]>target):
                continue
            r=(target-a[axis])/(b[axis]-a[axis])
            other=1-axis
            hits.append(a[other]+r*(b[other]-a[other]))
    return min(hits),max(hits)

def main():
    os.chdir(PRODUCTION.parent)
    tool=helper()
    ref=HERE/"native-separablefit-pair-gross/export/pair-reference.10d"
    clipped=HERE/"native-separablefit-short-pair/export/pair-section-source.10d"
    wide=HERE/"native-finitefit3-pair-gross/export/pair-reference.10d"
    local=parts(ref)
    full_points,_=atlas.decode_geometry(PRIMARY)
    ref_points,_=atlas.decode_geometry(ref)
    clip_points,_=atlas.decode_geometry(clipped)
    ymin=longitudinal(-.119)
    upstream=[p for p in ref_points if p[1]>ymin+.0010]
    full_same=max_residual(ref_points,full_points)
    crop_same=max_residual(upstream,clip_points)
    if max(full_same,crop_same)>.00005:
        raise ValueError(f"Regional registration drift {full_same, crop_same}")
    window={}
    for name,sgn in (("right",-1),("left",1)):
        d=(sgn,0.,0.,-.016)
        states={}
        for tag,geom in (("intentional-broad-diagnostic",parts(wide)),("separable-selected",local)):
            p=analyze(geom,d,tool,.00006)
            if not p:
                raise ValueError(f"No true matched parasagittal boundary {name} {tag}")
            p.pop("realProjectedCells")
            states[tag]=p
        window[name]=states
    contours={}
    for name in ("l5-s1-disc","sacrum"):
        contours[name]=[r["points"] for r in tool["section_contours"](local[name],(1.,0.,0.,0.),retain_points=True)]
    z1=landmark((0,0,.0045))[2]
    z2=landmark((0,0,.0140))[2]
    y1,y2=[limits(contours["l5-s1-disc"],1,z) for z in (z1,z2)]
    incl=[degrees(atan2(b-a,z2-z1)) for a,b in zip(y1,y2)]
    ys=[longitudinal(a) for a in (-.107,-.117)]
    zs=[limits(contours["sacrum"],0,y)[1] for y in ys]
    anterior=degrees(atan2(ys[0]-ys[1],zs[0]-zs[1]))
    out=dict(actualPrimary=atlas.pin(PRIMARY),registeredFullInterlevelPair=atlas.pin(ref),
        registeredSameCoordinateRostralCrop=atlas.pin(clipped),retainedMatchingVerticesAboveCrop=len(upstream),yCropM=ymin,
        primaryToPairMaxNativeVertexResidualM=full_same,uncroppedToCroppedMaxNativeVertexResidualM=crop_same,
        cutMeasure=window,reference=dict(study=REFERENCE,scope="Population comparator, not donor calibration.",
           cohortMeanL5S1Left=dict(areaMm2=124.38,sagittalAPmm=8.81,NFH_mm=15.33),
           cohortMeanL5S1Right=dict(areaMm2=124.93,sagittalAPmm=9.03,NFH_mm=15.14)),
        midsagittal=dict(plane=[1,0,0,0],discRadialRayZM=[z1,z2],endplateLevelMetres=[y1,y2],
            discLowerUpperInclinationDeg=incl,discWedgeAngleDeg=abs(incl[1]-incl[0]),
            rostralAnteriorSacralTangentM=list(zip(ys,zs)),anteriorSacralTangentFromAnteriorAxisDeg=anterior,
            teachingPromontoryAngleDeg=abs(anterior-incl[0])),
        baselineMaterialSources=[atlas.pin(p) for p in (GOLD,PREVIOUS/"author.py",PELVIS/"pelvic_chart.py",wide)],
        measureScope="Same-plane bounds are contour maxima. The comparison cohort uses its own plane and landmarks. The promontory angle is the measured anterior S1 tangent relative to the modeled inferior disc contact profile.")
    atlas.save(HERE/"morphometry-and-local-registration.json",out)
    print(dict(registration=(full_same,crop_same),midsagittal=out["midsagittal"]),flush=True)
if __name__=="__main__":
    main()

