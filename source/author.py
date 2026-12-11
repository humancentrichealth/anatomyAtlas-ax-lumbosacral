# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Wave 79 lumbosacral system, adapted from Wave 59 golden A and Wave 77."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from math import exp
import sys

HERE = Path(__file__).resolve().parent
PRODUCTION = HERE.parents[1]
PREVIOUS = PRODUCTION / "anatomy-wave77/ax-lumbar-l1-l5-complete-r6"
PELVIS = PRODUCTION / "anatomy-wave73/ax-pelvis-complete-ring-r2"
GOLD = PRODUCTION / "anatomy-wave59/limb-ankle-subtalar-r2/author.py"
JOB = "AX-LUMBOSACRAL"
PRODUCER = "w79-p8-ax-lumbosacral-iliolumbar"
SLUG = "female-l4-l5-s1-sacrococcygeal-promontory-intervertebral-discs-zygapophyseal-capsules-and-bilateral-iliolumbar-sacroiliac-ligaments-skl2"
ASSET = f"urn:qualia:anatomy:medical-atlas:lumbosacral:adult-reference:{SLUG}:r4"
TARGETS = {
    "canal": ASSET + "#lumbosacral-vertebral-sacral-canal-continuity-lumen",
    "nucleus": ASSET + "#l5-s1-nucleus-pulposus-disc-chamber-lumen",
    "exit": ASSET + "#l5-s1-intervertebral-foraminal-radicular-exit-lumen",
}

def load(name, path):
    spec = spec_from_file_location(name, path)
    module = module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module

old_author = load("historical_lumbar_author", PREVIOUS / "author.py")
atlas = load("lumbosacral_golden_pipeline", PRODUCTION / "anatomy-wave74/dev-term-placenta-cord-r3/author.py")
atlas.HERE, atlas.SLUG, atlas.ASSET = HERE, SLUG, ASSET
atlas.MEMBER = "outputs/" + SLUG + ".10d"
atlas.WALL = ASSET + "#osseous-disc-facet-and-ligament-tissue"
atlas.NEUTRAL = ASSET + "#unassigned-mixed-compartment-control"
pelvic = load("historical_pelvic_chart", PELVIS / "pelvic_chart.py")

# Registration in metres: cranial +Y, anterior +Z, subject left +X.
# These transformations align independently authored teaching charts.
SACRAL_Y_SHIFT = -.161
SACRAL_Z_SHIFT = .044

def register(point):
    x, y, z = point
    return [x, y + SACRAL_Y_SHIFT, z + SACRAL_Z_SHIFT]

def sacral_register(point):
    x,y,z=register(point)
    shoulder=exp(-((abs(x)-.0188)/.0078)**4-((z+.0187)/.0083)**4)
    cranial=exp(-((y+.1027)/.015)**2)
    return x,y+.022*shoulder*cranial,z

def bone_profiles():
    return {level:old_author.r5.rings(level, placed=True, compact=True) for level in ("l4", "l5")}

def add_lumbar(rows, profiles=None, articular_patch=None, chart_map=None):
    profiles = bone_profiles() if profiles is None else profiles
    for level, rings in profiles.items():
        if articular_patch:
            rings=[[articular_patch(level,p) for p in ring] for ring in rings]
        if chart_map:
            rings=chart_map(level,rings)
        rows.append(atlas.invoke(level + "_cortex", "manifold.loft",
            '{sections:' + atlas.vibe_data(rings) + ',interpolation:"cubic",samples:1,caps:false}'))
        rows.append(atlas.invoke(level, "manifold.realize_instances",
            '{instances:{prototype:' + level + '_cortex,points:[[0.0,0.0,0.0]]}}'))

def add_pelvis(rows, include_ilia=True, articular_patch=None, chart_map=None):
    pieces = []
    for key, rings in pelvic.sacrum_parts().items():
        var = "sacral_" + key
        registered = [[sacral_register(point) for point in ring] for ring in rings]
        if articular_patch:
            registered=[[articular_patch("sacrum",p) for p in ring] for ring in registered]
        if chart_map:
            registered=chart_map("sacrum",registered)
        rows.append(atlas.invoke(var, "manifold.loft",
            '{sections:' + atlas.vibe_data(registered) + ',interpolation:"linear",samples:1,caps:false}'))
        pieces.append(var)
    merged = atlas.combine(rows, "sacral_tiles", pieces)
    rows.append(atlas.invoke("sacrum", "manifold.realize_instances",
        '{instances:{prototype:' + merged + ',points:[[0.0,0.0,0.0]]}}'))
    chart = [[register(point) for point in ring] for ring in pelvic.coccyx_rings()]
    if chart_map:
        chart=chart_map("coccyx",chart)
    atlas.loft(rows, "coccyx", chart, inside=True)
    if include_ilia:
        for name, rings in zip(("right_ilium_context", "left_ilium_context"), pelvic.registered_hips()):
            chart = [[register(point) for point in ring[::2]] for ring in rings[::2]]
            if chart_map:
                chart=chart_map(name,chart)
            rows.append(atlas.invoke(name, "manifold.loft",
                '{sections:' + atlas.vibe_data(chart) + ',interpolation:"cubic",samples:1,caps:false}'))

def bone_stage():
    rows = atlas.HEADER.copy()
    add_lumbar(rows)
    add_pelvis(rows)
    parts = ("l4", "l5", "sacrum", "coccyx", "right_ilium_context", "left_ilium_context")
    exports = {}
    for part in parts:
        rows.append(atlas.invoke(part+"_leaf", "manifold.compile_10d",
            '{mesh:' + part + ',entity_iri:' + atlas.sq(ASSET+"#"+part.replace("_","-")) + '}'))
        exports[part+".10d"] = part+"_leaf"
    atlas.execute_vibe(HERE/"native-d-osseous", atlas.source(rows,exports), "registered-osseous-components.hmc")

if __name__ == "__main__":
    bone_stage()
