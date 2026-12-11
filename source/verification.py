# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Gross topology and exact geometric provenance checks."""
from author import HERE,PRODUCTION,atlas,load
from assembly import PRIMARY
from sections import GROSS

def topology():
    mesh=atlas.inspect_leaf(GROSS)
    cross=load("physical_crossings",PRODUCTION/"anatomy-wave74/dev-term-placenta-cord-r3/crossings.py")
    points,faces=atlas.decode_geometry(GROSS)
    result=cross.surface_pair_screen(points,faces,report_limit=1000)
    atlas.save(HERE/"gross-cortical-and-articular-topology.json",dict(source=atlas.pin(GROSS),
        meshSectionSHA256=atlas.sha_mesh(GROSS),primaryMeshMatches=atlas.sha_mesh(PRIMARY)==atlas.sha_mesh(GROSS) if PRIMARY.is_file() else None,
        topology=mesh,properCrossingScreen=result))
    print(mesh, {k:v for k,v in result.items() if k!="firstCrossings"},flush=True)
if __name__=="__main__":
    topology()
