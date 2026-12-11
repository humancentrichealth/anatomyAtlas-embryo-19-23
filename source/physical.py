# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Replay signed section and actual wall contour registration."""
from collections import deque
from math import dist
from pathlib import Path
import json

import author as m
import native_cap_audit as native

A=m.A

def source_run(scope):
    if scope in ("left-atrioventricular","right-atrioventricular"):
        return m.HERE/"native-s"
    if scope in ("neurocoel","umbilical-coelom","pericardium","cardiac-path","chondrocranium","metanephroi"):
        return m.HERE/"native-r"
    if scope.endswith(("hand","foot")):
        return m.HERE/"native-x"
    return m.RUN


def source(scope):
    base=source_run(scope)/("field-"+scope)/"export"
    paths=[base/(m.stem(scope)+suffix) for suffix in (".10d",".sdfb")]
    descriptor=base/"sections"/(scope+".json")
    return (*map(m.support.w79.native_path,paths),descriptor)


def axes(plane):
    return [j for j in range(3) if abs(plane[j])<.5]


def area(loop):
    return abs(sum(a[0]*b[1]-a[1]*b[0] for a,b in zip(loop,loop[1:]+loop[:1])))*.5e-10


def inside(point,loop):
    x,y=point
    return sum((a[1]>y)!=(b[1]>y) and x<(b[0]-a[0])*(y-a[1])/(b[1]-a[1])+a[0]
               for a,b in zip(loop,loop[1:]+loop[:1]))%2


def distance_to_contour(point,loop):
    def distance_pair(a,b):
        dx,dy=b[0]-a[0],b[1]-a[1]
        qx,qy=point[0]-a[0],point[1]-a[1]
        t=min(1,max(0,(dx*qx+dy*qy)/(dx*dx+dy*dy)))
        return dist(point,(a[0]+dx*t,a[1]+dy*t))
    return min(distance_pair(a,b) for a,b in zip(loop,loop[1:]+loop[:1]))


def measure(scope,primary):
    leaf,field,descriptor=source(scope)
    target=m.CAVITIES[m.TARGETS[scope]]
    raw=json.loads(descriptor.read_bytes())
    plane=raw["plane_abcd"]
    loops=sorted(native.mesh_planes(leaf,plane),key=area)
    control=native.mesh_planes(primary,plane)
    leading=loops[:-1]
    assert len(leading)==(3 if scope=="umbilical-coelom" else 2 if scope=="pericardium" else 1),(scope,list(map(area,loops)))
    selected=leading[-1]
    holes=leading[:-1]
    cap_components=leading
    section_axes=axes(plane)
    centroids,groups=native.section_caps(field,plane)
    count=lambda p:inside(p,selected) and not any(inside(p,loop) for loop in holes)
    true=sum(count(tuple(p[k]*1e8 for k in section_axes)) for p in centroids)
    assert raw["lumen_triangles"]==len(centroids)
    assert len(groups)==1,(scope,groups)
    assert true>=350 and raw["cut_wall_triangles"]>=200
    assert any(g["surface_region"]==2 and g["iri"]==target and g["index_count"]//3==len(centroids) for g in raw["pick_groups"])
    registration=[]
    for loop in cap_components:
        target_loop=min(control,key=lambda c:sum(distance_to_contour(p,c) for p in loop)/len(loop))
        a,b=area(loop),area(target_loop)
        error=max(distance_to_contour(p,target_loop) for p in loop)*1e-5
        assert error<.1 and abs(a-b)<max(.01,a*.01),(scope,a,b,error)
        registration.append({"localAreaMm2":a,"fullAreaMm2":b,"maxLocalToFullDistanceMm":error})
    return {**A.RIGHTS_JSON,"scope":scope,"rosterIri":target,"constituentIri":m.COMPARTMENTS.get(scope,target),
        "source":A.pin(leaf),"field":A.pin(field),"descriptor":A.pin(descriptor),"primary":A.pin(primary),
        "plane":plane,"physicalContourRegistration":registration,"physicalTargetAreaMm2":area(selected)-sum(map(area,holes)),
        "signedAreaMm2":sum(g["areaM2"] for g in groups)*1e6,"rawRendererTriangles":len(centroids),
        "genuineLumenTriangles":true,"excludedBoundaryTriangles":len(centroids)-true,"offTargetComponents":0,
        "wallTriangles":raw["cut_wall_triangles"],"method":"Tetrahedral native signed cap reconstruction with actual mesh contour parity and per-centroid testing. Material islands are removed from the anatomical target mask.",
        "physicalInnerIslandsExcluded":len(holes)}


def walls(path,points,return_indices=False):
    # Screen complete native triangles against each short renderer segment.
    vertices,faces,_,_=native.geometry(path)
    starts=[vertices[i] for i,_,_ in faces]
    sub=m.support.sub
    cross=m.support.cross
    dot=lambda a,b:sum(x*y for x,y in zip(a,b))
    tri=[]
    for f,a in zip(faces,starts):
        ps=[vertices[i] for i in f]
        tri.append((a,sub(ps[1],a),sub(ps[2],a),[min(p[i] for p in ps) for i in range(3)],[max(p[i] for p in ps) for i in range(3)]))
    hits=[]
    for index,(start,end) in enumerate(zip(points,points[1:])):
        v=sub(end,start)
        for a,b,c,low,high in tri:
            if any(max(start[j],end[j])<low[j] or min(start[j],end[j])>high[j] for j in range(3)):
                continue
            h=cross(v,c)
            d=dot(b,h)
            if abs(d)<1e-20:
                continue
            q=sub(start,a)
            u=dot(q,h)/d
            n=cross(q,b)
            w=dot(v,n)/d
            t=dot(c,n)/d
            if u>=-1e-6 and w>=-1e-6 and u+w<=1+1e-6 and 1e-6<t<1-1e-6:
                hits.append(index)
    return sorted(set(hits)) if return_indices else len(hits)


def signed_path(scope,source_m,target_m,primary=None):
    leaf,field,descriptor=source(scope)
    meta,sample,nearest,world,ok,edge=native.renderer_field(field)
    a,b=map(nearest,(source_m,target_m))
    assert sample(a)>0 and sample(b)>0,(scope,world(a),sample(a),world(b),sample(b))
    excluded=set()
    for _ in range(12):
        previous={a:None}
        queue=deque([a])
        while queue and b not in previous:
            p=queue.popleft()
            for delta in native.TET_EDGES:
                q=tuple(x+y for x,y in zip(p,delta))
                key=tuple(sorted((p,q)))
                if q not in previous and ok(q) and sample(q)>0 and key not in excluded:
                    previous[q]=p
                    queue.append(q)
        assert b in previous,(scope,a,b)
        indices=[b]
        while previous[indices[-1]] is not None:
            indices.append(previous[indices[-1]])
        indices.reverse()
        points=[world(q) for q in indices]
        min_sdf=min(map(sample,indices))
        localHits=walls(leaf,points,True)
        globalHits=walls(primary,points,True) if primary else []
        rejected=set(localHits+globalHits)
        if not rejected:
            break
        excluded.update(tuple(sorted(indices[i:i+2])) for i in rejected)
    else:
        raise RuntimeError(f"Wall-veto traversal did not clear {scope}")
    return {**A.RIGHTS_JSON,"source":A.pin(leaf),"field":A.pin(field),"descriptor":A.pin(descriptor),
        "full":A.pin(primary) if primary else None,"fieldLayout":meta,"pointsM":points,
        "minPositiveSdfM":min_sdf,"distanceM":sum(dist(x,y) for x,y in zip(points,points[1:])),
        "localProperWallCrossings":len(localHits),"fullProperWallCrossings":len(globalHits),"excludedRasterEdges":len(excluded)}
