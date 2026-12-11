# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Freeze the native late Carnegie package and all measured target evidence."""
from concurrent.futures import ThreadPoolExecutor
from math import dist
import json
from pathlib import Path

import author as m
import complete as p
import native_cap_audit as native
import physical as g
import semantics as semantic

A=m.A
C=m.CANON

def read(path):
    return json.loads(path.read_bytes())


def local_pin(path):
    return A.pin(m.support.w79.native_path(path))


def member(key):
    return "outputs/sections/"+key+".json"


def stage_measure(stage):
    root=p.X/f"stages/cs{stage}"
    body=root/"body.10d"
    whole=root/"core.10d"
    main=read(C/"review"/f"cs{stage}-topology.json") if (C/"review"/f"cs{stage}-topology.json").exists() else native.screen(whole)
    assert main["triangles"]>=6000 and main["unbalancedEdges"]==main["properCrossings"]==0 and list(map(int,main["edgeMultiplicity"]))==[2],main
    verts,faces,_,digest=native.geometry(body)
    welded={q:i for i,q in enumerate(set(verts))}
    parent=list(range(len(welded)))
    def representative(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]]
            i=parent[i]
        return i
    for f in faces:
        a,b,c=(welded[verts[i]] for i in f)
        parent[representative(b)]=representative(a)
        parent[representative(c)]=representative(a)
    components=len({representative(i) for i in range(len(parent))})
    assert components==1,(stage,components)
    crown=max(verts,key=lambda v:v[1])
    expected=(0.,(-22.+m.STAGES[stage][2])*.001,-.0025)
    rump=min(verts,key=lambda v:dist(v,expected))
    crl=m.STAGES[stage][0]
    d=dist(crown,rump)*1000
    kidneys={}
    digits={}
    for side in ("left","right"):
        leaf=root/("metanephros-l.10d" if side=="left" else "metanephros-r.10d")
        _,_,bb,_=native.geometry(leaf)
        kidneys[side]={"source":A.pin(leaf),"cranialCaudalCentroidBoundsM":(bb[1]+bb[4])*.5}
        for region in ("hand","foot"):
            slot=root/(side+"-"+region+".10d")
            q,_,box,_=native.geometry(slot)
            digits[side+"-"+region]={"source":A.pin(slot),"boundsM":box,"nativeVertices":len(q)}
    payload={**A.RIGHTS_JSON,"stage":stage,"source":A.pin(whole),"sourceBody":A.pin(body),"topology":main,
        "externalBodyAndDistalLimbComponents":components,"nativeExternalMeshSHA256":digest,
        "crownM":crown,"rumpM":rump,"nativeDisplayCrownRumpMm":d,"representativeReferenceCrownRumpMm":crl,
        "displayToReferenceScale":crl/d,"representativePostfertilizationDay":m.STAGES[stage][1],
        "gestationalAgeApproximationDay":m.STAGES[stage][1]+14,"metanephroi":kidneys,"bilateralDistalExtremities":digits,
        "ageBasis":"Morphological Carnegie class. The representative timings and clinical gestational offset are teaching metadata."}
    return payload


ROUTES={
 "right-lateral-to-caudal-neurocoel":("neurocoel",(-3.4,40.2,7.8),(0,25.6,-4.2)),
 "left-lateral-to-caudal-neurocoel":("neurocoel",(3.4,40.2,7.8),(0,25.6,-4.2)),
 "atrioventricular-and-interatrial-passage":("cardiac-path",(3.1,9.2,4.35),(-3.0,9.2,4.35)),
 "trunk-through-umbilical-ostium":("cord-path",(0,-5.2,2.5),(0,-5.2,22.)),
}


def probe_route(name):
    destination=C/"review"/(name+".json")
    scope,a,b=ROUTES[name]
    result=g.signed_path(scope,tuple(v*.001 for v in a),tuple(v*.001 for v in b),p.LEAF)
    assert result["distanceM"]>0 and result["minPositiveSdfM"]>0
    return A.write_json(destination,result)


def qualify(scope):
    name=C/"review"/(scope+"-physical-contour.json")
    result=g.measure(scope,p.LEAF)
    evidence=A.write_json(name,result)
    key="median" if scope=="neurocoel" else "left" if scope.startswith("left") else "right" if scope.startswith("right") else scope
    return {"mode":"enclosed","side":key,"member":member(scope),"sourceSha256":result["source"]["sha256"],
        "genuineLumenTriangles":result["genuineLumenTriangles"],"excludedBoundaryTriangles":result["excludedBoundaryTriangles"],
        "offTargetComponents":0,"boundaryComparison":evidence,"constituentIri":result["constituentIri"],
        "artifacts":[evidence,result["source"],result["field"],result["descriptor"],result["primary"]]}


def freeze():
    assert A.sha(p.PRIMARY)==A.sha(p.STRICT)
    assert read(C/"verify-native.json")["overall_technical_status"]=="pass"
    response=read(C/"model-validation.json")["response"]["result"]
    assert (response.get("structuredContent") or json.loads(response["content"][0]["text"]))["status"]=="pass"
    todo=[]
    with ThreadPoolExecutor(max_workers=4) as pool:
        pending={s:pool.submit(stage_measure,s) for s in m.STAGES}
        reports={s:A.write_json(C/"review"/f"cs{s}-morphology.json",task.result()) for s,task in pending.items()}
        proofs=[pool.submit(probe_route,key) for key in ROUTES]
        grouped={i:[] for i in range(3)}
        for scope,i in m.TARGETS.items():
            grouped[i].append(qualify(scope))
        routes={name:task.result() for name,task in zip(ROUTES,proofs)}
    for i,keys in enumerate((tuple(ROUTES)[:2],(tuple(ROUTES)[2],),(tuple(ROUTES)[3],))):
        grouped[i][0]["nativeRoutes"]=[routes[k] for k in keys]
        grouped[i][0]["artifacts"].extend(routes[k] for k in keys)
    targets={iri:{**grouped[i][0],"counterparts":grouped[i][1:]} for i,iri in enumerate(m.CAVITIES)}
    companions=(("neurocoel","umbilical-coelom"),("left-atrioventricular","right-atrioventricular","pericardium","metanephroi"),
                ("chondrocranium","right-hand","left-hand","right-foot","left-foot"))
    reasons=(
        "Exact midsagittal tissue control. The median plane traverses the ventricular domain and umbilical preparation. Independently named offset companions resolve the two high-resolution lumen targets.",
        "Exact anterior coronal heart control, with a separately registered posterior coronal companion through the true metanephroi. The anterior heart and posterior kidney positions require different depths.",
        "Exact superior axial chondrocranial control. Registered distal hand and foot cutoff fields show the digits at their independent limb levels.")
    planes={key:{"member":member(key),"reason":reason,"registeredCompanions":[member(p) for p in keys]}
            for (key,_),reason,keys in zip(m.PLANES,reasons,companions)}
    sections={}
    for path in (p.X/"sections").glob("*.json"):
        key=path.stem
        leaf=p.LEAF if key in planes else p.X/(m.stem(key)+".10d")
        data=read(path)
        assert A.sha(leaf)==data["source_sha256"],key
        if key in planes or key in companions[1][3:] or key in companions[2]:
            assert data["cut_wall_triangles"]>=200,(key,data["cut_wall_triangles"])
        sections[key]={"member":member(key),"sourceMember":"outputs/"+leaf.name,"sourceSha256":A.sha(leaf),
            "plane":data["plane_abcd"],"wallTriangles":data["cut_wall_triangles"],"lumenTriangles":data["lumen_triangles"],"pickGroups":data["pick_groups"]}
    report=A.write_json(C/"target-and-plane-qualification.json",{**A.RIGHTS_JSON,"targetReviews":targets,
        "planeReviews":planes,"nativeSections":sections,"stageMorphology":reports,"visibleAttachmentScope":
        "Each wrist or ankle and distal digit-ray plate shares a native manifold collar with the outer embryonic body. The registered distal companion leaves separately retain cartilage and mesenchymal joint interzones at the same coordinates."})
    top=read(C/"review/cs23-morphology.json")["topology"]
    effective=native.geometry(p.LEAF)
    assert effective[3]==top["meshSHA256"]
    geometry=A.write_json(C/"geometry-qualification.json",{**A.RIGHTS_JSON,"primary":A.pin(p.LEAF),"topology":top,
        "allStageReports":reports,"nativeRoutes":routes})
    files={"leaf":local_pin(p.LEAF),"field":local_pin(p.FIELD),"bundle":local_pin(p.PRIMARY),
           "structureVault":local_pin(C/(m.SLUG+".q42")),"elementVault":A.pin(C/"element.q42")}
    views={key:A.pin(p.PREVIEW/(label+"-view-assumed.png")) for key,label in (
        ("front","front"),("side","side"),("threeQuarter","three-quarter"))}
    receipts=[geometry,report,*[A.pin(path) for path in (C/"model-validation.json",C/"parameter-ledger.json",
        C/"semantic-parity.json",C/"source-register.json",C/"hmc-member-evidence.json",C/"verify-native.json",
        p.PREVIEW/"review-receipt.json",*sorted((C/"review").glob("*.json"))) ]]
    historic=read(C/"source-register.json")["historicalRegionalPackage"]
    row={"job":m.JOB,"assetId":m.ASSET,"producer":m.PRODUCER,"scope":semantic.SCOPE,
         "openScope":semantic.OPEN,"mode":"repaired","packageRoot":str(m.HERE),"files":files,
         "strictHmc":local_pin(p.STRICT),"threeViews":views,"reviewEvidence":receipts}
    selection=m.HERE/"selection.json"
    A.write_json(selection,{**A.RIGHTS_JSON,"schema":"qualia.anatomy.wave83.selection/v1","rows":[row]},overwrite=True)
    refs=[A.pin(selection),row["strictHmc"],*files.values(),*views.values(),*receipts,
          *historic["files"].values(),*historic["reviews"],historic["selectionSource"]]
    for siblings in grouped.values():
        for entry in siblings:
            refs.extend(entry["artifacts"])
    for path in (Path(__file__),C/"source.vibe",C/"repack.vibe",*p.X.rglob("*"),*(C/"supplementary").rglob("*")):
        if m.support.w79.native_path(path).is_file():
            refs.append(local_pin(path))
    result={**A.RIGHTS_JSON,"schema":"qualia.anatomy.producer-handoff/v1","job":m.JOB,"assetId":m.ASSET,
        "producer":m.PRODUCER,"candidateRun":"canonical","geometryAttempt":m.RUN.name,"hmc":str(p.PRIMARY),
        "candidateMember":"outputs/"+p.LEAF.name,"fieldMember":"outputs/"+p.FIELD.name,
        "meshTriangleCount":top["triangles"],"reopenMatch":True,"scope":semantic.SCOPE,"openScope":semantic.OPEN,
        "targetReviews":targets,"planeReviews":planes,"sections":sections,
        "artifacts":list({ref["path"]:ref for ref in refs}.values())}
    print(A.write_json(m.HERE/"producer-handoff.json",result),flush=True)


if __name__=="__main__":
    freeze()
