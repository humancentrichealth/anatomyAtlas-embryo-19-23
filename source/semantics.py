# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Live FMA and Uberon readbacks for native late Carnegie morphology."""
import json
from pathlib import Path
import author as m

A=m.A
C=m.CANON
NS=A.NS
PREFIX=f"""@prefix a: <{NS}> .
@prefix dct: <http://purl.org/dc/terms/> .
@prefix rdfs: <http://www.w3.org/2000/01/rdf-schema#> .
@prefix sh: <http://www.w3.org/ns/shacl#> .
"""
PRIOR="urn:qualia:anatomy:medical-atlas:development:embryo:human-embryo-cs14-to-cs23-neural-tube-pharyngeal-arches-and-chondrocranium-limbs:r2"
SCOPE="Five separate native late Carnegie teaching preparations, CS19–CS23, preserve staged digital web regression, metanephric ascent, early ventricular communication and later ventricular septation. The CS23 primary resolves the five secondary brain vesicle territories, chondrocranium and Meckel cartilage, cardiac chambers and pericardial space, umbilical coelom with intact bowel and bilateral limbs with continuous wrist and ankle tissue and distinct digital interzones."
OPEN="Source-guided authored geometry uses enlarged display coordinates with a separate crown–rump calibration per preparation. These are morphology classes and representative postfertilization timings, with clinical gestational dating recorded separately. The retained cardiac chamber witnesses cover atrioventricular portions and atrial communication, with complete systemic and pulmonary circulation outside scope. The modeled cord preparation represents the primary loop and selected bends, and vessel and microscopic organ morphometry remain pending. Clinical and visitor runtime validation remain pending."
LITERATURE=(
 ("https://pubmed.ncbi.nlm.nih.gov/20185898/","O’Rahilly and Müller on Carnegie staging"),
 ("https://doi.org/10.1126/science.aag0053","de Bakker et al. Carnegie serial histology and atlas"),
 ("https://doi.org/10.1038/s42003-022-03153-x","Hikspoors et al. human cardiac morphogenesis and septation"),
 ("https://pmc.ncbi.nlm.nih.gov/articles/PMC13709962/","Human umbilical midgut morphogenesis with staged 3D observations"),
 ("https://doi.org/10.1371/journal.pone.0339167","CS19 and CS23 femoral developmental morphology"))
REFERENCES=(
 (tuple(f"cs{s}" for s in m.STAGES),"fma","296970","Embryo","broader"),
 (tuple(f"cs{s}" for s in m.STAGES),"uberon","0000922","embryo","broader"),
 (("telencephalon",),"fma","62000","Telencephalon","broader"),
 (("telencephalon",),"uberon","0001893","telencephalon","broader"),
 (("diencephalon",),"fma","62001","Diencephalon","broader"),
 (("diencephalon",),"uberon","0001894","diencephalon","broader"),
 (("metencephalon",),"fma","62003","Metencephalon","broader"),
 (("metencephalon",),"uberon","0001895","metencephalon","broader"),
 (("myelencephalon",),"uberon","0005290","myelencephalon","broader"),
 (("right-metanephros","left-metanephros"),"fma","72172","Metanephros","broader"),
 (("right-metanephros","left-metanephros"),"uberon","0000081","metanephros","broader"),
 (("chondrocranium",),"fma","76621","Chondrocranium","broader"),
 (("chondrocranium",),"uberon","0002241","chondrocranium","broader"),
 (("umbilical-primary-loop",),"fma","45617","Midgut","broader"),
 (("umbilical-primary-loop",),"uberon","0001045","midgut","broader"),
 (("cs23-free-pericardial-coelom",),"fma","11350","Pericardial cavity","broader"),
 (("cs23-third-ventricle",),"fma","78454","Third ventricle","broader"),
 (("cs23-third-ventricle",),"uberon","0002286","third ventricle","broader"),
 (("cs23-lateral-ventricular-recess-left","cs23-lateral-ventricular-recess-right"),"fma","78448","Lateral ventricle","broader"),
)


def query(vault,text):
    return json.loads(m.W.native(C,["sparql","--vault",vault,"--query",text,"--format","json","--limit",1000]).stdout)["bindings"]


def ontology():
    out=[]
    for subjects,provider,key,label,relationship in REFERENCES:
        if provider=="fma":
            urn="http://purl.org/sig/ont/fma/fma"+key
            vault=Path("C:/github/ontology/biomedical/FMA/fma.q42")
        else:
            urn="http://purl.obolibrary.org/obo/UBERON_"+key
            vault=Path("C:/github/ontology/biomedical/uberon/uberon.q42")
        names=query(vault,f"SELECT ?label WHERE {{ <{urn}> <http://www.w3.org/2000/01/rdf-schema#label> ?label }}")
        actual=[r for r in names if r["?label"].removesuffix("@en").strip('"').casefold()==label.casefold()]
        assert actual,(urn,label,names)
        for subj in subjects:
            predicate=provider+relationship.title()+"Reference"
            out.append({"subject":m.ASSET+"#"+subj,"predicate":predicate,"reference":urn,"preferredLabel":label,
                        "liveReadback":actual,"source":A.pin(vault)})
    return out


def graph(terms):
    root=m.ASSET
    rights=f'<{root}> dct:license <{A.LICENSE_IRI}> ; dct:rights "{A.RIGHTS}" .\n'
    facts=[f'<{root}> a a:HumanAnatomy ; dct:isVersionOf <{PRIOR}> ; rdfs:label "Late Carnegie stage 19 through 23 embryos" .',
           f'<{m.WALL}> a a:EmbryonicTissue ; a:partOf <{root}> .',
           f'<{m.NEUTRAL}> a a:NeutralReferenceSection .']
    for n,(crl,days,growth,hand,foot,head) in m.STAGES.items():
        node=f"{root}#cs{n}"
        facts.append(f'<{node}> a a:CarnegiePreparation ; a:partOf <{root}> ; a:carnegieStage {n} ; a:representativePostfertilizationDay {days} ; a:gestationalAgeApproximationDay {days+14} ; a:sourceCrownRumpLengthMillimetres {crl} ; a:handDigitWebRegressionParameter {hand} ; a:footDigitWebRegressionParameter {foot} .')
        facts.append(f'<{node}-ventricular-septum> a:partOf <{node}> ; a:interventricularCommunication "{("transient anatomical channel" if n==19 else "partitioned ventricular blood spaces")}" .')
    for cavity in m.CAVITIES:
        facts.append(f'<{cavity}> a a:NamedCavity ; a:partOf <{root}#cs23> .')
    for scope,index in m.TARGETS.items():
        plane=",".join(A.fmt(v) for v in m.CUTS[scope])
        sub=m.COMPARTMENTS.get(scope,m.CAVITIES[index])
        facts.append(f'<{root}#section-{scope}> a a:NamedRegionalSection ; a:sectionLumen <{m.CAVITIES[index]}> ; a:plane "{plane}" ; a:selectsConstituent <{sub}> .')
        if sub!=m.CAVITIES[index]:
            facts.append(f'<{sub}> a:partOf <{m.CAVITIES[index]}> .')
    def relation(child,predicate,parent):
        facts.append(f'<{root}#{child}> a:{predicate} <{root}#{parent}> .')
    for vesicle in ("telencephalon","diencephalon","mesencephalon","metencephalon","myelencephalon"):
        relation(vesicle,"partOf","cs23-brain")
    for side in ("left","right"):
        relation(f"cs23-lateral-ventricular-recess-{side}","continuousWith","cs23-third-ventricle")
        relation(f"{side}-metanephros","partOf","cs23")
        relation(f"{side}-meckel-cartilage","nativeNeighbourOf","chondrocranium")
        relation(f"{side}-hand-plate","partOf","cs23")
        relation(f"{side}-foot-plate","partOf","cs23")
    relation("cs23-third-ventricle","continuousWith","cs23-cerebral-aqueduct")
    relation("cs23-cerebral-aqueduct","continuousWith","cs23-fourth-ventricle")
    relation("cs23-interatrial-passage","partOf","cs23-septating-four-chamber-pericardial-cardiac-lumen")
    relation("umbilical-primary-loop","containedIn","cs23-umbilical-coelomic-midgut-herniation-lumen")
    relation("cs23-bowel-lumen","containedIn","umbilical-primary-loop")
    for term in terms:
        facts.append(f'<{term["subject"]}> a:{term["predicate"]} <{term["reference"]}> .')
    facts.extend(f'<{root}> dct:references <{url}> .' for url,_ in LITERATURE)
    return rights,"\n".join(facts)+"\n"


def regional_pins():
    atlas=Path("C:/github/anatomy")
    source=atlas/"working/medical-atlas/production-wave-81-dispatch/provisional-active.json"
    doc=json.loads(source.read_bytes())
    rows=next(v for v in doc.values() if isinstance(v,list) and v and "assetId" in v[0])
    selected=next(r for r in rows if r["assetId"]==PRIOR)
    files={key:A.pin(m.support.w79.native_path(atlas/item["path"])) for key,item in selected["files"].items()}
    inspections=[A.pin(atlas/item["path"]) for item in selected["reviews"]]
    assert {k:p["sha256"] for k,p in files.items()}=={k:p["sha256"] for k,p in selected["files"].items()}
    assert [p["sha256"] for p in inspections]==[p["sha256"] for p in selected["reviews"]]
    return {"historicalActiveWave":81,"assetId":PRIOR,"files":files,"reviews":inspections,"selectionSource":A.pin(source)}


def compile():
    C.mkdir(exist_ok=True)
    terms=ontology()
    rights,facts=graph(terms)
    shape=PREFIX+"""a:NamedEmbryonicCavity a sh:NodeShape ; sh:targetClass a:NamedCavity ; sh:property a:TissueParent .
a:TissueParent sh:path a:partOf ; sh:minCount 1 ; sh:maxCount 1 .
a:RegionalSection a sh:NodeShape ; sh:targetClass a:NamedRegionalSection ; sh:property a:NamedLumen .
a:NamedLumen sh:path a:sectionLumen ; sh:minCount 1 ; sh:maxCount 1 .
"""
    manifest=f'''schema: yaml-ld-q42/v2
id: "{m.ASSET}"
copyright: "{A.RIGHTS}"
license: "{A.LICENSE}"
license_iri: "{A.LICENSE_IRI}"
geometry: export/{m.SLUG}.10d
field: export/{m.SLUG}.sdfb
spatial_resolutions: [56,48]
multiscale_strata_l0_l6:
  L0: Native stage-specific geometry and signed cavity boundaries
  L1: Native morphogenesis registration
  L2: Anatomical wall and fluid interfaces
  L3: Outside teaching scope
  L4: Carnegie organ and cartilage morphogenesis
  L5: Outside teaching scope
  L6QuantumPhysics: Outside teaching scope
'''
    docs={"element.n3":PREFIX+rights+facts,"element.shacl.ttl":shape,"rights/authorship.n3":PREFIX+rights,
          "manifest.q42.yaml":manifest,"element.shex":f"PREFIX a: <{NS}>\n<NativeEmbryonicCavity> {{ a:partOf IRI }}\n",
          "partonomy-rules.n3":PREFIX+"{ ?a a:partOf ?b . ?b a:partOf ?c . } => { ?a a:regionalPartOf ?c . } .\n",
          "species.md":"# Late Carnegie embryonic atlas\n\n"+SCOPE+"\n\n"+OPEN+"\n\n"+
          "\n".join(f"- [{label}]({url})" for url,label in LITERATURE)+"\n"}
    for path,body in docs.items():
        A.write_text(C/path,A.HEADER+body)
    historic=regional_pins()
    A.write_json(C/"source-register.json",{**A.RIGHTS_JSON,"golden":A.pin(m.PROD/"anatomy-wave59/limb-wrist-carpal-r2/author.py"),
        "regionalAuthoring":A.pin(Path(m.historic.__file__)),"historicalRegionalPackage":historic,
        "sources":[{"url":url,"label":label} for url,label in LITERATURE],"terminology":terms})
    receipts=[]
    for stem in ("element",m.SLUG):
        vault=C/(stem+".q42")
        if not vault.exists():
            m.W.native(C,["compile","--source",C/"element.n3","--out",vault,"--format","n3"],C/(stem+"-compile.log"))
        observed=[]
        for predicate in sorted({r["predicate"] for r in terms}):
            rows=query(vault,f"SELECT ?s ?o WHERE {{ ?s <{NS}{predicate}> ?o }}")
            values={(r["?s"].strip("<>"),r["?o"].strip("<>")) for r in rows}
            exact={(r["subject"],r["reference"]) for r in terms if r["predicate"]==predicate}
            assert values==exact
            observed.extend((s,predicate,o) for s,o in sorted(values))
        stages=query(vault,f"SELECT ?s WHERE {{ ?s a <{NS}CarnegiePreparation> }}")
        assert {x["?s"].strip("<>") for x in stages}=={m.ASSET+f"#cs{stage}" for stage in m.STAGES}
        sections=query(vault,f"SELECT ?s ?o WHERE {{ ?s <{NS}sectionLumen> ?o }}")
        assert {(r["?s"].strip("<>"),r["?o"].strip("<>")) for r in sections}=={(m.ASSET+"#section-"+k,m.CAVITIES[i]) for k,i in m.TARGETS.items()}
        receipts.append({"vault":A.pin(vault),"terminology":observed,"stages":stages,"sections":sections})
    assert {k:v for k,v in receipts[0].items() if k!="vault"}=={k:v for k,v in receipts[1].items() if k!="vault"}
    A.write_json(C/"semantic-parity.json",{**A.RIGHTS_JSON,"parity":True,"vaults":receipts})


if __name__=="__main__":
    compile()
