# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Ruled anatomy for five distinct late embryonic stages, in display millimetres."""
from concurrent.futures import ThreadPoolExecutor
from importlib.util import module_from_spec, spec_from_file_location
from math import cos, sin, pi, sqrt, hypot, floor
from pathlib import Path
import os
import sys

HERE=Path(__file__).resolve().parent
PROD=HERE.parent.parent

def load(name,path):
    spec=spec_from_file_location(name,path)
    module=module_from_spec(spec)
    sys.path.insert(0,str(path.parent))
    try:
        spec.loader.exec_module(module)
    finally:
        sys.path.pop(0)
    return module

historic=load("w62_embryo",PROD/"anatomy-wave62/embryo-cs14-cs23-r2/author.py")
support=load("w80_embryo_support",PROD/"anatomy-wave80/musc-head-neck-complete-r3/author.py")
A,W=support.A,support.W
W.HERE=HERE
ASSET="urn:qualia:anatomy:medical-atlas:development:embryo:human-embryo-cs19-to-cs23-five-vesicle-brain-chondrocranium-four-chamber-heart-physiological-midgut-herniation-metanephros-and-separated-digit-rays-skl2:r3"
SLUG=ASSET.split(":")[-2]
JOB="EMBRYO-19-23"
PRODUCER="w83-p3-embryo-cs19-cs23-complete"
RUN=HERE/os.environ.get("W83_P3_NATIVE","native-a")
CANON=HERE/"canonical"
WALL=ASSET+"#embryonic-tissue"
NEUTRAL=ASSET+"#unassigned-multiple-compartments"
CAVITIES=tuple(ASSET+"#"+s for s in (
 "cs23-five-vesicle-cerebral-ventricular-neurocoel-lumen",
 "cs23-septating-four-chamber-pericardial-cardiac-lumen",
 "cs23-umbilical-coelomic-midgut-herniation-lumen"))
STAGES={
 19:(17.8,48,.73,.50,.14,.48),
 20:(20.2,51,.81,.64,.32,.62),
 21:(22.8,53,.88,.77,.51,.76),
 22:(25.5,55,.94,.91,.73,.89),
 23:(28.6,57,1.,1.,1.,1.),
}
PLANES=(
 ("midsagittal-cs23-five-vesicle-brain-and-midgut-loop",(1,0,0,0)),
 ("coronal-cs23-four-chamber-heart-and-metanephros",(0,0,1,-.0042)),
 ("axial-cs23-chondrocranium-and-digital-rays",(0,1,0,-.03741)),
)
CUTS={
 "neurocoel":(0,1,0,-.03093),
 "left-atrioventricular":(0,0,1,-.00483),
 "right-atrioventricular":(0,0,1,-.00483),
 "pericardium":(0,1,0,-.01262),
 "umbilical-coelom":(0,0,1,-.0171),
 "chondrocranium":(0,1,0,-.03081),
 "right-hand":(0,0,1,-.01835),
 "left-hand":(0,0,1,-.01835),
 "cardiac-path":(0,1,0,-.01503),
 "cord-path":(0,0,1,-.00735),
 "metanephroi":(0,0,1,.00361),
 "right-foot":(0,0,1,-.01582),
 "left-foot":(0,0,1,-.01582),
}
TARGETS={"neurocoel":0,"left-atrioventricular":1,"right-atrioventricular":1,
         "pericardium":1,"umbilical-coelom":2}
COMPARTMENTS={key:(ASSET+"#cs23-"+key+"-blood-lumen") for key in ("left-atrioventricular","right-atrioventricular")}
COMPARTMENTS["pericardium"]=ASSET+"#cs23-free-pericardial-coelom"

def xyz(values):
    return "["+",".join(A.fmt(v) for v in values)+"]"

def loft(rows,key,rings,caps=True):
    return support.loft(rows,key,[[tuple(.001*v for v in p) for p in ring] for ring in rings],caps)

def merge(rows,key,parts):
    return support.merge(rows,key,list(parts)) if len(parts)>1 else parts[0]

def nested(rows,key,outer,inner):
    return merge(rows,key,(loft(rows,key+"_wall",outer),loft(rows,key+"_cavity",[r[::-1] for r in inner])))

def ring(y,x,z,rx,rz,n=44):
    return [(x+rx*cos(-2*pi*i/n),y,z+rz*sin(-2*pi*i/n)) for i in range(n)]

def ell(cx,cy,cz,rx,ry,rz,n=36,levels=13,relief=0.):
    out=[]
    for k in range(levels):
        q=-.996+1.992*k/(levels-1)
        d=sqrt(1-q*q)
        out.append(ring(cy+ry*q,cx,cz,rx*d*(1+relief*q),rz*d,n))
    return out

def profile(stations,n=36,axis=None):
    rings=[]
    for i,(x,y,z,rx,rz) in enumerate(stations):
        lo=stations[max(i-1,0)]
        hi=stations[min(i+1,len(stations)-1)]
        tangent=support.normal(support.sub(hi[:3],lo[:3]))
        u=support.normal(support.cross(tangent,axis or (0,1,0)))
        v=support.cross(u,tangent)
        rings.append([tuple(p+rx*cos(2*pi*j/n)*a+rz*sin(2*pi*j/n)*b
                      for p,a,b in zip((x,y,z),u,v)) for j in range(n)])
    return rings

def transform(rings,stage):
    crl,_,_,_,_,head=STAGES[stage]
    scale=.94+.06*(stage-19)/4
    return [[(x*scale*(1+(.12*(1-head) if y>26 else 0)),y*scale,z*scale) for x,y,z in r] for r in rings]

def sagittal(keys,n):
    return [[tuple(x*1000 for x in p) for p in r] for r in historic.sagittal_loft(keys,n)]

def brain_profiles(stage):
    # Cerebral hemispheric recess, third ventricle, aqueduct, then rostral and caudal fourth ventricle.
    keys=((10.31,3.38,.38,.36),(10.44,2.92,.75,.53),(10.43,2.30,.43,.75),
          (10.18,1.66,.42,.77),(9.86,1.16,.41,.61),(9.53,.70,.63,.51),
          (9.24,.32,.42,.47),(8.83,.09,.53,.45),(8.35,-.22,.34,.30),
          (7.95,-.53,.36,.32),(7.58,-.67,.74,.53),(7.16,-.83,.81,.49),
          (6.62,-1.03,.53,.34),(6.10,-1.18,.30,.23),(5.67,-1.26,.37,.34))
    scale=STAGES[stage][2]
    inner=tuple((y,z,rx*(.84+.16*scale),rz) for y,z,rx,rz in keys)
    outer=tuple((y,z,rx+.31+(i<5)*.88,rz+.32) for i,(y,z,rx,rz) in enumerate(inner))
    outer=((10.27,4.09,.38,.38),*outer,(4.87,-1.39,.33,.30))
    return transform(sagittal(outer,64),stage),transform(sagittal(inner,64),stage)

def brain_mesh(rows,stage,prefix):
    outer,inner=brain_profiles(stage)
    # Paired side ports at the forebrain meet the median third ventricular channel.
    head=STAGES[stage][5]
    branches=[]
    for side in (-1,1):
        points=((side*3.39,40.41,8.12,.63,.64),(side*3.35,40.20,7.83,.83,.89),
                (side*3.15,40.10,7.30,.82+.12*head,.91),
                (side*2.85,40.21,6.74,.59,.58),(side*2.57,40.38,6.02,.42,.43))
        extension=transform(profile(points,22,(0,1,0)),stage)
        start=27 if side<0 else 59
        branches.append((3,64-(start+10)-1,10,[r[::-1] for r in extension]))
    cavity=opening_loft(rows,prefix+"_paired_ventricular_surface",[r[::-1] for r in inner],branches)
    wall=loft(rows,prefix+"_regional_brain_tissue",outer)
    return merge(rows,prefix+"_ventricular_wall",(wall,cavity))


def myocardium(stage):
    stretch=1-.10*(1-STAGES[stage][-1])
    inner=[]
    for side in (1,-1):
        # Atrium above the atrioventricular constriction; ventricle below and further anterior.
        left=side==1
        stations=((6.0,side*2.5,4.1,.84,.67),(7.1,side*2.8,4.35,1.01,.76),
                  (8.7,side*2.97,4.35,1.74,1.12),(10.3,side*2.90,4.38,1.78,1.30),
                  (11.6,side*2.66,4.24,1.08,.80),(12.65,side*2.43,4.05,.74,.56),
                  (13.35,side*2.47,3.89,.94,.72),(14.25,side*2.72,3.67,1.58,1.08),
                  (15.9,side*2.76,3.62,1.72,1.09),(17.5,side*2.61,3.51,1.30,.82),
                  (18.65,side*2.36,3.44,.77,.62))
        inner.append([ring(y*stretch,x+(.18 if left else 0),z,rx,rz,28) for y,x,z,rx,rz in stations])
    outer=[ring(y*stretch,0,z,rx,rz,64) for y,z,rx,rz in (
       (4.35,4.1,.70,.65),(5.2,4.15,3.6,1.70),(6.65,4.15,4.9,2.25),
       (8.7,4.2,5.40,2.26),(10.7,4.10,5.39,2.20),(12.5,3.89,4.72,2.00),
       (14.30,3.70,5.29,2.16),(16.34,3.58,5.46,2.10),(18.45,3.49,4.4,1.68),
       (19.65,3.3,3.2,1.2),(20.35,3.2,.65,.47))]
    sac_outer=ell(0,12.42,3.7,7.35,10.+(.85 if stage==19 else 0),4.56,64,21)
    sac_inner=ell(0,12.42,3.7,6.57,9.54+(.79 if stage==19 else 0),3.79,64,21)
    return tuple(transform(p,stage) for p in (outer,*inner,sac_outer,sac_inner))

def connected_heart(rows,stage,prefix,lv,rv):
    """Build actual interatrial patency and the early transient ventricular communication."""
    # Stage-specific septal progression: the older two ventricular sides stay distinct;
    # the atrial communication remains as a narrow offset passage.
    specs={7:4 if stage<22 else 3}
    if stage==19:
        specs[3]=4
    seams_left={}
    seams_right={}
    leftports=[(station,13-length//2,length,None) for station,length in specs.items()]
    rightports=[(station,(12-(start+length))%28,length,None) for station,start,length,_ in leftports]
    left=opening_loft(rows,prefix+"_left_cardiac",[r[::-1] for r in lv],leftports,seams_left,.47)
    right=opening_loft(rows,prefix+"_right_cardiac",[r[::-1] for r in rv],rightports,seams_right,.47)
    bridges=[]
    for level in specs:
        # Both portal boundaries face out of their parent wall. Reverse one for the shared loft.
        a=seams_left[level][::-1]
        b=seams_right[level]
        k=specs[level]+1
        b=b[k:]+b[:k]
        bridges.append(loft(rows,prefix+f"_cardiac_patency_{level}",[a,b],False))
    return merge(rows,prefix+"_connected_cardiac_lumen",(left,right,*bridges))


def cord(stage):
    adv=STAGES[stage][5]
    cord_outer=[]; coelom=[]
    for loops,diameters in ((cord_outer,((4.2,5.7),(7,7),(8.3,7.8),(8.7,7.95),(8.1,7.2),(6.9,6.15),(2.9,3.0),(1.15,1.06))),
                           (coelom,((2.9,2.35),(6.5,6.1),(7.10,6.58),(7.34,6.60),(6.84,6.),(5.29,4.86),(1.22,1.2)))):
        stations=(5.1,7.5,10.8,15.5,20.6,24.8+1.5*adv,28.8+1.8*adv,30.1+1.8*adv)
        if loops is coelom:
            stations=(5.8,7.85,10.85,15.5,20.6,24.5+1.5*adv,28.2+1.8*adv)
        for z,(rx,ry) in zip(stations,diameters):
            loops.append([(rx*cos(2*pi*i/72),-5.25+ry*sin(2*pi*i/72),z) for i in range(72)])
    # Primary loop and paired secondary turns, kept distinct from cord coelom.
    pts=[(-2.1,1.30,7.0),(-2.9,1.30,8.6),(-3.62,1.22,11.5),
         (-3.78,1.40,14.5),(-3.52,1.76,17.0),(-3.25,2.00,19.15)]
    for i in range(1,14):
        angle=pi*i/14
        pts.append((-3.25*cos(angle),1.2+.8*cos(angle)+.55*sin(2*angle),19.15+4.9*sin(angle)))
    pts.extend(((3.25,.40,19.15),(3.6,.07,16.4),(3.8,-.24,13.4),(3.15,-.47,10.5),
                (2.2,-.53,7.4)))
    samples=[(x,y-5.25,z-(1-adv)*max(0,z-10)*.25,.97,.86) for x,y,z in pts]
    inner=[(x,y,z,r1-.39,r2-.34) for x,y,z,r1,r2 in samples]
    return tuple(transform(p,stage) for p in (cord_outer,coelom,profile(samples,32),profile(inner,32)))

def tube_wall(rows,key,outer,inner):
    parts=(loft(rows,key+"_outer",outer,False),
           loft(rows,key+"_inner",[r[::-1] for r in inner],False),
           loft(rows,key+"_start",([p for p in inner[0]],outer[0]),False),
           loft(rows,key+"_finish",(outer[-1],[p for p in inner[-1]]),False))
    return merge(rows,key,parts)

def core(rows,stage):
    prefix=f"cs{stage}"
    brain=brain_profiles(stage)
    heart,lv,rv,sac,peri=myocardium(stage)
    cwall,coel,bwall,bowel=cord(stage)
    parts={
       "neurocoel": brain_mesh(rows,stage,prefix),
       "connected-blood":connected_heart(rows,stage,prefix,lv,rv),
       "myocardium":loft(rows,prefix+"_myocardium",heart),
       "pericardium":nested(rows,prefix+"_pericardium",sac,peri),
       "cord":nested(rows,prefix+"_cord",cwall,coel),
       "bowel":tube_wall(rows,prefix+"_midgut",bwall,bowel),
    }
    return parts

def opening_loft(rows,name,primary,ports,open_seams=None,cap_depth=1.7,distal_open=None):
    """Loft an oriented closed wall with separately charted native branch collars."""
    groups={}
    for level,start,length,extension in ports:
        groups.setdefault(level,[]).append((start%len(primary[0]),length,extension))
    pieces=[]
    n=len(primary[0])
    def collapsed(key,a,b):
        temporary=loft(rows,name+key+"_raw",[a,b],False)
        rows.append(f'let {name}{key}=capability.invoke("hypermedia.manifold.realize_instances",{{instances:{{prototype:{temporary},points:[[0,0,0]]}}}});')
        pieces.append(name+key)
    def center(ring,shift=(0,0,0)):
        return tuple(sum(p[i] for p in ring)/len(ring)+shift[i] for i in range(3))
    collapsed("_root",[center(primary[0],tuple(cap_depth*v for v in support.normal(support.sub(center(primary[0]),center(primary[1])))))]*n,primary[0])
    collapsed("_tip",primary[-1],[center(primary[-1],tuple(cap_depth*v for v in support.normal(support.sub(center(primary[-1]),center(primary[-2])))))]*n)
    cursor=0
    for level,group in sorted(groups.items()):
        if level>cursor:
            pieces.append(loft(rows,name+f"_lower_{level}",primary[cursor:level+1],False))
        r0,r1=primary[level:level+2]
        for num,(start,length,extension) in enumerate(group):
            indices=[i%n for i in range(start,start+length+1)]
            portal=[r1[i] for i in indices]+[r0[i] for i in reversed(indices)]
            if extension is None:
                open_seams[level]=portal
                continue
            # Select a cyclic phase while preserving collar orientation on both seam edges.
            native_end=extension[-1]
            phase=min(range(len(portal)),key=lambda k:sum(sum((u-v)**2 for u,v in zip(a,b))
                      for a,b in zip(native_end,portal[k:]+portal[:k])))
            portal=portal[phase:]+portal[:phase]
            pieces.append(loft(rows,name+f"_branch_{level}_{num}",[*extension,portal],False))
            if distal_open is not None and (level,start) in distal_open:
                distal_open[level,start]=extension[0]
            else:
                collapsed(f"_branch_cap_{level}_{num}",[center(extension[0])]*len(portal),extension[0])
        group=sorted(group)
        for num,(start,length,_) in enumerate(group):
            after=start+length
            before=group[(num+1)%len(group)][0]+(n if num==len(group)-1 else 0)
            indices=[i%n for i in range(after,before+1)]
            lower=[r0[i] for i in indices]
            upper=[r1[i] for i in indices]
            collapsed(f"_band_{level}_{num}",[lower[0],*lower,lower[-1],lower[0]],
                      [lower[0],*upper,lower[-1],lower[0]])
        cursor=level+1
    if cursor<len(primary)-1:
        pieces.append(loft(rows,name+"_upper",primary[cursor:],False))
    return merge(rows,name,pieces)


def rephase(rings,count):
    out=[]
    for r in rings:
        q=[]
        for i in range(count):
            t=i*len(r)/count
            k=floor(t)
            f=t-k
            q.append(tuple(x*(1-f)+y*f for x,y in zip(r[k],r[(k+1)%len(r)])))
        out.append(q)
    return out


def body_profiles(stage):
    rise=STAGES[stage][2]
    # Native crown, forehead, occiput, neck, thorax, abdomen, pelvis and caudal point.
    outerdata=((-22.+rise,0,-2.5,1.52,1.61),(-14.5-3.7*rise,0,-1.9,4.0,4.5),
       (-14.0,0,-1.65,7.2,6.2),(-10.0,0,-1.5,9.8,7.45),(-.25,0,-1.6,11.10,8.65),
       (2.,0,-.1,11.15,10.0),(6.8,0,-.1,11.15,11.4),
       (11.4,0,-.25,11.2,12.3),(16.6,0,-.30,10.65,12.1),
       (21.,0,-1.15,10.25,11.8),(24.5,0,-.65,11.35,11.75),(27.5,0,.3,12.1,13.6),
       (31.3,0,.80,14.30,15.5),(36.0,0,2.05,15.0,16.1),
       (41.3,0,2.15,14.75,17.00),(45.9,0,2.3,11.3,14.3),
       (49.45,0,2.85,7.8,9.2),(51.5,0,3.,4.50,5.3),(52.45,0,3.3,1.5,1.52))
    # Same station order retains both actual layers and their nested walled umbilical neck.
    inside=[(y,x,z,max(.25,rx-1.15),max(.25,rz-1.10)) for y,x,z,rx,rz in outerdata[1:-1]]
    inside[0]=(-16.4,0,-1.75,3.0,3.05)
    inside[2]=(-8.9,0,-1.50,8.55,5.65)
    inside[3]=(-1.35,0,-1.60,9.80,6.83)
    inside[-1]=(50.0,0,2.95,3.95,4.6)
    return (transform([ring(y,x,z,rx,rz,72) for y,x,z,rx,rz in outerdata],stage),
            transform([ring(y,x,z,rx,rz,72) for y,x,z,rx,rz in inside],stage))


def kidney(rows,stage,sign):
    progress=STAGES[stage][2]
    # Metanephric tissue moves from pelvis towards lumbar dorsal wall and rotates medially.
    center=(sign*5.3,-7.1+7.6*progress,-3.6)
    source=ell(*center,2.42,3.90,2.37,44,17,.13)
    shaped=[]
    for r in source:
        shaped.append([(x+sign*.73*max(0,1-abs(y-center[1])/2.7)*max(0,(center[0]-x)*sign/2.42)**3,
                        y,z+.17*(y-center[1])*sign) for x,y,z in r])
    return loft(rows,f"cs{stage}_metanephros_{sign>0}",transform(shaped,stage))


def cartilage(rows,stage):
    result=[]
    for side in (-1,1):
        data=((side*6.2,27.0,4.9,.47,.55),(side*7.3,27.5,6.2,.55,.60),
              (side*7.1,28.95,7.4,.63,.51),(side*8.3,30.5,7.6,.55,.45),
              (side*9.4,31.6,6.9,.34,.33))
        result.append(loft(rows,f"cs{stage}_meckel_{side>0}",transform(profile(data,36, (0,0,1)),stage)))
    floor=((0.,23.4,-4.2,.7,1.15),(0,24.4,-4.3,3.8,1.42),(0,26.2,-4.1,5.45,1.13),
       (0,28.5,-3.8,5.4,.90),(0,30.15,-3.7,5.1,.78),(0,31.55,-3.18,3.2,.68),
       (0,32.1,-2.93,.78,.32))
    result.append(loft(rows,f"cs{stage}_chondrocranial_base",transform([ring(y,x,z-4.3,rx,rz*.80) for x,y,z,rx,rz in floor],stage)))
    return result


def appendage(rows, stage, sign, leg):
    upper,lower=STAGES[stage][3:5]
    mature=lower if leg else upper
    if leg:
        # Flexed hip and knee; distal foot plate turns more medially at the later stages.
        origins=((10.2,-7.4,-.2),(15.6,-8.1,.25),(16.4,-15.1,3.8),
                 (17.5,-19.4,5.75),(16.75,-23.,8.45),(15.7,-25.,10.45),(15.1,-26.7,12.3))
        radii=((2,2),(3.35,2.57),(3.05,2.3),(2.35,1.85),(1.91,1.38),(2.22,1.37),(1.69,.87))
    else:
        origins=((10.8,15.5,.15),(15.6,17.15,.28),(17.8,8.9,2.26),
                 (18.75,4.75,5.75),(17.7,2.9,9.42),(16.15,2.9,13.05),(14.8,2.5,15.2))
        radii=((2.1,2),(2.85,2.63),(2.75,2.40),(2.39,2.05),(1.68,1.36),(2.30,1.35),(1.78,.80))
    growth=.72+.28*mature
    positions=[(sign*(origins[0][0]+(x-origins[0][0])*growth),
                origins[0][1]+(y-origins[0][1])*growth,z*growth)
               for x,y,z in origins]
    if sign<0:
        phases=-1
    else:
        phases=1
    track=[(*p,*r) for p,r in zip(positions,radii)]
    arms=profile(track,34,(0,1,0))
    # Distal radiating digital contour. The valleys move proximally and the digit lengths
    # diverge between CS19 and CS23. A thin retained web is deliberately stage-dependent.
    tangent=support.normal(support.sub(positions[-1],positions[-2]))
    origin=tuple(p+(2.48+(.18 if stage==20 and leg else 0))*t for p,t in zip(positions[-1],tangent))
    lateral=support.normal(support.cross(tangent,(0,0,1)))
    dorsal=support.cross(lateral,tangent)
    spread=3.0 if not leg else 2.65
    lengths=(1.82,2.94,3.91,3.52,2.45) if not leg else (2.84,2.65,2.27,1.91,1.49)
    from math import exp
    center=tuple(p+.1*t for p,t in zip(origin,tangent))
    angles=(-.91,-.48,0.,.48,.91)
    contour=[]
    for i in range(48):
        angle=2*pi*(i/48-.5)
        rr=1.75+.18*cos(angle)
        rr+=sum((length*.88*mature+.33)*exp(-.5*((angle-alpha)/(.22-.098*mature))**2)
                for length,alpha in zip(lengths,angles))
        u,v=rr*sin(angle),rr*cos(angle)
        contour.append((u,v))
    def location(u,v,d,scale=1.):
        return tuple(p+scale*(a*u+b*v)+c*d for p,a,b,c in zip(center,lateral,tangent,dorsal))
    side="left" if sign>0 else "right"
    limb_name="foot" if leg else "hand"
    name=f"cs{stage}_{side}_{limb_name}"
    distal=[[location(u,v,depth,factor) for u,v in contour] for depth,factor in 
            ((-.82,.63),(-.77,.82),(-.64,1.),(.64,1.),(.77,.82),(.82,.63))]
    hand=loft(rows,name+"_outline",transform(distal,stage))
    cartilages=[]
    for i,length in enumerate(lengths):
        alpha=angles[i]
        ray=tuple(u*sin(alpha)+v*cos(alpha) for u,v in zip(lateral,tangent))
        radius_direction=tuple(a+b*.1 for a,b in zip(center,dorsal))
        prox=.48
        dist=1.65+.82*length*mature
        split=prox+(dist-prox)*.56
        mid=split+.115
        for idx,(begin,end,radius) in enumerate(((prox,split-.115,.13),(mid,dist-.27,.13))):
            p0=tuple(p+begin*a for p,a in zip(radius_direction,ray))
            p1=tuple(p+end*a for p,a in zip(radius_direction,ray))
            data=[(*tuple(a+(b-a)*f for a,b in zip(p0,p1)),radius*r,radius*r)
                  for f,r in ((0.,.54),(.24,1.),(.74,.93),(1.,.54))]
            cartilages.append(loft(rows,f"{name}_digit{i}_cartilage{idx}",transform(profile(data,14,dorsal),stage)))
        p0=tuple(p+(split-.068)*a for p,a in zip(radius_direction,ray))
        p1=tuple(p+(split+.068)*a for p,a in zip(radius_direction,ray))
        cartilages.append(loft(rows,f"{name}_digit{i}_interzone",transform(profile(
            [(*p0,.116,.116),(*p1,.116,.116)],14,dorsal),stage)))
    geometry=transform([r[::-1] for r in distal],stage)
    seam={}
    opened=opening_loft(rows,name+"_linked_palm",geometry,[(2,39,16,None)],seam,cap_depth=.73)
    return transform(arms,stage),hand,tuple(cartilages),opened,seam[2]


def full_stage(rows,stage):
    parts=core(rows,stage)
    prefix=f"cs{stage}"
    shell=body_profiles(stage)
    del parts["cord"]
    cord_outer,cord_inside,*_=cord(stage)
    shell_outer,shell_inside=shell
    external_pending=[r[::-1] for r in cord_outer[2:][::-1]]
    interior_pending=[r[::-1] for r in cord_inside[2:][::-1]]
    external=[(3,46,16,rephase(external_pending,34))]
    distal_seams={}
    linked=[]
    for side in (-1,1):
        for leg in (False,True):
            long,distal,interzones,opened,portal=appendage(rows,stage,side,leg)
            base=35 if side<0 else 71
            idx=8 if not leg else 3
            heading=base-8
            # The branch is authored distal to proximal to preserve exact hole edge pairing.
            branch=long[1:][::-1]
            label=("left" if side>0 else "right")+("-foot" if leg else "-hand")
            external.append((idx,heading,16,branch))
            distal_seams[idx,heading]=None
            linked.append((label,(idx,heading),opened,portal))
            if os.environ.get("W83_LINKED","")=="1":
                parts[label]=merge(rows,distal+"_interzones",interzones)
            else:
                parts[label]=merge(rows,distal+"_with_interzones",(distal,*interzones))
    interior=[(2,48,12,rephase(interior_pending,26))]
    connectors=distal_seams if os.environ.get("W83_LINKED","")=="1" else None
    wall=opening_loft(rows,prefix+"_body_and_cord",shell_outer,external,distal_open=connectors)
    if connectors is not None:
        attached=[]
        for label,index,opened,portal in linked:
            end=connectors[index]
            # The ring is the start of its body branch. Its outer connection inherits
            # the same order when it is used as the end of the wrist collar.
            portal=portal[::-1]
            phase=min(range(len(end)),key=lambda k:sum(sum((u-v)**2 for u,v in zip(a,b))
                      for a,b in zip(portal,end[k:]+end[:k])))
            aligned=end[phase:]+end[:phase]
            collar=loft(rows,prefix+"_"+label.replace("-","_")+"_carpal_tarsal_collar",[portal,aligned],False)
            attached.extend((opened,collar))
        wall=merge(rows,prefix+"_body_with_distal_limbs",(wall,*attached))
    reversed_interior=[(level,72-(start+length)-1,length,[r[::-1] for r in extension])
                       for level,start,length,extension in interior]
    inner=opening_loft(rows,prefix+"_body_and_cord_inner",[r[::-1] for r in shell_inside],reversed_interior)
    parts["body"]=wall
    parts["body-inner"]=inner
    parts["metanephros-r"]=kidney(rows,stage,-1)
    parts["metanephros-l"]=kidney(rows,stage,1)
    parts["cartilage"]=merge(rows,prefix+"_cartilage",cartilage(rows,stage))
    return parts



def compile_mesh(rows,scope,mesh):
    key=scope.replace("-","_").replace("/","_")
    rows.append(f'let {key}_asset=capability.invoke("hypermedia.manifold.compile_10d",{{mesh:{mesh},entity_iri:"{ASSET}#{scope.rsplit("/",1)[-1]}"}});')
    return key+"_asset"

def probe(stage):
    rows=support.draft()
    parts=full_stage(rows,stage)
    entries={name+".10d":compile_mesh(rows,name,mesh) for name,mesh in parts.items()}
    mesh=merge(rows,"registered_core",tuple(parts.values()))
    entries["core.10d"]=compile_mesh(rows,"core",mesh)
    return W.produce(RUN/f"probe-{stage}",A.file_bank(rows,entries))

def primary_rig(rows):
    joints=[("late-embryonic-cs23-frame",None)]
    anchors=[]
    for scope,label,xyzmm in (
        ("telencephalon","forebrain-landmark",(3.25,40.0,8.2)),
        ("diencephalon","third-ventricle-landmark",(0,38.1,3.1)),
        ("mesencephalon","midbrain-aqueduct-landmark",(0,33.4,-.9)),
        ("metencephalon","rostral-fourth-ventricle-landmark",(0,29.6,-2.8)),
        ("myelencephalon","caudal-fourth-ventricle-landmark",(0,25.6,-4.2)),
        ("left-ventricle","left-ventricle-pole",(3.1,9.2,4.35)),
        ("right-ventricle","right-ventricle-pole",(-2.9,9.2,4.35)),
        ("umbilical-primary-loop","umbilical-primary-loop-turn",(0.,-4.05,24.)),
        ("right-metanephros","right-metanephros-hilum",(-4.5,.5,-3.6)),
        ("left-metanephros","left-metanephros-hilum",(4.5,.5,-3.6)),
        ("right-hand-plate","right-digital-interzone",(-12.8,2.65,18.25)),
        ("left-hand-plate","left-digital-interzone",(12.8,2.65,18.25)),
        ("right-foot-plate","right-pedal-interzone",(-14.8,-28.3,15.5)),
        ("left-foot-plate","left-pedal-interzone",(14.8,-28.3,15.5))):
        joints.append((scope,0))
        anchors.append((label,len(joints)-1,tuple(.001*v for v in xyzmm)))
    joints.extend((c,0) for c in CAVITIES)
    specs=[]
    for label,root in joints:
        iri=label if label.startswith("urn:") else ASSET+"#"+label
        parent="" if root is None else f"parent:{root},"
        specs.append(f'{{iri:"{iri}",{parent}swing_twist_rad:[0.2,0.2,-0.1,0.1],solver_regime:0,epistemic_tier:6,observation_method:0,confidence_q8:158,flags:0,provenance_assertion_idx:0}}')
    closures=[]
    for label,i,position in anchors:
        closes=xyz(position)
        closures.append(f'{{iri:"{ASSET}#{label}",joint_a:0,joint_b:{i},closure_type:0,anchor_a_m:{closes},anchor_b_m:{closes},stiffness_n_m:7.5,damping_n_s_m:0.34,rest_angle_rad:0.0,tolerance_m:0.0001,provenance_word:0}}')
    rows.append('let rigged=capability.invoke("hypermedia.kinetics.compile_skl2_rig",{source:sealed.asset,joints:['+
                ",".join(specs)+'],loop_closures:['+",".join(closures)+']});')


def crop_closure(rows,stage):
    # Use exactly the three mid-cord ring levels and actual bowel; terminal closures are far from the pick.
    outer,inner,bowel,inside=cord(stage)
    native_cord=nested(rows,"regional_umbilical_wall",outer[2:7],inner[2:7])
    native_bowel=loft(rows,"regional_intact_midgut_outer",bowel)
    return merge(rows,"registered_umbilical_coelom",(native_cord,native_bowel))


def stem(scope):
    return SLUG if scope=="whole" else scope+"-registered"


def field(scope):
    rows=support.draft()
    stage=23
    wall=WALL
    cavity=NEUTRAL
    region=None
    if scope=="whole":
        parts=full_stage(rows,stage)
        mesh=merge(rows,"whole_cs23",tuple(parts.values()))
        planes=PLANES
    elif scope=="neurocoel":
        mesh=brain_mesh(rows,stage,"local_brain")
        cavity=CAVITIES[0]
        region=((-8,23,-7),(8,36,7))
    elif scope in ("left-atrioventricular","right-atrioventricular","pericardium"):
        heart,lv,rv,sac,peri=myocardium(stage)
        exterior=loft(rows,"cardiac_shape",heart)
        if scope=="pericardium":
            sac=nested(rows,"pericardial_tissue",sac,peri)
            mesh=merge(rows,"selected_free_pericardial_recess",(sac,exterior))
        else:
            contour=lv if scope.startswith("left") else rv
            lumen=loft(rows,"atrioventricular_free_blood",[r[::-1] for r in contour])
            mesh=merge(rows,"selected_atrioventricular_pair",(exterior,lumen))
        cavity=CAVITIES[1]
        if scope=="pericardium":
            region=((-7.6,8.7,-.6),(7.6,16.4,8.))

    elif scope=="umbilical-coelom":
        mesh=crop_closure(rows,stage)
        cavity=CAVITIES[2]
    elif scope=="cardiac-path":
        heart,lv,rv,_,_=myocardium(stage)
        mesh=merge(rows,"cardiac_route_wall",(
            loft(rows,"route_myocardial_outer",heart),connected_heart(rows,stage,"native_route",lv,rv)))
        region=((-5.1,5.8,2.),(5.1,19.5,6.25))
    elif scope=="cord-path":
        components=full_stage(rows,stage)
        mesh=merge(rows,"native_umbilical_body_ostium",(components["body"],components["body-inner"],components["bowel"]))
        region=((-9.5,-14.,2.5),(9.5,2.0,24.3))
    else:
        parts=full_stage(rows,stage)
        if scope=="metanephroi":
            mesh=merge(rows,"registered_metanephroi",(parts["metanephros-r"],parts["metanephros-l"]))
        else:
            mesh=parts["cartilage"] if scope=="chondrocranium" else parts[scope]
            if scope.endswith(("hand","foot")):
                if scope.endswith("hand"):
                    region=((10.8,-.98,17.5),(13.9,4.45,19.6))
                else:
                    region=((11.15,-31.24,14.31),(17.,-28.12,16.82))
                if scope.startswith("right"):
                    low,high=region
                    region=((-high[0],low[1],low[2]),(-low[0],high[1],high[2]))
    if scope!="whole":
        planes=((scope,CUTS[scope]),)
    bounds="" if region is None else ",refinement_bounds:["+ ",".join(xyz(tuple(v*.001 for v in p)) for p in region)+"]"
    rows.append(f'let sealed=capability.invoke("hypermedia.manifold.seal_sdf_brick_10d",{{mesh:{mesh},entity_iri:"{ASSET}",wall_iri:"{wall}",lumen_iri:"{cavity}",resolution:{56 if scope=="whole" else 48},padding:0.0014,narrow_band_voxels:4.0{bounds}}});')
    asset="sealed.asset"
    if scope=="whole":
        primary_rig(rows)
        asset="rigged.container_10d"
    entries={stem(scope)+".10d":asset,stem(scope)+".sdfb":"sealed.field"}
    for i,(name,plane) in enumerate(planes):
        rows.append(f'let cut_{i}=capability.invoke("hypermedia.manifold.configure_interactive_cutaway",{{source:{asset},plane_abcd:{xyz(plane)}}});')
        entries["sections/"+name+".json"]=f"cut_{i}.descriptor"
    return W.produce(RUN/("field-"+scope),A.file_bank(rows,entries))


SCOPES=tuple(CUTS)

if __name__=="__main__":
    with ThreadPoolExecutor(max_workers=3) as pool:
        if sys.argv[1:2]==["field"]:
            result=pool.map(field,sys.argv[2:] or SCOPES)
        else:
            result=pool.map(probe,map(int,sys.argv[1:] or ["23"]))
        for output in result:
            print(output,flush=True)
