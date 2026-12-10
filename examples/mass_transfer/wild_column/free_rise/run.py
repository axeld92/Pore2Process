"""Prepare and run the freely rising water cases. No oxygen measurement enters these inputs."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import json
import math
import os
import shutil
import subprocess
from .. import run as base

HERE=Path(__file__).resolve().parent
OUT=base.OUT/"free_rise"
BUILD=base.BUILD.parent/"free_rise"
TARGET=base.conditions()[1]
EPS=TARGET["gas_fraction"]
D=TARGET["diameter_m"]
WATER=(D,993.3,6.96e-7,.07005,1.138,1.90e-5)
ROOM=(D,998.3,1.014e-6,.0728,1.205,1.81e-5)
TARBALL_URL="https://basilisk.fr/basilisk/basilisk.tar.gz"
TARBALL_SHA="ab82d30e2825e9632580b7870e6be390fab656962a1667ccc0baac27d36261a5"

def build_carrier():
    BUILD.mkdir(parents=True,exist_ok=True)
    tar=Path(os.environ.get("BASILISK_TARBALL",str(BUILD/"basilisk.tar.gz"))).expanduser().resolve()
    if not tar.exists():
        subprocess.run(["curl","-fLsS",TARBALL_URL,"-o",str(tar)],check=True)
    if base.sha(tar)!=TARBALL_SHA:
        raise ValueError("Basilisk tarball differs from the version used for this study")
    src=BUILD/"basilisk/src"
    if not src.exists():subprocess.run(["tar","-xzf",str(tar)],cwd=BUILD,check=True)
    env={**os.environ,"BASILISK":str(src),"PATH":str(src)+":"+os.environ["PATH"]}
    if not (src/"qcc").exists():
        shutil.copy2(src/"config.osx",src/"config")
        subprocess.run(["make","-C","ast","-j4"],cwd=src,env=env,check=True)
        subprocess.run(["make","qcc","-j4"],cwd=src,env=env,check=True)
    shutil.copy2(HERE/"carrier.c",BUILD/"carrier.c")
    for mode,grid,flags in [("axi","quadtree",[]),("3d","multigrid3D",["-fopenmp"])]:
        e=dict(env)
        if flags:e["CC99"]=os.environ.get("BASILISK_OPENMP_CC","/opt/homebrew/bin/gcc-15")+" -std=gnu99 -D_DARWIN_C_SOURCE"
        with (BUILD/("compile_"+mode+".log")).open("w") as log:
            subprocess.run([str(src/"qcc"),"-O3" if flags else "-O2",*flags,"-disable-dimensions","-DCASE3D="+str(int(mode=="3d")),
                            "-grid="+grid,"carrier.c","-o","carrier_"+mode,"-lm"],cwd=BUILD,env=e,stdout=log,stderr=subprocess.STDOUT,check=True)

def case(name):
    # Axis is x throughout. Dimensioned material inputs are independent of the speed results.
    if name.startswith("axi"):
        _,kind,lev=name.split("_")
        if kind not in ("room","wild","small","rest"):raise ValueError("Unknown isolated case "+kind)
        props=(*((.00072,) if kind=="small" else (D,)),*ROOM[1:]) if kind in ("room","small") else WATER
        return dict(mode="axi",lev=int(lev),props=props,grav=int(kind!="rest"),width=32.,end=8.,
                    interval=.125,frame=1.,centres=[[3.,0.,0.,.5]])
    prefix,kind,lev=name.split("_")
    if prefix!="v" or kind not in ("inline","stagger","side","mixed","mixshort","dense","dilute","dilroom","rest"):raise ValueError("Unknown three-dimensional case "+name)
    count=2 if kind in ("inline","stagger","side","mixed","mixshort") else 1
    props=ROOM if kind=="dilroom" else WATER
    width=(count*math.pi/(6*EPS))**(1/3) if not kind.startswith("dil") else 5.4
    if count==1: centres=[[.25,.5,.5,.5]]
    elif kind=="inline":centres=[[.25,.501,.5,.5],[.75,.499,.5,.5]]
    elif kind=="side":centres=[[.25,.25,.5,.5],[.25,.75,.5,.5]]
    else:centres=[[.25,.31,.46,.5],[.75,.69,.54,.5]]
    if kind in ("mixed","mixshort"):
        # Two size classes with the same d32 and overall holdup as the primary pair.
        s1,s2=.65,1.15
        scale=(s1*s1+s2*s2)/(s1**3+s2**3)
        s1*=scale;s2*=scale;width=((s1**3+s2**3)*math.pi/(6*EPS))**(1/3)
        centres[0][3]=s1/2;centres[1][3]=s2/2
    for c in centres:
        for j in range(3):c[j]*=width
    return dict(mode="3d",**({"cells":int(lev[1:]),"lev":int(lev[1:])} if lev.startswith("n") else {"lev":int(lev)}),props=props,grav=int(kind!="rest"),width=width,end=(3. if kind=="mixshort" else 4.),interval=.0625,
                frame=.125,centres=centres)

def write_config(c,p):
    args=[c["lev"],len(c["centres"]),c["width"],c["end"],c["interval"],c["frame"],c["grav"],*c["props"]]
    p.write_text(" ".join(map(str,args))+"\n"+"".join(" ".join(map(str,r))+"\n" for r in c["centres"]))

def execute(name,threads=2):
    c=case(name);folder=OUT/name;folder.mkdir(exist_ok=True,parents=True)
    write_config(c,folder/"case.in")
    ident={"case":c,"carrier_sha256":base.sha(HERE/"carrier.c"),"basilisk_sha256":TARBALL_SHA}
    if "cells" in c:ident["mesh_adapter_sha256"]=base.sha(HERE/"sized.py")
    stamp=folder/"completed.json"
    if stamp.exists() and json.loads(stamp.read_text())==json.loads(json.dumps(ident)):return
    with (folder/"run.log").open("w") as log:
        r=subprocess.run([str(BUILD/("carrier_"+c["mode"]+("_sized" if "cells" in c else ""))),"case.in"],cwd=folder,
                         env={**os.environ,"OMP_NUM_THREADS":str(threads)},stdout=log,stderr=subprocess.STDOUT)
    if r.returncode:
        raise RuntimeError(name+" failed: "+(folder/"run.log").read_text()[-1200:])
    last=float((folder/"history.dat").read_text().splitlines()[-1].split()[0])
    if abs(last-c["end"])>.001:raise ValueError(name+" did not reach its endpoint")
    base.write(stamp,ident)
    print(name,"complete",flush=True)

def main():
    a=argparse.ArgumentParser(description=__doc__);a.add_argument("names",nargs="*")
    a.add_argument("--build",action="store_true");a.add_argument("--workers",type=int,default=2);a.add_argument("--threads",type=int,default=2)
    ns=a.parse_args()
    if ns.build:build_carrier()
    if ns.names:
        with ThreadPoolExecutor(ns.workers) as ex:list(ex.map(lambda name:execute(name,ns.threads),ns.names))

if __name__=="__main__":main()
