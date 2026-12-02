"""Build the isolated OpenMP carrier and record physical-time midplane histories."""
import argparse
import json
import os
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
import subprocess
from time import perf_counter
from uuid import uuid4

import numpy as np

from pore2process_demo.io import sha, write_json
from pore2process_demo.paths import ROOT
from pore2process_demo.runtime.openlb import OPENLB, verify_vendor

HERE = Path(__file__).resolve().parent
ORIGINAL = HERE.parent/"openlb"/"carrier.h"
NATIVE = HERE/"native"
BUILD = ROOT/".local/taylor_oxygen/moving_film/build"
BINARY = BUILD/"moving_carrier"
RUNS = ROOT/"results/mass_transfer/taylor_oxygen/moving_film/runs"
WIDTH, REF_SPEED = 400e-6, .5
AGES = np.arange(59,70)/32  # 1.84375 .. 2.15625, eight intervals in the central 0.20 ms
COMPILER = "/opt/homebrew/bin/g++-15"
CORE = ("communication/mpiManager.cpp", "communication/ompManager.cpp", "core/olbInit.cpp",
        "core/expr.cpp", "io/ostreamManager.cpp")


def observed_source():
    """Add observation calls to the retained case without changing its update operators."""
    reference = json.loads((HERE.parent/"reference/summary.json").read_text())
    if sha(ORIGINAL) != reference["source_sha256"]["carrier.h"]:
        raise ValueError("The saved carrier model has changed")
    content = ORIGINAL.read_text()
    hooks = (("  auto& pb=phase.getBlock(0);", "  MovingObserver observe;\n  auto& pb=phase.getBlock(0);"),
             ("if (step%cfg.every && step!=cfg.steps) continue;",
              "if (step%cfg.every && step!=cfg.steps && !observe.wants(step)) continue;"),
             ("    history<<step<<','<<gasVolume", "    observe.slice(step,n,pb);\n    history<<step<<','<<gasVolume"))
    for old, new in hooks:
        if content.count(old) != 1:
            raise ValueError("Native observation insertion point differs from the retained case")
        content = content.replace(old,new)
    return content


def sources():
    return {path.name:sha(path) for path in (ORIGINAL, NATIVE/"main.cpp", NATIVE/"moving_observer.h",
                                               Path(__file__))}


def build():
    BUILD.mkdir(parents=True,exist_ok=True)
    vendor = verify_vendor()
    common = ["-O3","-march=native","-std=c++20","-pthread","-fopenmp","-DPARALLEL_MODE_OMP",
              "-DPLATFORM_CPU_SISD",'-DOLB_VERSION="1.9r0"',"-I/opt/homebrew/include",
              "-I"+str(OPENLB/"src"),"-I"+str(NATIVE),"-I"+str(BUILD)]
    (BUILD/"observed_carrier.h").write_text(observed_source())
    commands=[]
    for source in CORE:
        target = BUILD/(source.replace("/","_")+".o")
        commands.append([COMPILER,*common,"-c",str(OPENLB/"src"/source),"-o",str(target)])
    commands.append([COMPILER,*common,"-c",str(NATIVE/"main.cpp"),"-o",str(BUILD/"main.o")])
    def compile(command):
        with Path(command[-1]).with_suffix(".log").open("w") as log:
            subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=True)
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(compile, reversed(commands)))
    link = [COMPILER,"-fopenmp","-pthread",*[c[-1] for c in commands],"-L/opt/homebrew/lib",
            "-lz","-ltinyxml2","-o",str(BINARY)]
    subprocess.run(link,check=True)
    verify_vendor()
    write_json(BUILD/"build.json",dict(sources=sources(),vendor=vendor,commands=commands+[link],
               compiler=subprocess.check_output([COMPILER,"--version"],text=True).splitlines()[0],
               binary_sha256=sha(BINARY),native_observed_header_sha256=sha(BUILD/"observed_carrier.h")))
    print(BINARY,flush=True)


def launch(n,threads,output,benchmark_steps=None):
    stamp=json.loads((BUILD/"build.json").read_text())
    if stamp["binary_sha256"]!=sha(BINARY) or stamp["sources"]!=sources():
        raise ValueError("Rebuild the native observed carrier before launch")
    if n<12 or n%2 or n>160 or threads<1:
        raise ValueError("Use an even resolution in [12, 160] and positive thread count")
    tag=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")+f"-n{n}-"+uuid4().hex[:8]
    folder=(output or RUNS/tag).resolve()
    folder.mkdir(parents=True,exist_ok=False)
    u0_lattice=.36/n
    dt_star=u0_lattice/n
    dt=dt_star*WIDTH/REF_SPEED
    samples=[int(round(age/dt_star)) for age in AGES]
    if benchmark_steps is not None:
        samples=[benchmark_steps]
    steps=samples[-1]
    history_interval=max(1,round(.025/dt_star)) if benchmark_steps is None else max(1,steps//5)
    (folder/"observe.txt").write_text("".join(f"{s}\n" for s in samples))
    args=[str(BINARY),str(n),str(steps),str(history_interval)]
    env=dict(os.environ,OMP_NUM_THREADS=str(threads),OMP_DYNAMIC="FALSE")
    cmd=dict(n=n,width_cells=4,shape=[4*n,n,4,4],H_m=WIDTH,U0_m_s=REF_SPEED,
             lattice_reference_speed=u0_lattice,native_dt_s=dt,dimensions="x,y,z,component",
             z_positions_H=(np.arange(4)*1./n-1.5/n).tolist(),components=["phi","u_x_lu","u_y_lu","u_z_lu"],
             dtype="<f8",thread_count=threads,binary_sha256=stamp["binary_sha256"],
             carrier_header_sha256=sha(ORIGINAL),observed_steps=samples,
             observed_header_sha256=stamp["native_observed_header_sha256"],args=args[1:])
    write_json(folder/"command.json",cmd)
    print(folder, flush=True)
    start=perf_counter()
    with (folder/"native.log").open("w") as log:
        subprocess.run(args,cwd=folder,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    hist=np.genfromtxt(folder/"hydro.csv",names=True,delimiter=",",ndmin=1)
    if hist["step"][-1]!=steps or not np.isfinite(hist.view((float,len(hist.dtype.names)))).all():
        raise ValueError("Incomplete or nonfinite trajectory")
    frames=[]
    for step in samples:
        f=folder/f"slice_{step}.bin"
        if f.stat().st_size!=4*n*n*4*4*8:
            raise ValueError("Incomplete slice")
        row=hist[hist["step"]==step][0]
        frames.append(dict(step=step,t_star=step*dt_star,t_s=step*dt,
                           centre_x_lattice=float(row["centre_x"]),gas_volume=float(row["gas_volume"]),
                           filename=f.name,sha256=sha(f)))
    seconds=perf_counter()-start
    write_json(folder/"series.json",dict(**cmd,frames=frames,wall_seconds=seconds,
               million_site_updates_per_s=4*n**3*steps/(seconds*1e6),history_sha256=sha(folder/"hydro.csv")))
    print(f"N={n} threads={threads} steps={steps} wall_seconds={seconds:.2f}",flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=("build","run"))
    p.add_argument("--n",type=int,default=40)
    p.add_argument("--threads",type=int,default=4)
    p.add_argument("--output",type=Path)
    p.add_argument("--benchmark-steps",type=int)
    a=p.parse_args()
    if a.action=="build":
        build()
    else:
        launch(a.n,a.threads,a.output,a.benchmark_steps)


if __name__=="__main__":
    main()
