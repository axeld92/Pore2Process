"""Build and run the native parent observations and nested two-phase OpenLB patches."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess
from tempfile import mkdtemp, TemporaryDirectory
from time import perf_counter

import numpy as np

from pore2process_demo.io import sha, read_json, write_json
from pore2process_demo.paths import ROOT
from pore2process_demo.runtime.openlb import OPENLB, verify_vendor
from .. import carrier

HERE = Path(__file__).resolve().parent
BUILD = ROOT / ".local/taylor_oxygen/nose_refinement"
RUNS = ROOT / "results/mass_transfer/taylor_oxygen/nose_refinement"
AGES = np.arange(192, 277)/128  # native boundary snapshots, 1.5 .. 2.15625


def write_manifest(path, record):
    """Make the completed run visible to downstream readers in one rename."""
    with TemporaryDirectory(dir=path.parent) as tmp:
        staged = Path(tmp)/path.name
        write_json(staged, record)
        staged.replace(path)


def build(target):
    BUILD.mkdir(parents=True, exist_ok=True)
    vendor = verify_vendor()
    original = carrier.ORIGINAL.read_text()
    if sha(carrier.ORIGINAL) != read_json(carrier.NATIVE/"reference/build.json")["source_sha256"]["carrier.h"]:
        raise ValueError("Parent flow equations differ from the checked carrier")
    if target == "parent":
        hooks = {"  for (int step=0;step<=cfg.steps;++step)": "  ParentObserver observer;\n  for (int step=0;step<=cfg.steps;++step)",
                 "    if (step%cfg.every && step!=cfg.steps) continue;":
                 "    if (step%cfg.every && step!=cfg.steps && !observer.wants(step)) continue;\n"
                 "    observer.capture(step,n,ns.getBlock(0),pb);"}
        for old, new in hooks.items():
            if original.count(old) != 1:
                raise ValueError("Unexpected parent observation insertion point")
            original = original.replace(old, new)
        (BUILD/"parent_carrier.h").write_text(original)
    flags = ["-O3","-march=native","-std=c++20","-pthread","-fopenmp","-DPARALLEL_MODE_OMP","-DPLATFORM_CPU_SISD",
             '-DOLB_VERSION="1.9r0"',"-I/opt/homebrew/include","-I"+str(OPENLB/"src"),
             "-I"+str(carrier.ORIGINAL.parent),"-I"+str(BUILD)]
    def compile_file(source, output):
        with output.with_suffix(".log").open("w") as log:
            subprocess.run([carrier.COMPILER,*flags,"-c",str(source),"-o",str(output)],stdout=log,stderr=log,check=True)
    objects = [BUILD/(s.replace("/", "_")+".o") for s in carrier.CORE]
    needed = [(OPENLB/"src"/s,p) for s,p in zip(carrier.CORE,objects) if not p.is_file()]
    needed.append((HERE/(target+".cpp"),BUILD/(target+".o")))
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(lambda pair: compile_file(*pair), needed))
    binary = BUILD/target
    subprocess.run([carrier.COMPILER,"-fopenmp","-pthread",str(BUILD/(target+".o")),*map(str,objects),
                    "-L/opt/homebrew/lib","-lz","-ltinyxml2","-o",str(binary)],check=True)
    verify_vendor()
    write_manifest(BUILD/(target+".json"),dict(vendor=vendor, flags=flags, binary=sha(binary),
               program=sha(HERE/(target+".cpp")), carrier=sha(carrier.ORIGINAL)))


def fresh_folder(prefix):
    RUNS.mkdir(parents=True,exist_ok=True)
    return Path(mkdtemp(prefix=prefix+"-",dir=RUNS))


def execute(target, args, folder, threads):
    stamp = read_json(BUILD/(target+".json"))
    if (stamp["program"] != sha(HERE/(target+".cpp")) or stamp["binary"] != sha(BUILD/target)
            or stamp["carrier"] != sha(carrier.ORIGINAL)):
        raise ValueError(f"Rebuild the {target} program")
    print(folder, flush=True)
    started=perf_counter()
    with (folder/"native.log").open("w") as log:
        subprocess.run([str(BUILD/target), *map(str,args)], cwd=folder, stdout=log, stderr=log,
                       env=dict(os.environ,OMP_NUM_THREADS=str(threads),OMP_DYNAMIC="FALSE"),check=True)
    return dict(binary_sha256=stamp["binary"], native_source_sha256=stamp["program"], seconds=perf_counter()-started)


def parent(n, threads):
    if n % 2 or n < 32:
        raise ValueError("Use an even parent grid of at least 32 cells")
    folder=fresh_folder(f"parent-n{n}")
    steps=np.rint(AGES*n*n/.36).astype(int)
    # Coarse integer coordinates in the original native block. The transverse
    # axis of the channel passes between native indices n/2 and n/2+1.
    bounds=[int(np.floor(3.26*n)),int(np.ceil(4.26*n)),int(np.floor(.085*n))+1,int(np.ceil(.76*n)),
            int(np.floor(.235*n))+1,int(np.ceil(.765*n))]
    (folder/"capture.txt").write_text(" ".join(map(str,bounds))+"\n"+"\n".join(map(str,steps))+"\n")
    timing=execute("parent",[n,steps[-1]],folder,threads)
    hist=np.genfromtxt(folder/"hydro.csv",names=True,delimiter=",")
    original_path=carrier.NATIVE/f"reference/series_n{n}.json"
    original=read_json(original_path) if original_path.exists() else {}
    sample_bytes=int(np.prod(np.diff(np.reshape(bounds,(3,2)),axis=1)+1))*43*8
    frames=[]
    for k in steps:
        path=folder/f"parent_{k}.bin"
        if path.stat().st_size != sample_bytes:
            raise ValueError("Incomplete coarse kinetic observation")
        sample,=hist[hist["step"]==k]
        frames.append(dict(step=int(k),t_star=k*.36/n**2,centroid_lu=float(sample["centre_x"]),
                           file=path.name,sha256=sha(path)))
    for frame in original.get("frames",[]):
        row,=hist[hist["step"]==frame["step"]]
        if row["centre_x"]!=frame["centre_x_lattice"] or row["gas_volume"]!=frame["gas_volume"]:
            raise ValueError("Parent trajectory differs from the historical native flow")
    write_manifest(folder/"parent.json",dict(n=n,bounds=bounds,frames=frames,original_series=original.get("manifest_sha256"),
               H_m=carrier.WIDTH,U0_m_s=carrier.REF_SPEED,**timing))
    match = " (matched historical trajectory)" if original else ""
    print(f"Completed N={n} parent in {timing['seconds']:.1f} s{match}",flush=True)
    return folder


def patch(parent_dir, ratio, threads, wide=False, fixed_width=False, start_age=1.625, stride=1, dense_output=False):
    source=read_json(parent_dir/"parent.json")
    n=source["n"]
    if (ratio < 1 or threads < 1 or stride not in (1,2)
            or not AGES[0] <= start_age < carrier.AGES[0]):
        raise ValueError("The patch needs a positive refinement and a pre-exposure initial state")
    frames=source["frames"]
    start=int(np.argmin([abs(f["t_star"]-start_age) for f in frames]))
    frames=frames[start::stride]
    if frames[-1]!=source["frames"][-1]:
        frames.append(source["frames"][-1])
    for frame in frames:
        if sha(parent_dir/frame["file"])!=frame["sha256"]:
            raise ValueError(f'Coarse kinetic volume differs at step {frame["step"]}')
    steps=[f["step"] for f in frames]
    subdivisions=4 if dense_output else 1
    output_ages=np.arange(59*subdivisions,69*subdivisions+1)/(32*subdivisions)
    output=np.rint(output_ages*n*n/.36).astype(int)
    width_cells=4*ratio if fixed_width else 4
    if wide:
        limits=(3.32,4.20,.115,.72,.27,.73)
    else:
        limits=(3.43,4.13,.155,.665,.335,.665)
    bounds=[int(np.floor(limits[0]*n)),int(np.ceil(limits[1]*n)),int(np.floor(limits[2]*n))+1,
            int(np.ceil(limits[3]*n)),int(np.floor(limits[4]*n))+1,int(np.ceil(limits[5]*n))]
    substeps=ratio**2
    folder=fresh_folder(f"diffusive-n{n}-r{ratio}-w{width_cells}")
    def line(values): return " ".join(map(str,values))+"\n"
    (folder/"patch.in").write_text(line([n,ratio,width_cells,steps[0]])+line(source["bounds"])+line(bounds)
        +line([len(steps),*steps])+line([len(output),*(output*substeps)]))
    setup=dict(n=n,ratio=ratio,width_cells=width_cells,bounds=bounds,wide=wide,source=parent_dir.name,
        stride=stride,start_age=frames[0]["t_star"],parent_sha256=sha(parent_dir/"parent.json"),
        substeps_per_parent_step=substeps,thread_count=threads,observation_subdivisions=subdivisions)
    write_json(folder/"setup.json",setup)
    timing=execute("patch",[parent_dir.resolve()],folder,threads)
    shape=tuple(ratio*(np.subtract(bounds[1::2],bounds[::2])+1))
    samples=[]
    for step in output:
        path=folder/f"slice_{step*substeps}.bin"
        if path.stat().st_size!=shape[0]*shape[1]*4*4*8:
            raise ValueError("Incomplete refined midplane field")
        same,=[f for f in source["frames"] if f["step"]==step]
        samples.append(dict(step=int(step*substeps),parent_step=int(step),t_star=same["t_star"],
                            centroid_lu=same["centroid_lu"],file=path.name,sha256=sha(path)))
    write_manifest(folder/"patch.json",dict(**setup,**timing,shape=list(map(int,shape)),frames=samples,
        H_m=source["H_m"],U0_m_s=source["U0_m_s"],actual_lattice_reference_speed=.36/(n*ratio),
        native_phase_width_um=width_cells*source["H_m"]*1e6/(ratio*n)))
    print(f"Completed native N={n} x {ratio} patch in {timing['seconds']:.1f} s",flush=True)
    return folder


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=("build","parent","patch"))
    p.add_argument("--target",choices=("parent","patch"),default="parent")
    p.add_argument("--n",type=int,default=40)
    p.add_argument("--threads",type=int,default=8)
    p.add_argument("--parent",type=Path)
    p.add_argument("--ratio",type=int,default=1)
    p.add_argument("--wide",action="store_true")
    p.add_argument("--fixed-width",action="store_true")
    p.add_argument("--start-age",type=float,default=1.625)
    p.add_argument("--stride",type=int,default=1)
    p.add_argument("--dense-output",action="store_true",help="Also capture two and four times the reference frame rate")
    a=p.parse_args()
    if a.action=="build":
        build(a.target)
    elif a.action=="parent":
        parent(a.n,a.threads)
    elif a.parent:
        patch(a.parent,a.ratio,a.threads,a.wide,a.fixed_width,a.start_age,a.stride,a.dense_output)
    else:
        p.error("A patch needs --parent RUN_DIRECTORY")
