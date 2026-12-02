"""Plot the verified film flux, Taylor-cell transfer and a native oxygen slice."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
import numpy as np
from .check import P


def plot(folder, output):
    data=json.loads((folder/"summary.json").read_text())
    fig=plt.figure(figsize=(9,6),layout="constrained")
    grid=fig.add_gridspec(2,2,height_ratios=[0.9,1.15])
    ax=fig.add_subplot(grid[0,:])
    n=24
    section=np.fromfile(folder/"bubble_n24_g1_w4/absorption/section.bin",dtype=np.float64).reshape(4*n,n)
    cmap=plt.colormaps["viridis"].copy()
    cmap.set_bad("#eeeeee")
    image=ax.imshow(section.T,origin="lower",extent=(0,4,0,1),vmin=0,vmax=1,cmap=cmap,
                    interpolation="nearest")
    ax.text(2,.5,"gas",ha="center",va="center",color="#333333")
    ax.set(xlabel="Axial position / channel width",ylabel="Transverse position / width",
           title="Dissolved oxygen in the bubble frame at reduced Pe = 64")
    fig.colorbar(image,ax=ax,pad=.02,label="Liquid saturation fraction")
    ax=fig.add_subplot(grid[1,0])
    main=[x for x in data["film"] if x["thickness_m"]==P["film"]["thickness_m"]
          and np.isclose(x["native_args"][2],.08)]
    nfilm=np.array([x["n"] for x in main])
    err=100*np.array([x["flux_relative_error"] for x in main])
    ax.loglog(nfilm,err,"o-",color="#186c70",label="OpenLB")
    ax.loglog(nfilm,err[0]*(nfilm/nfilm[0])**-2,"--",color="#777777",label=r"$N^{-2}$")
    ax.set(xticks=nfilm,xticklabels=nfilm,xlabel="Cells across the 8 µm film",
           ylabel="Flux error (%)",title="Planar diffusion verification")
    ax.xaxis.set_minor_locator(NullLocator())
    ax.legend(frameon=False)
    ax=fig.add_subplot(grid[1,1])
    for drive,color in ((1.,"#186c70"),(1.5,"#a84d1e")):
        cases=sorted([x for x in data["bubble"] if x["drive"]==drive and x["width_cells"]==4],key=lambda x:x["n"])
        ax.plot([x["n"] for x in cases],[x["kla_times_width_over_reference"] for x in cases],
                "o-",color=color,label=f"Acceleration × {drive:g}")
    narrow=next(x for x in data["bubble"] if x["width_cells"]==3)
    ax.plot(24,narrow["kla_times_width_over_reference"],"D",color="#186c70",mfc="white",label="3-cell interface, × 1")
    ax.set(xticks=[16,24,32],xlabel="Cells across the square channel",ylabel=r"$(k_La)H/U_0$",
           title="Unit-cell transfer at reduced Pe")
    ax.margins(y=.2)
    ax.legend(frameon=False,fontsize=9)
    fig.savefig(output,dpi=165)
    plt.close(fig)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    plot(args.run,args.output)
