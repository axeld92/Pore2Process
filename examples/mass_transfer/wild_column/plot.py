"""Plot the two independent column estimates and the high-rate histogram check."""
import json
from pathlib import Path
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from . import run


def draw(path,output):
    s=json.loads(path.read_text())
    rows=s["rows"]
    ink,teal,ochre="#263341","#08766d","#b86319"
    fig,ax=plt.subplots(figsize=(7.3,4.15))
    fig.subplots_adjust(left=.11,right=.98,bottom=.26,top=.81)
    ax.set_axisbelow(True)
    ax.grid(axis="y",color="#dce2e4",lw=.8)
    for i,r in enumerate(rows):
        xm,xp=i-.10,i+.10
        obs,pred=r["measured_kLa_per_s"],r["predicted_kLa_per_s"]
        ax.plot(xm,obs,"s",color=ink,ms=7,zorder=4)
        if i==0:
            lo,hi=s["measured_low_plotted_bar_per_s"]
            ax.errorbar(xm,obs,yerr=[[obs-lo],[hi-obs]],fmt="none",capsize=4,color=ink)
        ax.errorbar(xp,pred,yerr=r["mc_95_halfwidth_per_s"],fmt="o",ms=7,capsize=3,color=teal,zorder=4)
        ax.annotate(f"{obs:.3f}",(xm,obs),(-10,0),textcoords="offset points",va="center",ha="right",color=ink)
        ax.annotate(f"{pred:.3f}",(xp,pred),(8,-2),textcoords="offset points",va="center",color=teal)
    y=s["high_histogram_sensitivity"][1]["kLa_with_published_d32_area_per_s"]
    ax.plot(1.10,y,"D",ms=6,color=ochre)
    ax.annotate(f"{y:.3f}",(1.1,y),(8,2),textcoords="offset points",va="center",color=ochre)
    ax.set(xlim=(-.40,1.40),ylim=(0,.12),xticks=[0,1],xticklabels=["0.19 cm/s","0.59 cm/s"],
           yticks=[0,.03,.06,.09,.12],ylabel=r"$k_La$  (s$^{-1}$)",xlabel="Superficial gas velocity")
    for edge in ("top","right"): ax.spines[edge].set_visible(False)
    ax.spines["bottom"].set_color("#809197");ax.spines["left"].set_color("#809197")
    fig.text(.11,.93,"Oxygen transfer in the 60 mL water column",weight="bold",fontsize=15,color=ink)
    fig.text(.11,.865,"Air in deionized water at 37 °C",color="#546570",fontsize=10)
    handles=[Line2D([],[],marker=m,color=c,ls="",label=t,ms=6) for m,c,t in
             [("s",ink,"Wild et al."),("o",teal,"OpenLB, mean size"),("D",ochre,"OpenLB, size distribution")]]
    fig.legend(handles=handles,loc="lower center",bbox_to_anchor=(.5,.016),ncol=3,frameon=False,fontsize=9)
    output.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(output,dpi=170,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--summary",type=Path,default=run.HERE/"reference/summary.json")
    p.add_argument("--output",type=Path,default=run.OUT/"comparison.png")
    a=p.parse_args();draw(a.summary,a.output)
