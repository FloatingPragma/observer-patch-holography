"""Make separate panels for angular sky comparisons and the observed CMB temperature."""
import argparse
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE=Path(__file__).resolve().parent
BG="#071115"
FG="#d9f7f7"
BLUE="#58e2df"
GOLD="#ffbc6f"
PINK="#f3bddf"


def style():
    plt.rcParams.update({"figure.facecolor":BG,"axes.facecolor":BG,"axes.labelcolor":FG,
                         "text.color":FG,"xtick.color":"#b5d4d9","ytick.color":"#b5d4d9",
                         "axes.edgecolor":"#38555b","font.size":10})


def sky(r, dest):
    fig, axes=plt.subplots(3,1,figsize=(8.05,7),sharex=True,layout="constrained")
    labels=["Temperature power (TT)","Temperature–polarization link (TE)","Polarization power (EE)"]
    for ax,key,title in zip(axes,("TT","TE","EE"),labels,strict=True):
        b=r["plot_bins"][key]
        ℓ=b["ell"]
        ax.errorbar(ℓ,b["observed_D_ell_uK2"],b["marginal_sigma_D_ell_uK2"],fmt="o",
                    color=GOLD,markersize=1.9,linewidth=.65,alpha=.85,label="Planck bins")
        ax.plot(ℓ,b["lcdm_control"],color=BLUE,linewidth=1.8,label="ΛCDM reference")
        ax.plot(ℓ,b["conditional_oph_tilt"],color=PINK,linestyle="--",linewidth=1.2,
                label="Same transfer, OPH tilt")
        ax.grid(axis="y",color="#29424a",linewidth=.55)
        ax.spines[["top","right"]].set_visible(False)
        ax.set_ylabel("µK²")
        ax.set_title(title,loc="left",weight="semibold",pad=5,fontsize=11)
    axes[0].legend(loc="upper right",facecolor=BG,edgecolor="#29424a",labelcolor=FG,ncols=3,fontsize=8)
    axes[1].axhline(0,color="#43656a",linewidth=.8)
    axes[-1].set(xlim=(100,1494),xlabel="Angular multipole ℓ (larger number means smaller features)")
    fig.savefig(dest,dpi=145)
    plt.close(fig)


def cooling(r,dest):
    fig,a=plt.subplots(figsize=(7.9,3.65),layout="constrained")
    points=r["background_temperature"]
    z=np.linspace(0,6.6,150)
    a.plot(z,points[0]["measurement_kelvin"]*(1+z),color=BLUE,
           label="Redshift of a blackbody, normalized locally")
    for i,q in enumerate(points):
        if "quoted_interval_kelvin" in q:
            lo,hi=q["quoted_interval_kelvin"]
            a.vlines(q["z"],lo,hi,color=GOLD,lw=2)
            a.hlines([lo,hi],q["z"]-.09,q["z"]+.09,color=GOLD,lw=1.4)
        else:
            a.errorbar(q["z"],q["measurement_kelvin"],q["error"],fmt="o",color=GOLD,
                       label="Inferred from light" if not i else None,capsize=3)
    a.set(xlim=(-.2,6.75),ylim=(0,32),xlabel="Redshift of the reading (higher means farther back)",ylabel="CMB temperature (K)")
    a.grid(axis="y",color="#29424a",linewidth=.55)
    a.spines[["top","right"]].set_visible(False)
    a.legend(loc="upper left",facecolor=BG,edgecolor="#29424a",labelcolor=FG)
    a.set_title("Distant absorption records indicate a hotter microwave background",loc="left",weight="semibold",fontsize=11)
    fig.savefig(dest,dpi=145)
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,default=HERE)
    a=p.parse_args()
    style()
    sky(json.loads((HERE/"late-sky-comparison.json").read_text()),a.output/"late-sky-comparison.png")
    cooling(json.loads((HERE/"late-public-benchmarks.json").read_text()),a.output/"late-cooling-comparison.png")
