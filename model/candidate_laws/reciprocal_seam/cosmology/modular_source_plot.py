"""Draw the effect of removing the fitted cold contribution without a substitute."""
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
BLUE="#55dfdd"
ROSE="#efa0cd"
GOLD="#ffc17c"


def plot(d, dest):
    plt.rcParams.update({"figure.facecolor":BG,"axes.facecolor":BG,"axes.labelcolor":FG,
      "text.color":FG,"xtick.color":"#bdd3d7","ytick.color":"#bdd3d7",
      "axes.edgecolor":"#38555b","font.size":10})
    fig,(a,b)=plt.subplots(1,2,figsize=(10.7,4.05),layout="constrained",
                          gridspec_kw={"width_ratios":[.92,1.22]})
    g=d["background_illustration"]
    x=np.geomspace(200,14001,121)
    no_extra=g["omega_b"]+g["small_effective_residual"]
    a.plot(x,(no_extra+g["omega_c_standard"])/(x*g["omega_r_reference"]),color=BLUE,lw=2)
    a.plot(x,no_extra/(x*g["omega_r_reference"]),color=ROSE,lw=2,ls="--")
    a.axhline(1,color="#a4bec4",lw=1,ls=":")
    a.axvline(1+d["reference_redshift"],color="#798e93",lw=1,ls=":")
    a.text(.03,.93,"Radiation dominates below 1",transform=a.transAxes,fontsize=8,color="#d7e8e9")
    a.text(1120,.059,"Light release\nin the Planck fit",ha="right",va="bottom",color="#c4d7d9",fontsize=8)
    a.set(xscale="log",yscale="log",xlim=(14001,200),ylim=(.048,20),
          xticks=[10000,3000,1000,300],xticklabels=["10,000","3,000","1,000","300"],
          xlabel="1 + observed redshift (earlier to the left)",ylabel="Effective matter / radiation density")
    a.set_title("What dominates the expansion?",weight="semibold",loc="left")
    w=d["spectra"]
    e=w["multipoles"]
    b.errorbar(e,w["planck_TT_D_ell_uK2"],w["planck_marginal_sigma_D_ell_uK2"],fmt="o",
               color=GOLD,markersize=1.9,linewidth=.55,label="Planck temperature bins")
    b.plot(e,w["reference_TT_D_ell_uK2_with_TT_only_gain"],color=BLUE,lw=2,label="With the inferred cold response")
    b.plot(e,w["no_cold_control_TT_D_ell_uK2_with_TT_only_gain"],color=ROSE,lw=2,ls="--",label="Remove cold source, no substitute")
    b.set(xlim=(100,1494),xlabel="Angular multipole ℓ",ylabel="Temperature power (µK²)")
    b.set_title("What does the late telescope see?",weight="semibold",loc="left")
    b.legend(facecolor=BG,edgecolor="#29424a",labelcolor=FG,loc="upper right",fontsize=8)
    for ax in (a,b):
        ax.grid(axis="y",color="#29424a",lw=.6)
        ax.spines[["top","right"]].set_visible(False)
    fig.savefig(dest,dpi=140)
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,default=HERE/"modular-source-comparison.json")
    p.add_argument("--output",type=Path,default=HERE/"modular-source-comparison.png")
    args=p.parse_args()
    plot(json.loads(args.input.read_text()),args.output)
