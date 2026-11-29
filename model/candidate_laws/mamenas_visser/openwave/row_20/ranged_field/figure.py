"""Draw the cross-board forecast from the two archived calibration intervals."""
import gzip
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE=Path(__file__).resolve().parent


def main():
    boards=json.loads(gzip.decompress((HERE/"records.json.gz").read_bytes()))["boards"]
    source=boards["80"]["labs"][0]["angular_field"]["bins"]
    fig,axes=plt.subplots(1,2,figsize=(10.3,4.4),sharey=True,layout="constrained")
    charts=(("sphere_2d","2D spherical Green","#087c6b","o"),("chord_3d","3D Coulomb on the chord","#bd5122","s"))
    for ax,key in zip(axes,("80","320"),strict=True):
        panels=[z["angular_field"]["bins"] for z in boards[key]["labs"]]
        bands=[str(k) for k in range(1,7)]
        x=np.array([15+30*j for j in range(6)])
        for shape,label,color,marker in charts:
            aa,bb=[source[s]["model_means"][shape] for s in ("2","4")]
            values=np.array([panels[0][s]["model_means"][shape] for s in bands])
            frac=(values-bb)/(aa-bb)
            projections=np.array([frac*a+(1-frac)*b for a in source["2"]["clock_99"] for b in source["4"]["clock_99"]])
            ax.plot(x,projections.mean(axis=0),color=color,lw=1.8,marker=marker,ms=4,mfc="white",label=label)
            ax.fill_between(x,projections.min(axis=0),projections.max(axis=0),color=color,alpha=.14,lw=0)
        for j,p in enumerate(panels):
            obs=np.array([p[b]["clock_99"] for b in bands])
            ax.errorbar(x+(-1.6 if j==0 else 1.6),obs.mean(axis=1),yerr=(obs[:,1]-obs[:,0])/2,
                        fmt="o" if j==0 else "x",ms=4,color="#202833",lw=1.1,capsize=2,label="Two labs" if j==0 else None)
        ax.axhline(0,color="#777",lw=.55,ls=":")
        ax.set_xticks(x)
        ax.set_xlabel("Angular band midpoint (degrees)")
        ax.grid(axis="y",color="#ddd",lw=.6)
        ax.spines[["top","right"]].set_visible(False)
        ax.set_title("80 cells · calibration at 45° and 105°" if key=="80" else "320 cells · same gain and gauge",fontsize=11)
    axes[0].set_ylabel("Source-minus-uniform clock potential")
    axes[1].legend(frameon=False,fontsize=8,loc="upper right")
    fig.suptitle("Original marker potential measured on the spherical carrier",fontsize=14)
    fig.savefig(HERE/"angular-field.png",dpi=165)
    plt.close(fig)


if __name__=="__main__":
    main()
