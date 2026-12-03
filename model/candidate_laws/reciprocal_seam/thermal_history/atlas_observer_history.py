"""Reconstruct the Atlas universe-history figures from nominated receivers' records.

This is the retired December 1 thermal-history recipe. Use the archived RER checkout
at 161baf823dbdb809627b254cf5c2020964460dc2 with its original matching temperature and probe inputs. Supply the
corresponding thermal-history.json, Level 13 raw central journal, manifest and
shards folder, and the radius-3,000 Level 202 material directory. The Level 13
central contacts use shards 00000, 00064 and 00256. Small-sphere archives and
the Level 202 central journal are included in the pinned checkout. The --rer
directory contains model/. The --output directory receives the figures and JSON.

    python3 atlas_observer_history.py --rer RER --thermal-results THERMAL_JSON
      --level13-journal JOURNAL --level13-manifest MANIFEST --level13-shards RECORDS
      --level202-material MATERIAL --output OUTPUT

Run the arguments on one command line. Add --verify to compare the full
reconstruction with the published JSON. Requires Python 3.11+, NumPy, SciPy and Matplotlib.
"""
import argparse
from hashlib import file_digest
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator, FuncFormatter
import numpy as np


PREFIX = "reciprocal-seam-v3-history-"
# This is the archival locator embedded in the original report, not a live download endpoint.
NATIVE_PUBLIC = "https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/observations/"
GIT_RUNS = "https://github.com/FloatingPragma/observer-patch-holography/blob/3318f625489d51c5a17bfb2be1b1d381b24f28f2/model/candidate_laws/reciprocal_seam/v3/runs/"


def load(path):
    return json.loads(path.read_text())


def checksum(path):
    with path.open("rb") as source:
        return file_digest(source, "sha256").hexdigest()


def material_history(reader, owner, observed):
    initial, terminal, contacts = observed(reader)(owner)
    return {"initial_load": initial, "terminal_load": terminal,
            "accepted_contacts": [{"dependency_rank": depth, "peer_offset": str(peer),
                                   "own_load": own, "peer_load": other, "strict": bool(strict)}
                                  for depth, peer, own, other, strict in contacts]}


def cohorts(hist, count):
    boundaries = np.rint(np.linspace(0, len(hist), min(count, len(hist))+1)).astype(int)
    return [[int(first), int(stop-1), *hist[first:stop].sum(axis=0).tolist()]
            for first, stop in zip(boundaries[:-1], boundaries[1:])]


def summarize(hist):
    arrivals = hist.sum(axis=1)
    if arrivals[0] != 1 or (arrivals <= 0).any() or hist.shape[1] != 3:
        raise ValueError("Journal must begin with one home fact and contain successive productive versions")
    total = int(arrivals.sum())
    c = np.cumsum(arrivals)
    return {"origin_count_including_home": total,
            "last_productive_version": len(hist)-1,
            "peak_arrivals_per_version": int(arrivals.max()), "first_peak_version": int(arrivals.argmax()),
            "last_productive_arrivals": int(arrivals[-1]),
            "versions_reaching_25_50_75_percent_of_this_archive": [
                int(np.searchsorted(c, (total*k+3)//4)) for k in (1,2,3)],
            "quarter_counts":cohorts(hist,4), "plot_bins":cohorts(hist,64)}


def rate_identifiability(versions):
    """Round-trip each reported shell through three mutually incompatible scale histories."""
    sample = np.flatnonzero(versions)
    u = sample / sample[-1]
    alternatives = []
    for ratio in (0.5,1.,2.):
        h = np.log(ratio)
        radius = -np.expm1(-h*u)/h if h else u
        recovered = -np.log1p(-h*radius)/h if h else radius
        error = float(np.max(abs(recovered-u)))
        if error > 1e-14:
            raise ValueError("First-arrival inversion failed")
        alternatives.append({"final_to_initial_scale_factor":ratio,
                             "last_assigned_comoving_radius":round(float(radius[-1]),9),
                             "max_fractional_interval_replay_error":error})
    return {"tested_distinct_versions":len(sample), "alternatives":alternatives}


def reconstruct(args):
    sys.path.insert(0,str(args.rer.resolve()))
    from model.candidate_laws.reciprocal_seam.openwave.row_30.cross_level import level13_rows, level202_rows
    from model.candidate_laws.reciprocal_seam.thermal_history.heat.readout import read_archive
    from model.candidate_laws.reciprocal_seam.thermal_probes.work.work_probe import observed

    root = args.rer/"model/candidate_laws/reciprocal_seam"
    runs = root/"runs"
    manifest = load(runs/"manifest.json")
    if manifest.get("release") != "20261201-versioned-v3":
        raise ValueError("The frozen temperature and clock acquisition requires its pre-electric December 1 material records")
    histories = {}
    for spec in manifest["runs"]:
        level = spec["level"]
        path = runs/spec["archive"]
        if checksum(path)!=spec["archive_sha256"]:
            raise ValueError(f"Unverified Level {level} sphere")
        with np.load(path,allow_pickle=False) as archive:
            words = archive["first_receipts"][0]
            reached = words[words != 65535]
            versions, loads = reached>>4, (reached>>2)&3
            if int(loads.max())>2:
                raise ValueError("Undeclared sharp-load reading")
            hist = np.bincount(versions.astype(int)*3+loads,
                               minlength=3*(int(versions.max())+1)).reshape(-1,3)
            rows,graph = archive["primary_rows"],archive["neighbors"]
            def reader(a):
                return tuple(map(int,graph[a])),rows[a]
            own = material_history(reader,0,observed)
        histories[level] = {**summarize(hist),"scope":"complete sphere", "receiver_native_address":"0",
                            "seed":spec["seed"], "reporting_sites":spec["observers"],
                            "seal_version":len(hist), "own_material":own,
                            "journal_sha256":spec["archive_sha256"], "journal_url":GIT_RUNS + spec["archive"]}

    identification = {}
    for level in (8,10,13,202):
        folder = runs if level!=202 else runs/"level202-r3000"
        receipt = load(folder/(f"level{level}-observer0.json" if level!=202 else "level202-central.json"))
        path = args.level13_journal if level==13 else folder/receipt["journal"]
        hist = read_archive(path,receipt).sum(axis=1)
        if hist.sum(axis=0).tolist()!=receipt["load_counts"]:
            raise ValueError("Reconstructed load counts differ from receiver receipt")
        extra = {}
        if level in (13,202):
            owner = int(receipt["observer_native_address"])-int(receipt["key_offset_base"])
            if level==13:
                reader, shards = level13_rows(args.level13_shards,args.level13_manifest,runs/"level13-material-identity.json")
                extra["own_material"] = material_history(reader,owner,observed)
                extra["material_sha256"] = dict(shards)
            else:
                read_wide = level202_rows(args.level202_material,receipt)
                extra["own_material"] = material_history(lambda x:read_wide(np.uint64(x)),owner,observed)
                extra["material_sha256"] = {n:receipt["inputs_sha256"][n]
                    for n in ("rows.u8","neighbors.u32","core-mask.u8","keys.u64")}
            extra["receiver_native_offset"] = str(owner)
            identification[level] = rate_identifiability(hist.sum(axis=1))
        location = "supplementary/level8" if level==8 else f"level{level}"
        if level==202:
            location = "level202-r3000"
        histories[level] = {**summarize(hist), **extra,
                            "scope":"certified slice prefix" if level==202 else "complete sphere",
                            "receiver_native_address":receipt["observer_native_address"],
                            "seed":receipt["base_seed"], "reporting_sites":receipt["reporting_owners"],
                            "seal_version":receipt.get("seal_version"),
                            "first_halo_version":receipt["first_halo_version"],
                            "journal_sha256":receipt["journal_file_sha256"],
                            "journal_url":NATIVE_PUBLIC+location+"/"+receipt["journal"]}
    thermal = load(args.thermal_results)["repeat_measurements_by_level"]
    material = {}
    for level,value in thermal.items():
        panel = value["panel"]
        material[level] = {"domain":value["domain"],"seed":value["seed"],
                          "observers_with_three_accepted_contacts":panel["same_three_contact_observers"],
                          "extreme_counts":[r["vacant_single_double"][0]+r["vacant_single_double"][2]
                                            for r in panel["sequence"]],
                          "strict_perspectives":[r["strict_contacts"] for r in panel["sequence"]]}
    return {"law":"Reciprocal Seam v3",
            "journal_unit":"Receiver-local acquisition version. Home preparation is version 0.",
            "bin_columns":["first_version","last_version_inclusive","vacant","single","double"],
            "histories":histories, "repeat_material_readings":material,
            "repeat_material_readings_source":"reciprocal-seam-v3-thermal-history.json",
            "repeat_material_readings_sha256":checksum(args.thermal_results),
            "expansion_test":{
                "scope":"Radial kinematic witness for a single receiver's first-arrival times. "
                        "Emission is placed at one common initial time. Each once-seen origin has a free "
                        "comoving radius. This fits timestamps alone and supplies no fit to the full observer network.",
                "assumptions":"Set c=1, and let u=version/last productive version be a chosen illustrative time. "
                              "For scale factor exp(h u), place each source at integral_0^u exp(-h s) ds. "
                              "Inverting this radial null travel time returns the recorded arrival in all three alternatives.",
                "H_from_archived_first_arrivals":None,
                "independent_missing_measurement":"Repeated proper range or redshift of a characterized emitter paired with a local physical clock.",
                "levels":identification}}


TEAL = "#52dedd"
AMBER = "#ffbc67"
INK = "#d4f0ef"
MUTED = "#acc6ca"
SURFACE = "#071115"
GRID = "#27434a"


def short_number(value, _):
    return f"{value/1000:g}k" if value>=1000 else f"{value:g}"


def chart_arrivals(data, dest):
    fig, axes = plt.subplots(2,2,figsize=(9.6,5.35),constrained_layout=True)
    fig.set_facecolor(SURFACE)
    for ax,level in zip(axes.flat,(8,10,13,202)):
        ax.set_facecolor(SURFACE)
        d = data["histories"][level]
        bins = np.array(d["plot_bins"])
        center = bins[:,:2].mean(axis=1)
        means = bins[:,2:].sum(axis=1)/(bins[:,1]-bins[:,0]+1)
        color = AMBER if level==202 else TEAL
        ax.fill_between(center,means,0,color=color,alpha=.13,linewidth=0)
        ax.plot(center,means,color=color,lw=2.5)
        last = d["last_productive_version"]
        ax.plot(last,d["last_productive_arrivals"],'o',color=color,markersize=4,clip_on=False)
        ax.set_title(f"Level {level} · {'observed prefix' if level==202 else 'sealed history'}",
                     loc="left",size=12,color=INK,fontweight="bold")
        ax.set_xlim(0,last*1.035); ax.set_ylim(bottom=0)
        for axis in (ax.xaxis,ax.yaxis):
            axis.set_major_locator(MaxNLocator(nbins=4,integer=True))
            axis.set_major_formatter(FuncFormatter(short_number))
        ax.grid(axis="y",color=GRID,lw=.7)
        ax.spines[['right','top']].set_visible(False)
        ax.spines[['left','bottom']].set_color('#66878b')
        ax.tick_params(colors=MUTED,labelsize=9)
        ax.set_axisbelow(True)
    fig.supxlabel("Receiver journal version",size=11,color=INK)
    fig.supylabel("New origin reports per version · bin mean",size=11,color=INK)
    fig.savefig(dest,dpi=180,metadata={"Description":"Independent receiver-local axes. Dots show the final observed version."})
    plt.close(fig)


def chart_contacts(data, dest):
    material = data["repeat_material_readings"]
    levels = sorted(map(int,material))
    rates = np.array([material[str(i)]["extreme_counts"] for i in levels],dtype=float)
    cohort = [material[str(i)]["observers_with_three_accepted_contacts"] for i in levels]
    rates *= 100/np.array(cohort)[:,None]
    fig,ax=plt.subplots(figsize=(7.1,3.8),constrained_layout=True)
    fig.set_facecolor(SURFACE)
    cmap = LinearSegmentedColormap.from_list("intake",["#17383e","#24616c","#62b4b6","#b7ece6"])
    image = ax.imshow(rates,cmap=cmap,vmin=rates.min()-1,vmax=rates.max()+1,aspect="auto")
    for row in range(len(levels)):
        for col in range(3):
            light_cell = image.norm(rates[row,col])>.54
            ax.text(col,row,f"{rates[row,col]:.2f}%",ha="center",va="center",
                    color=SURFACE if light_cell else "#e2fcfb",fontsize=11,fontweight="bold")
    ax.set_yticks(range(len(levels)),[f"Level {s}  ·  n = {n:,}" for s,n in zip(levels,cohort)])
    ax.set_xticks(range(3),["First contact","Second contact","Third contact"])
    ax.xaxis.set_ticks_position("top")
    ax.tick_params(which="both",length=0,color=INK,labelcolor=INK,labelsize=10,pad=8)
    ax.set_yticks(np.arange(len(levels)-1)+.5,minor=True)
    ax.set_xticks([.5,1.5],minor=True)
    ax.grid(which="minor",color=SURFACE,lw=2)
    for s in ax.spines.values(): s.set_visible(False)
    fig.savefig(dest,dpi=180,metadata={"Description":"Fraction of the same observers reading a vacancy or double at successive enrolled contacts."})
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rer",required=True,type=Path)
    parser.add_argument("--thermal-results",required=True,type=Path)
    parser.add_argument("--level13-journal",required=True,type=Path)
    parser.add_argument("--level13-manifest",required=True,type=Path)
    parser.add_argument("--level13-shards",required=True,type=Path)
    parser.add_argument("--level202-material",required=True,type=Path)
    parser.add_argument("--output",required=True,type=Path)
    parser.add_argument("--verify",action="store_true")
    args = parser.parse_args()
    data = reconstruct(args)
    args.output.mkdir(parents=True,exist_ok=True)
    target = args.output / (PREFIX+"measurements.json")
    rendered = json.dumps(data,indent=2)+"\n"
    if args.verify:
        if rendered!=target.read_text():
            raise ValueError("Published observer history differs")
    else:
        target.write_text(rendered)
        chart_arrivals(data,args.output/(PREFIX+"arrivals.png"))
        chart_contacts(data,args.output/(PREFIX+"contacts.png"))


if __name__ == "__main__":
    main()
