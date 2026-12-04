"""Read archived sharp-charge composition across the full spheres and the Level 202 cut.

No new simulation. From the repository root run
python -B -m model.candidate_laws.reciprocal_seam.cosmology.sphere_census ARCHIVE
The replay streams whole authenticated arrays and can take several minutes.
"""
import argparse
from contextlib import ExitStack
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .defects import ELECTRIC, LAYOUT, NATIVE, NativeChart, RELEASE, SECTOR_ORDER, classes, composition
from .settled import AUDITS, check, verified_json

HERE = Path(__file__).resolve().parent
CLOSED = (1, 2, 3, 4, 8, 10, 13)
LIMITS = tuple(20 * 4**l for l in CLOSED)
OPEN = "level202-r7904"
CHUNK = 262_144


def raw_charge_count(archive, run, manifest):
    name = f"{run}/material/electric.i8"
    pin = manifest["files"][name]
    n = manifest["owners"]
    check(n == manifest["reporting_owners"] and manifest["closure_certified"] and pin["bytes"] == 8*n,
          "Whole sphere coverage does not match electric records")
    total, start = 0, 0
    electric, initial_charge = sha256(), sha256()
    prefixes = {}
    with (archive / name).open("rb") as stream:
        for target in (h for h in LIMITS if h <= n):
            while start < target:
                length = min(target-start, 8*CHUNK)
                data = stream.read(length*8)
                check(len(data) == length*8, "Truncated electric read")
                electric.update(data)
                fields = np.frombuffer(data, dtype="i1").reshape(length,8)
                check(np.array_equal(fields[:,5] == 1, fields[:,6] == 1), "+e/3 changed during settlement")
                initial_charge.update(fields[:,5].tobytes())
                total += int(np.count_nonzero(fields[:,5] == 1))
                start += length
            prefixes[str(target)] = {"initial_charge_sha256": initial_charge.hexdigest(), "retained_plus_e_over_3": total}
        check(not stream.read(1) and start == n and electric.hexdigest() == pin["sha256"], "Electric bulk integrity failed")
    return {"retained_plus_e_over_3": total, "electric_sha256": electric.hexdigest(),
            "initial_charge_ordinal_prefixes": prefixes}


def bound(archive, m, name):
    key = f"{m['run']}/material/{name}"
    return verified_json(archive / key, m["files"][key]["sha256"])


def sphere(archive, m):
    native = bound(archive, m, "summary.json")
    electric = bound(archive, m, "electric-summary.json")
    regions = raw_charge_count(archive, m["run"], m)
    n, s = m["reporting_owners"], electric["counts"]["strict_seams"]
    nonunit = native["core_probe_status_counts"][2]
    check(electric["electric_sha256"] == regions["electric_sha256"] and native["seed"] == electric["seed"] == m["seed"]
          and native["strict_all_owners"] == s and sum(native["core_probe_status_counts"]) == n,
          "Independent owner, strict and electric counts disagree")
    retained = n - nonunit - 2*s
    check(0 <= regions["retained_plus_e_over_3"] <= retained, "Retained +e/3 not a subset of initial singles")
    return {"owners": n, "seed": m["seed"], "electric_shot": electric["shot"],
            "initial_nonunit": n-retained, "terminal_nonunit": nonunit, "retained_singles": retained,
            "formed_halves_charge_minus_e_zero": [s,s], **regions}



def patch(archive, m):
    prefix = f"{m['run']}/material/"
    def read(name, dtype, width):
        pin = m["files"][prefix+name]
        raw = (archive / (prefix+name)).read_bytes()
        check(len(raw) == pin["bytes"] and sha256(raw).hexdigest() == pin["sha256"], "Patch source digest mismatch")
        return np.frombuffer(raw,dtype).reshape(m["owners"],width)
    core = read("core-mask.u8","u1",1)[:,0]!=0
    rows, fields = read("rows.u8","u1",48)[core], read("electric.i8","i1",8)[core]
    n = int(core.sum())
    check(n == m["reporting_owners"], "Patch observer mask does not match reporting count")
    initial, final, payload = rows[:,0], rows[:,1], rows[:,2]
    check(np.array_equal(initial==1, payload==1) and np.array_equal(final==1,payload!=0), "Patch material tags disagree")
    return {"owners": n, "seed":m["seed"], "initial_loads_0_1_2":np.bincount(initial,minlength=3).tolist(),
            "terminal_loads_0_1_2":np.bincount(final,minlength=3).tolist(), "retained_singles":int((payload==1).sum()),
            "retained_plus_e_over_3":int(((payload==1)&(fields[:,6]==1)).sum()),
            "formed_halves_charge_minus_e_zero":[int(((payload==2)&(fields[:,6]==x)).sum()) for x in (-3,0)]}


def open_sectors(archive, m, prior):
    geometry = bound(archive, m, "geometry.json")
    check(m["seed"] == prior["seed"] and str(geometry["center"]) == prior["observer"] and
          geometry["address_width"] == 4 and m["run"] == OPEN == prior["run"], "Open preparation does not match")
    chart = NativeChart(int(geometry["center"])-int(geometry["address_base"]))
    law = HERE.parent
    catalogue = law/"openwave/flux_settling_20261203/excitation_catalogue"/f"{OPEN}.json"
    index = verified_json(catalogue, prior["excitation_census_sha256"])
    check(index["native_manifest_sha256"] == prior["manifest_sha256"], "Detached catalogue")
    labels, table = classes(index)
    total = np.zeros((7,len(labels)),dtype=np.int64)
    terminals = np.zeros((7,3),dtype=np.int64)
    hashes = {k: sha256() for k in LAYOUT}
    with ExitStack() as stack:
        streams = {k: stack.enter_context((archive/OPEN/"material"/k).open("rb")) for k in LAYOUT}
        for start in range(0,m["owners"],CHUNK):
            count = min(CHUNK,m["owners"]-start)
            data = {}
            for key,(dtype,width) in LAYOUT.items():
                size = count*np.dtype(dtype).itemsize*width
                raw = streams[key].read(size)
                check(len(raw)==size,"Truncated native record")
                hashes[key].update(raw)
                data[key] = np.frombuffer(raw,dtype).reshape(count,width)
            core = data["core-mask.u8"][:,0]!=0
            keys,rows,fields = (data[k][core] for k in ("keys.u64","rows.u8","electric.i8"))
            sector = chart.sectors(keys[:,0])
            stock = table[rows[:,2],rows[:,0],rows[:,1],fields[:,5]+3,fields[:,6]+3]
            check(np.all(stock>=0),"Unregistered stock row")
            total += np.bincount(sector*len(labels)+stock,minlength=total.size).reshape(total.shape)
            distinct = (rows[:,2]==2) & (rows[:,22]==1) & (rows[:,23]!=rows[:,3])
            read = rows[distinct,34] % 4 == 2
            code = sector[distinct]*3 + np.where(read,rows[distinct,36]%2,2)
            terminals += np.bincount(code,minlength=terminals.size).reshape(terminals.shape)
        check(all(not f.read(1) for f in streams.values()),"Trailing native record bytes")
    check(all(h.hexdigest()==m["files"][f"{OPEN}/material/{k}"]["sha256"]==prior["checked_material_digests"][k]
              for k,h in hashes.items()),"Core arrays differ from receipt")
    check(total.sum() == m["reporting_owners"] and composition(total.sum(axis=0),terminals.sum(axis=0),labels) == prior["core"],
          "New sector census disagrees with independent pooled census")
    def add(groups):
        a = groups[0]
        return {k: [sum(x) for x in zip(*(row[k] for row in groups))] if isinstance(v,list) else
                sum(row[k] for row in groups) for k,v in a.items()}
    def minus(a,b):
        c = {k: [x-y for x,y in zip(v,b[k])] if isinstance(v,list) else v-b[k] for k,v in a.items()}
        check(all(min(v)>=0 if isinstance(v,list) else v>=0 for v in c.values()),"Known count exceeds census")
        return c
    pool = [composition(total[i],terminals[i],labels) for i in range(7)]
    bands = prior["arrival_bands"]
    first = [add([band["chart_sectors"][i] for band in bands]) for i in range(6)]
    first.append(bands[0]["composition"])
    check(add(first)==prior["journal_origins"], "Published sector labels do not sum to journal")
    return {"manifest_sha256":prior["manifest_sha256"],"seed":prior["seed"],"centre":prior["observer"],
            "chart_sectors":[" ≥ ".join("xyz"[n] for n in order) for order in SECTOR_ORDER]+["home"],
            "all_reporting_by_sector":pool,"heard_by_sector":first,
            "not_heard_by_sector":[minus(a,b) for a,b in zip(pool,first)],
            "last_central_version": prior["last_certified_version"]}


def analyze(archive, closed=True, sectors=True):
    audits = verified_json(archive/"audits.json",AUDITS)
    check(audits["release"]==RELEASE,"Wrong archived release")
    def manifest(run):
        pin = audits["verified_manifests_sha256"][run]
        m = verified_json(archive/run/"manifest.json",pin)
        check((m["run"],m["release"],m["native_kernel_sha256"],m["electric_kernel_sha256"])==(run,RELEASE,NATIVE,ELECTRIC),
              "Wrong native or electric kernel")
        return m,pin
    result = {"release":RELEASE,"audits_sha256":AUDITS}
    if closed:
        out = {}
        history = json.loads((HERE/"settled.json").read_text())["runs"]
        for n in CLOSED:
            name = f"level{n}"
            m,pin = manifest(name)
            datum = {"manifest_sha256":pin,**sphere(archive,m)}
            r = history[name]
            check(r["closure_certified"] and r["manifest_sha256"] == pin, "Central component uses different material")
            first = r["receiver_history"]["loads_0_1_2"]
            known = sum(first)
            unknown = datum["owners"] - known
            outside_extremes = datum["initial_nonunit"] - first[0] - first[2]
            check(0 <= outside_extremes <= unknown, "Impossible complement census")
            formed = sum(datum["formed_halves_charge_minus_e_zero"])
            datum["central_sealed_component"] = {"origins":known,"unreached_sphere_owners":unknown,
                                                  "unreached_initial_extremes":outside_extremes,
                                                  "formed_halves_bounds":[max(0,formed-2*(outside_extremes//2)),
                                                                          min(formed,2*((first[0]+first[2])//2))]}
            out[name] = datum
        maxrun = out[f"level{CLOSED[-1]}"]
        for datum in out.values():
            check(datum["seed"]==maxrun["seed"] and datum["electric_shot"]==maxrun["electric_shot"] and
                  datum["initial_charge_ordinal_prefixes"] == {k:v for k,v in maxrun["initial_charge_ordinal_prefixes"].items()
                                                                if int(k)<=datum["owners"]}, "Common preparation prefixes differ")
        result["complete_spheres"] = out
        m,pin = manifest("level15-patch")
        result["level15_patch"] = {"manifest_sha256":pin,**patch(archive,m)}
    if sectors:
        m,pin = manifest(OPEN)
        previous = next(r for r in json.loads((HERE/"defects.json").read_text())["runs"] if r["run"]==OPEN)
        check(pin==previous["manifest_sha256"],"Detached known-source input")
        result["level202_sectors"] = open_sectors(archive,m,previous)
    return result


def draw(receipt, output):
    """Show whole-observer denominators and the effect of central visibility."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    complete = receipt["complete_spheres"]
    patch_data = receipt["level15_patch"]
    sectors = receipt["level202_sectors"]
    formed = lambda x: x["formed_half_negative_e"] + x["formed_half_neutral"]
    totals = sectors["all_reporting_by_sector"]
    fig, (ax, bx) = plt.subplots(1,2,figsize=(10.0,4.15),layout="constrained")
    fig.patch.set_facecolor("#071115")
    for a in (ax,bx):
        a.set_facecolor("#071115")
        a.spines[["top","right"]].set_visible(False)
        a.spines[["bottom","left"]].set_color("#65848a")
        a.tick_params(colors="#c1d3d6")
        a.yaxis.label.set_color("#c1d3d6")
        a.xaxis.label.set_color("#c1d3d6")
        a.yaxis.set_major_formatter(PercentFormatter(1))
        a.grid(axis="y",color="#29424a",linewidth=.5)
    for n,(run,v) in enumerate(complete.items()):
        p = sum(v["formed_halves_charge_minus_e_zero"])/v["owners"]
        ax.scatter(v["owners"],p,color="#7dc6ff",s=28,label="complete sphere" if n==0 else None)
        ax.annotate(run.replace("level","L"),(v["owners"],p),xytext=(0,8 if n!=5 else 9),textcoords="offset points",
                    color="#c1d3d6",ha="center",size=8)
    ax.scatter(patch_data["owners"],sum(patch_data["formed_halves_charge_minus_e_zero"])/patch_data["owners"],
               color="#e7a2c9",s=29,marker="s",label="L15 reporting patch")
    ax.scatter(sum(x["origins"] for x in totals),sum(formed(x) for x in totals)/sum(x["origins"] for x in totals),
               color="#ffbe72",s=46,marker="D",label="L202 reporting slice")
    ax.set(xscale="log",ylim=(.068,.135),xlabel="Reporting stations (log scale)",ylabel="Share with a newly formed weak half")
    ax.set_title("Larger preparations give similar shares",color="#e6f5f4",loc="left",size=11)
    for key,label,color,marker in [("heard_by_sector","Heard by centre","#ffbe72","o"),
                                   ("all_reporting_by_sector","All reporting","#7dc6ff","s"),
                                   ("not_heard_by_sector","Not heard by centre","#e7a2c9","^")]:
        rows=sectors[key][:6]
        bx.plot(range(6),[formed(x)/x["origins"] for x in rows],color=color,marker=marker,label=label,linewidth=1.5)
    bx.set_xticks(range(6),[str(i) for i in range(1,7)])
    bx.set(xlabel="Same native chart sector on Level 202")
    bx.set_title("One centre's reach selects a different mix",color="#e6f5f4",loc="left",size=11)
    for a in (ax,bx):
        a.legend(loc="best",facecolor="#071115",edgecolor="#29424a",labelcolor="#e6f5f4",fontsize=8)
    fig.savefig(output,dpi=160)
    plt.close(fig)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive",type=Path)
    cli.add_argument("--section",choices=("closed","sectors","both"),default="both")
    cli.add_argument("--plot",type=Path,help="Write a figure when both sections are replayed")
    args = cli.parse_args()
    result = analyze(args.archive,args.section!="sectors",args.section!="closed")
    if args.plot:
        check(args.section == "both", "The figure needs both census sections")
        draw(result,args.plot)
    print(json.dumps(result,indent=2))


if __name__ == "__main__":
    main()
