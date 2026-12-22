"""Public, record-based spectral atlas. Readouts are local at the reference epoch."""
import argparse
import csv
import json
from pathlib import Path
from statistics import median
from math import pi, cosh

import numpy as np
from .campaign import RUNS
from .. import geometry, latitude

TICK = 5.391247e-44  # s, supplied unit (CODATA 2022)
C = 299792458.0
H = 6.62607015e-34
NAMES = ("Luma", "Vesper", "Aster", "Nacre", "Orison")
LATITUDE = pi/6
# Complete angular coefficient counts for the two channels through N=4.
EXPECTED = (1, 2, 4, 6, 11)


def physical(row):
    """Conditional spectrum of the bulk scalar at latitude pi/6 and one direction."""
    n, ell = row["degree"], row["ell"]
    radial = float(latitude._radial(n, ell, LATITUDE))
    # C_2^1(sin(pi/6)) = 0 exactly. Keep the equatorial fit for auditing.
    node = (n, ell) == (2, 0)
    if node:
        radial = 0.0
    f = row["omega"] / (2*pi*TICK)
    return dict(**row, name=NAMES[n], node=node, bulk_weight=row["weight"] * radial**2,
                bulk_weight_swap=row["weight_swap"] * radial**2,
                hz=f, joules=H*f, kg_equivalent=H*f/C**2, period_s=1/f,
                swap_hz=row["omega_swap"] / (2*pi*TICK))


def families(rows):
    out = []
    for degree, name in enumerate(NAMES):
        group = [r for r in rows if r["degree"] == degree]
        passed = [r for r in group if r["valid"] and not r["node"]]
        if not passed:
            continue
        w = sum(x["bulk_weight"] for x in passed)
        f = sum(x["bulk_weight"] * x["hz"] for x in passed) / w
        low = min(x["hz"] for x in passed)
        high = max(x["hz"] for x in passed)
        out.append(dict(degree=degree, name=name, components=len(passed),
                        complete=len(group)==EXPECTED[degree] and all(r["valid"] for r in group), hz=f, low_hz=low, high_hz=high,
                        joules=H*f, period_s=1/f, kg_equivalent=H*f/C**2, weight=w,
                        ideal_weight=degree+1,
                        max_held=max(r["late"] for r in passed),
                        swap_spread=max(abs(r["hz"] - r["swap_hz"])/r["hz"] for r in passed)))
    return out


def pack(row):
    rec = row["receipts"]
    if rec["first"]["active_sha256"] != rec["last"]["active_sha256"]:
        raise ValueError("different public records")
    if min(row["final"][::2]) or sum(row["final"]) != row["homes"]:
        raise ValueError("settlement")
    if row["strict"] != min(row["initial"][::2]):
        raise ValueError("unresolved strict repairs")
    results = [physical(x) for x in row["lines"]]
    groups = families(results)
    summary = {k: v for k, v in row.items() if k not in ("reports", "lines")}
    summary.update(duration_s=row["passes"]*TICK, bin_hz=1/(row["passes"]*TICK),
                   families=groups, accepted=sum(x["valid"] for x in results),
                   contributing=sum(x["valid"] and not x["node"] for x in results))
    if groups and groups[0]["degree"] == 0:
        summary["radius_m"] = C / (2*pi*groups[0]["hz"])
    return summary, results


def save(path, data):
    path.write_text(json.dumps(data, separators=(",", ":"), allow_nan=False)+"\n")


def build(source, tapes, site, engine):
    records, rows, components, charts = [], [], {}, {}
    evidence = site/"records"
    evidence.mkdir(exist_ok=True)
    for level, seed in RUNS:
        key = f"L{level}-{seed}"
        p = source/(key+".json") if engine == "AWS" else source/key/"result.json"
        result = json.loads(p.read_bytes())
        if (result["level"], result["seed"]) != (level, seed):
            raise ValueError(key)
        log = json.loads((tapes/key/"home.json").read_bytes())
        if (log["passes"], log["strict_repairs"]) != (result["passes"], result["strict"]):
            raise ValueError("incompatible settlement")
        chart = geometry.chart(log["faces"])
        chart_data = charts.setdefault(level,dict(xyz=chart.xyz.round(7).tolist(),
            faces=log["faces"], source=log["faces"][0][0], home=0, loads={}))
        if result["final"] != np.bincount(log["final_loads"], minlength=3).tolist():
            raise ValueError("load mismatch")
        chart_data["loads"][seed] = log["final_loads"]
        save(evidence/(key+".json"), result)
        summary, lines = pack(result)
        rows.append(summary)
        components[key] = lines
        records.append(result)
    ladder = []
    for level in range(5):
        full = [r for r in rows if r["level"]==level]
        freq = [r["families"][0]["hz"] for r in full if "radius_m" in r]
        ladder.append(dict(level=level, homes=20*4**level, runs=len(full), usable=len(freq),
                           hz=median(freq) if freq else None,
                           min_hz=min(freq, default=None), max_hz=max(freq, default=None)))
    save(site/"spheres.json",charts)
    save(site/"particles.json",components)
    save(site/"data.json",dict(engine=engine,tick=TICK,h=H,c=C,latitude=30,levels=ladder,runs=rows))
    with (site/"spectra.csv").open("w", newline="") as f:
        w = csv.writer(f,lineterminator="\n")
        keys = ["name","degree","ell","channel","modes","valid","node","flags","hz","joules",
                "kg_equivalent","period_s","bulk_weight","swap_hz","early","late"]
        w.writerow(["level","seed"]+keys)
        for row in rows:
            l,s=row["level"],row["seed"]
            for term in components[f"L{l}-{s}"]:
                w.writerow([l,s]+[term[k] for k in keys])
    return records


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("engine", choices=("AWS","Local"))
    for k in ("source","tapes","site"):
        parser.add_argument(k, type=Path)
    args=parser.parse_args()
    build(args.source,args.tapes,args.site,args.engine)
