"""Check the original-start native charged routes and the two physical endpoints with standard Python."""

import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
base = runpy.run_path(str(HERE / "headline.py"))
bounds, counts, need = base["bounds"], base["counts"], base["require"]
MODES = (
    "independent_zero",
    "separate_clocks",
    "same_filled",
    "separate_filled",
    "symmetric_matched",
)


def launched(stages, start):
    n = start
    for v in stages:
        need(type(v) is int and 0 <= v <= n, "source refusal accounting changed")
        n = v
    return n


def routes(data, start):
    source, ledger, ends = data
    n = launched(source, start)
    paths = {"": n}
    for _ in range(3):
        fresh = {}
        for word, qty in paths.items():
            vals = ledger[word]
            counts(vals, 8, qty)
            fresh[word + "0"] = vals[0] + vals[4]
            fresh[word + "1"] = vals[2] + vals[6]
        paths = fresh
    moved = sum(paths.values())
    lo, hi = bounds(moved, n)
    need(lo <= 1 / 8 <= hi, "three native mixed moves")
    yes = 0
    for word, qty in paths.items():
        counts(ends[word], 2, qty)
        yes += ends[word][0]
    return n, moved, yes


def fringe(bank, start):
    n, moved, yes = routes(bank, start)
    return {
        "admitted": n,
        "transposed": moved,
        "minus": moved - yes,
        "minus_interval": bounds(moved - yes, moved),
    }


def read_records(data):
    original = json.loads(gzip.decompress((HERE / "counts.json.gz").read_bytes()))
    need(
        set(data["sources"]) == set(original["sources"]) - {"control/filled"},
        "unfiltered source list changed",
    )
    sources = {}
    numeric = 0
    for name, v in sorted(data["sources"].items()):
        fresh = original["sources"][name]
        rays = fresh["rays"]
        pure_clock = (1 - sum(a * b for a, b in zip(rays[0], rays[1])) ** 2) / 2
        scans = {}
        for mode in MODES:
            t = v["tests"][mode]
            n = t["start"]
            need(
                n == (2**48 if mode == "separate_filled" else 2**34),
                "unsupported source size",
            )
            observed = []
            for panel in t["panels"]:
                station = {}
                for direction, group in panel["motion"].items():
                    station[direction] = {
                        k: fringe(bank, n) for k, bank in group.items()
                    }
                    result = station[direction]["transported"]
                    truth = {
                        "independent_zero": 0,
                        "separate_clocks": pure_clock,
                        "symmetric_matched": 0,
                    }.get(mode)
                    if truth is not None:
                        lo, hi = result["minus_interval"]
                        need(
                            lo - 1e-13 <= truth <= hi + 1e-13,
                            "uncorrelated/projected route parity",
                        )
                    numeric += 4
                clocks = {}
                for k, (pre, hits) in panel["clocks"].items():
                    ready = launched(pre, n)
                    counts(hits, 2, ready)
                    clocks[k] = bounds(hits[0], ready)
                    numeric += 1
                station["single_orbit"] = clocks
                observed.append(station)
            scans[mode] = observed
        aux = []
        for pan in v["auxiliary"]:
            n = 2**34
            holes = {
                d: {f: fringe(rec, n) for f, rec in frames.items()}
                for d, frames in pan["holes"].items()
            }
            for d in holes.values():
                need(d["transported"]["minus"] == 0, "transposed hole core sign")
            tags = {}
            for key, arms in pan["tagged"].items():
                tags[key] = {}
                for read, bank in arms.items():
                    _, moved, yes = routes(bank, n)
                    target = 1 if read == "crossed" else 1 / 9
                    lo, hi = bounds(yes, moved)
                    need(lo <= target <= hi, "crossed whole-core reference mismatch")
                    tags[key][read] = [yes, moved, lo, hi]
            clock = {}
            for key, (source, moved, clicked) in pan["ramsey"].items():
                initial = launched(source, n)
                counts(clicked, 2, moved)
                lo, hi = bounds(moved, initial)
                need(lo <= 1 / 8 <= hi, "Ramsey selector changed")
                pointer, phase, quad = key.split("/")
                truth = (
                    (1 - int(phase))
                    if pointer == "matched_control" and quad == "X"
                    else 0.5
                )
                lo, hi = bounds(clicked[0], moved)
                need(lo <= truth <= hi, "Ramsey pointer/refusals")
                clock[key] = [2 * lo - 1, 2 * hi - 1]
            aux.append({"holes": holes, "tagged": tags, "ramsey": clock})
            numeric += 60
        sources[name] = {"sources": scans, "auxiliary": aux}

    def observations(s, mode, frm):
        return [
            lab[di][frm] for lab in s["sources"][mode] for di in ("forward", "reverse")
        ]

    summary = {"donors": len(sources), "native_route_binary_bounds_upper": numeric}
    for mode in MODES:
        reports = [
            v
            for row in sources.values()
            for v in observations(row, mode, "transported")
        ]
        total = sum(v["transposed"] for v in reports)
        summary[mode] = {
            "transposed": total,
            "minus": sum(v["minus"] for v in reports),
            "min_transposed": min(v["transposed"] for v in reports),
            "interval_union": [
                min(v["minus_interval"][0] for v in reports),
                max(v["minus_interval"][1] for v in reports),
            ],
        }
    summary["all_four_same_host_vs_independent"] = sum(
        min(
            v["minus_interval"][0]
            for v in observations(s, "same_filled", "transported")
        )
        > max(
            v["minus_interval"][1]
            for v in observations(s, "separate_filled", "transported")
        )
        for s in sources.values()
    )
    summary["same_host_affected_in_all_four_fixed_frames"] = sum(
        all(
            x["minus_interval"][1] < y["minus_interval"][0]
            for x, y in zip(
                observations(s, "same_filled", "fixed"),
                observations(s, "same_filled", "transported"),
            )
        )
        for s in sources.values()
    )
    shared = 0
    for row in sources.values():
        for st in range(2):
            for host in ("0/0", "1/0", "0/1", "1/1"):
                intervals = [
                    row["sources"][mode][st]["single_orbit"][host]
                    for mode in ("same_filled", "separate_filled", "symmetric_matched")
                ]
                shared += max(x[0] for x in intervals) <= min(x[1] for x in intervals)
    summary["matched_one_core_intervals"] = shared
    need(
        numeric
        + base["decode"](original)["summary"]["diagnostic_binary_bounds_used_upper"]
        < base["BUDGET"],
        "total simultaneous bound budget exceeded",
    )
    return {"summary": summary, "sources": sources}


if __name__ == "__main__":
    with gzip.open(HERE / "route_counts.json.gz", "rt") as fh:
        result = read_records(json.load(fh))
    need(
        result == json.loads((HERE / "route_results.json").read_bytes()),
        "route receipt changed",
    )
    print(json.dumps(result["summary"], sort_keys=True))
