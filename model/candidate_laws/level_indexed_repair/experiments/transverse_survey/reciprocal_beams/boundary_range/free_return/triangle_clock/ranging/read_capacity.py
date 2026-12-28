"""Test every receiver-prefix comparison, including all muted and censored calls."""

from argparse import ArgumentParser
from collections import Counter
from itertools import accumulate
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "read.py"))
CLOCKS = reader["CLOCKS"]
GAINS = (0, 1, 9, 48)
N = reader["N"]


def envelope(bins):
    return {
        v: tuple(accumulate(b.count(v) for b in bins))
        for v in set().union(*(set(b) for b in bins))
    }


def run(held):
    prefix = "held-" if held else ""
    baseline = reader["load"](HERE / (prefix + "books.json.gz"))
    extra = reader["load"](HERE / (prefix + "capacity-books.json.gz"))
    original = json.loads((HERE / (prefix + "readings.json")).read_text())["results"]
    assert extra.keys() == baseline.keys()
    out = {}
    for seed in sorted({int(k.split("/")[0]) for k in baseline}):
        for mask in range(16):
            sites = reader["site_books"](seed, mask)
            for h, tick in CLOCKS.items():
                key = f"{seed}/{mask}/{h}"
                modes = baseline[key]
                snapshots = {
                    0: modes["pass"],
                    1: extra[key]["1"],
                    9: modes["reply"],
                    48: extra[key]["48"],
                }
                observed = {}
                for g, arm in snapshots.items():
                    words = reader["book"](arm["words"])
                    reader["incidence"](sites, words)
                    observed[g], _ = reader["observer"](sites, words, 47, 70)
                    actual = arm["grantsAtVersion"]
                    if g:
                        assert actual == modes["reply"]["grantsAtVersion"]
                    # With a full turn by 70 for each tick, each other local
                    # door occurs at most once per inter-marker interval, in
                    # a fixed cyclic order taken from 47's own priority.
                    priority = sites[47]["priority"]
                    hand = priority.index(70)
                    ring = priority[hand + 1 :] + priority[:hand]
                    assert all(
                        b == tuple(v for v in ring if v in b) for b in observed[g]
                    )
                curves = {g: envelope(observed[g]) for g in GAINS}
                sensors = set(sites[47]["priority"]) - {70}
                for v in sensors:
                    levels = [curves[g].get(v, (0,) * N) for g in GAINS]
                    assert all(
                        a <= b <= c <= d for a, b, c, d in zip(*levels, strict=True)
                    )
                # Each entry is a local duration from the first caller mark;
                # a missing entry means silence at all fifteen subsequent dates.
                onsets = []
                for g in GAINS[1:]:
                    first = reader["diff"](observed[g], observed[0])
                    onsets.append(None if first is None else first - 1)
                a, b, c = (N if x is None else x for x in onsets)
                assert c <= b <= a
                reply = original[key]["reply"]
                assert (b if b < N else None) == (
                    reply and reply["localReferenceIntervals"]
                )
                floor = original[key]["hops"] + sum(original[key]["slots"])
                assert c >= floor
                out[key] = dict(onsetByDose=onsets, causalFloor=floor)
    summary = {}
    for s in sorted({key.split("/")[0] for key in out}):
        for h in CLOCKS:
            group = [out[f"{s}/{m}/{h}"] for m in range(16)]
            srow = {}
            for j, g in enumerate(GAINS[1:]):
                times = [x["onsetByDose"][j] for x in group]
                srow[str(g)] = dict(
                    heard=sum(t is not None for t in times),
                    durations={
                        str(k): v
                        for k, v in sorted(
                            Counter(t for t in times if t is not None).items()
                        )
                    },
                    atFloor=sum(
                        t == x["causalFloor"] for t, x in zip(times, group, strict=True)
                    ),
                )
            srow["sameNineAndSaturated"] = sum(
                x["onsetByDose"][1] == x["onsetByDose"][2] for x in group
            )
            summary[f"{s}/{h}"] = srow
    return dict(byPreparation=out, summary=summary)


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    ap.add_argument("--held", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Assertions required")
    raw = json.dumps(run(args.held), indent=2) + "\n"
    out = HERE / (
        "held-capacity-readings.json" if args.held else "capacity-readings.json"
    )
    if args.record:
        out.write_text(raw)
    assert out.read_text() == raw
    print(
        "All four gains, contact-wise prefix bounds and finite saturation limits verified."
    )
