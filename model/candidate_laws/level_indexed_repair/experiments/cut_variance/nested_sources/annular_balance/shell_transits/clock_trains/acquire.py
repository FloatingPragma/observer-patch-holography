"""Direct bilateral clock comparisons on eight backgrounds and four counted banks."""

from argparse import ArgumentParser
from array import array
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import numpy as np

HERE = Path(__file__).resolve().parent


def acquire(ann, seeds):
    cut = ann.parents[1]
    k = run_path(str(cut / "acquire.py"))
    native = run_path(str(cut / "source_telemetry/held_work/measure.py"))["pay"]
    read = run_path(str(HERE / "read.py"))
    load = read["load"]
    original = load(ann / "books.json.gz")
    held = load(ann / "regional_algebra/stock/books.json.gz")
    result = {}
    for seed in seeds:
        baseline = k["Settlement"](
            k["prepare"](202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        assert {57, 19} <= set(baseline.near[34]) and 57 not in baseline.near[19]
        for mask in range(8):
            for donor in (0, 3):
                grants = [
                    donor,
                    *(h for i, h in enumerate((9, 4, 6)) if mask & (1 << i)),
                ]
                source = k["settle"](baseline, grants)
                prefix = k["paid_words"](baseline, source)
                if seed in (1500, 1502):
                    assert prefix == original[str(seed)]["arms"][f"{mask}/{donor}"]
                else:
                    gold = held[str(seed)]
                    if "arms" in gold:
                        gold = gold["arms"]
                    assert prefix == gold[f"{mask}/{donor}"]
                jobs = {34: 24, 57: 24}
                records = {}
                burst_final = None
                for mode in ("burst", "metered", "turn", "marked"):
                    budgets = {**jobs, **({19: 24} if mode == "marked" else {})}
                    shot = k["reserve"](source, budgets)
                    if mode == "burst":
                        k["advance_reserved"](shot, jobs)
                        burst_final = {
                            field: getattr(shot, field).copy()
                            for field in (
                                "sent",
                                "credit",
                                "debit",
                                "hand",
                                "stock",
                                "mask",
                            )
                        }
                    elif mode == "metered":
                        for _ in range(8):
                            k["advance_reserved"](shot, {34: 3, 57: 3})
                        assert all(
                            np.array_equal(getattr(shot, name), v)
                            for name, v in burst_final.items()
                        )
                    else:
                        k["advance_reserved"](shot, budgets, limit=0)
                        turn = (
                            [57] * 3 + ([19] * 3 if mode == "marked" else []) + [34] * 3
                        )
                        native(shot, array("i", turn * 8))
                    records[mode] = k["paid_words"](source, shot)
                starts = {}
                for h in (19, 34, 57):
                    counts = Counter(int(w) & 7 for w in source.words(h))
                    starts[str(h)] = dict(
                        credit=int(source.credit[h]),
                        page=sum(counts.values()),
                        counters=[counts[j] for j in range(6)],
                    )
                result[f"{seed}/{mask}/{donor}"] = dict(starts=starts, records=records)
        print("Acquired", seed, flush=True)
    return result


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--area", type=Path)
    cli.add_argument("--cohort", choices=("discovery", "held"), required=True)
    cli.add_argument("--record", action="store_true")
    o = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    ann = o.area or next(p for p in HERE.parents if p.name == "annular_balance")
    raw = json.dumps(
        acquire(
            ann.resolve(), (1500, 1502) if o.cohort == "discovery" else (1507, 1508)
        ),
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    path = HERE / f"{o.cohort}.json.gz"
    if o.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Verified 128 native timing windows.")
