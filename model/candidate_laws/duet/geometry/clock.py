"""A stopped comparison of observer 13's ready load marks and paid motion."""

import argparse
import gzip
from hashlib import sha256
import json
from math import exp, sqrt
from pathlib import Path
from statistics import variance

from ..openwave.row_04 import pair
from ..receipts import same

RECEIPT = Path(__file__).with_suffix(".json")
Z = exp(-1 / 32)
LAM = 3 - sqrt(5)
P = exp(-LAM / 32)
A = 2 / 3
B = 1 - LAM**2 / (3 * A)


def archives():
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    raw = gzip.decompress(pair.INPUT.read_bytes())
    assert sha256(raw).hexdigest() == pair.verify()["projection_sha256"]
    return json.loads(raw)


def names(archive):
    rows = archive["manifest"]["runs"]
    return sorted(rows, key=lambda k: (rows[k]["index"], rows[k]["replica"]))


def extract(root, groups):
    """Optional check from original manifests and packets, in arbitrary file order."""
    counts = {}
    for group, archive in groups.items():
        base = root / group
        assert (
            sha256((base / "manifest.json").read_bytes()).hexdigest()
            == pair.PINS[group]
        )
        counts[group] = []
        for name in names(archive):
            entry = archive["manifest"]["runs"][name]
            raw = (base / name).read_bytes()
            assert sha256(raw).hexdigest() == entry["archive_hash"]
            trial = json.loads(gzip.decompress(raw))
            assert (
                trial["delivered"] == 20
                and len(trial["journal"]) == entry["comparisons"]
            )
            tape = []
            for r in reversed(trial["journal"]):
                if 13 in r["homes"]:
                    i = r["homes"].index(13)
                    q = r["quantum"][i]
                    assert q["home"] == 13 and q["kind"] == "readiness"
                    tape.append(
                        (
                            r["local_counts"][i],
                            r["ticks"][i],
                            q["answer"] == "ready",
                            r["kind"] == "load",
                            r["before"]["reserve2"][i],
                        )
                    )
            ticks = 0
            marks = [0, 0]
            for n, (k, t, ready, load, price) in enumerate(sorted(tape), 1):
                ticks += ready
                assert (k, t) == (n, ticks)
                if ready and load:
                    assert price in (6, 7)
                    marks[price - 6] += 1
            counts[group].append(marks)
    return counts


def trial(rows, entry):
    # The booked path alternates pooling at 8 and splitting to 7,7.
    # Only the free leg has 7 -> 6 hops with no 8 at either end.
    last = {}
    for r in rows:
        for h, t in zip(r["homes"], r["ticks"], strict=True):
            last[h] = max(t, last.get(h, 0))
    (close,) = [
        i
        for i, r in enumerate(rows)
        if 8 in r["after"]
        and all(last[h] == t for h, t in zip(r["homes"], r["ticks"], strict=True))
    ]
    ordinary = {i for i, r in enumerate(rows) if 8 not in r["before"] + r["after"]}
    ordinary.add(close)
    assert len(rows) - len(ordinary) == 2 * len(entry["path"])
    # A holder is at 7 from its arrival through the next payment. At
    # reunion both holders count the final tick. No global sorting of hops.
    tape = [[] for _ in range(20)]
    for i, r in enumerate(rows):
        for h, t, v in zip(r["homes"], r["ticks"], r["before"], strict=True):
            tape[h].append((t, v, i))
    ticks = 0
    for events in tape:
        previous = None
        for t, v, i in sorted(events):
            if i in ordinary and v == 7:
                assert previous is not None and t > previous
                ticks += t - previous
            previous = t
    return len(ordinary), ticks


def summarize(groups, counts):
    movement, holders, marks = [], [], []
    for group in sorted(groups):
        archive = groups[group]
        assert len(counts[group]) == 120
        for i, name in enumerate(names(archive)):
            entry = archive["manifest"]["runs"][name]
            edge, replica = divmod(i, 4)
            assert (entry["index"], entry["replica"]) == (2 * edge, replica)
            assert name == f"edge_{edge}_{replica}.json.gz"
            n, ticks = trial(archive["transfers"][name], entry)
            movement.append(n)
            holders.append(ticks)
            n6, n7 = counts[group][i]
            marks.append(Z * n6 + n7)
    trace = [LAM / 6 * (n - 1 + 1 / Z) for n in movement]
    raw = 3 - B
    centered = raw - (1 - B) * 9 / 19

    def clock(unit):
        def residual(reference):
            differences = [v - reference * t for v, t in zip(trace, unit, strict=True)]
            se = sqrt(
                4
                * sum(variance(differences[i : i + 4]) for i in range(0, len(unit), 4))
            )
            return dict(sum=sum(differences), SE=se)

        observed = sum(trace) / sum(unit)
        return dict(
            observed=observed,
            SE=residual(observed)["SE"] / sum(unit),
            residual_raw=residual(raw),
            residual_centered=residual(centered),
        )

    return dict(
        manifests_sha256=pair.PINS,
        trials=len(movement),
        paid_moves=sum(movement),
        weighted_squared_movement=sum(trace),
        ready_marks_by_price=[
            sum(v) for v in zip(*(r for g in counts.values() for r in g), strict=True)
        ],
        corrected_marks_13=sum(marks),
        holder_ticks=sum(holders),
        raw=raw,
        centered_only=centered,
        observer13=clock([t * P * A / 78 for t in marks]),
        holders=clock([t * P * A / 330 for t in holders]),
    )


def verify(root=None):
    groups = archives()
    receipt = json.loads(RECEIPT.read_text())
    counts = receipt["marks_at_6_and_7"] if root is None else extract(root, groups)
    result = dict(marks_at_6_and_7=counts, comparison=summarize(groups, counts))
    if not same(result, receipt):
        raise ValueError("Duet clock comparison changed")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--extract", type=Path, help="Directory with the two original archive groups"
    )
    print(json.dumps(verify(parser.parse_args().extract)["comparison"], indent=2))
