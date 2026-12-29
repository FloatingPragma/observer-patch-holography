"""Recover each source from bilateral work and compare the three measured regions."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import json
from math import fsum, isclose, log
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
STOCK = HERE.parents[1]
CUT = next(p for p in HERE.parents if p.name == "cut_variance")
OPTIONS = (9, 4, 6)
N = 63


def entropy(counts):
    total = sum(counts)
    return -fsum((n / total) * log(n / total) for n in counts if n)


def run():
    helpers = run_path(str(HERE.parent / "preparation/read.py"))
    ext = run_path(str(STOCK / "exterior/read.py"))
    load = helpers["load"]
    geo = load(CUT / "books-202-1500.json.gz")
    sites = {int(h): r for h, r in geo["sites"].items()}
    prev = load(HERE.parent / "preparation/books.json.gz")
    prior = helpers["opening"](prev, sites)
    old = load(STOCK / "parity/fresh/books.json.gz")["1525"]["arms"]
    d = load(HERE / "books.json.gz")
    starts = d["starts"]
    rims = list(run_path(str(CUT / "shared/measure.py"))["rims"](sites, geo["sink"]))
    classes = {}
    labels = [f"{mask}/3" for mask in (1, 2, 4)]
    for r in (3, 4, 5):
        rows = defaultdict(list)
        for label, arm in old.items():
            inside = tuple(
                sorted((h, w) for h, w in arm["source"].items() if int(h) in rims[r][0])
            )
            rows[inside].append(label)
        sector = [
            sorted(rows[rec]) for rec in rows if any(k in labels for k in rows[rec])
        ]
        classes[r] = sorted(sector)
        assert classes[r] == (
            [[labels[0]], labels[1:]] if r == 3 else [[k] for k in labels]
        )

    def decode(trial, credit, mode, changed=None):
        actual = prior[credit - 1]
        symbol = actual["slot"] if changed is None else changed
        reporter, _ = helpers["bilateral"](trial["report"], starts, sites, geo["sink"])
        book = reporter[27]
        assert all(not t[0] for t in book)
        assert [t[1][0] for t in book] == [12] * (
            0 if mode == "held" else symbol + 1
        ) + [44]
        pulses = len(book) - 1
        assert sum(t[0] for t in reporter[44]) == 3
        assert sum(t[0] for t in reporter.get(12, [])) == 3 * pulses
        _, grants = helpers["bilateral"](trial["source"], starts, sites, geo["sink"])
        if pulses:
            j = (pulses - 1 + int(mode == "rotated")) % 3
            key = labels[j]
            assert grants == {3: 1, OPTIONS[j]: 1}
            assert trial["source"] == old[key]["source"]
        else:
            key = "blank"
            assert not grants and not trial["source"]
        new_starts = {}
        for h in trial["exterior"]:
            delta = Counter(w & 7 for w in bytes.fromhex(trial["source"].get(h, "")))
            new_starts[h] = [n + delta[i] for i, n in enumerate(starts[h])]
        helpers["bilateral"](trial["exterior"], new_starts, sites, geo["sink"])
        raw = ext["books"](trial["exterior"])
        answer, marks = ext["decode"](raw, sites, sum(new_starts["4"][3:]))
        assert answer == (key == labels[1], key == labels[2]) and marks[1] > marks[0]
        if key != "blank":
            assert trial["exterior"] == old[key]["exterior"]
        return dict(
            selectorCredit=credit,
            priorPayer=actual["ticket"][0],
            grantLabel=key,
            symbolPulses=pulses,
            closingCredit27=book[-1][3],
            localAnswer4=[int(x) for x in answer],
            markerCredits4=marks,
        )

    runs = {}
    for mode, rows in d["trials"].items():
        assert len(rows) == (64 if mode == "primary" else N)
        runs[mode] = [
            decode(t, i + 1 + int(mode == "offset"), mode) for i, t in enumerate(rows)
        ]
    for i in range(N):
        assert d["trials"]["primary"][i + 1] == d["trials"]["offset"][i]
        assert (
            d["trials"]["primary"][i]["report"] == d["trials"]["rotated"][i]["report"]
        )
    base = runs["primary"][:N]

    def counts(rows):
        tally = Counter(t["grantLabel"] for t in rows)
        return [tally[k] for k in labels]

    as_measured = {}
    for key, group in (
        ("primary", base),
        ("endpoint64", runs["primary"]),
        ("offset", runs["offset"]),
        ("rotated", runs["rotated"]),
        ("held", runs["held"]),
    ):
        as_measured[key] = dict(
            counts=counts(group), blank=sum(t["grantLabel"] == "blank" for t in group)
        )
    assert all(
        as_measured[k]["counts"] == [21] * 3 for k in ("primary", "offset", "rotated")
    )
    assert as_measured["held"] == dict(counts=[0] * 3, blank=63)
    assert as_measured["endpoint64"]["counts"] == [22, 21, 21]
    changes = {}
    for label, arm in d["transfers"].items():
        before, after = map(int, label.split("-"))
        pos = arm["credit"] - 1
        assert pos == next(
            i for i, row in enumerate(base) if row["grantLabel"] == labels[before]
        )
        read = decode(arm["trial"], pos + 1, "ordinary", after)
        assert read["grantLabel"] == labels[after]
        paired = base.copy()
        paired[pos] = read
        count = counts(paired)
        inner = entropy([count[0], sum(count[1:])])
        outer = entropy(count)
        changes[label] = dict(
            counts=count,
            newTrial=read,
            priorTrial=base[pos],
            innerEntropy=inner,
            outerEntropy=outer,
            conditionalExteriorEntropy=outer - inner,
            meanLogWidth=sum(count[1:]) * log(2) / N,
        )

    def slope(fwd, rev, field):
        return (changes[fwd][field] - changes[rev][field]) * N / 2

    slopes = {}
    for fwd, rev in (("0-1", "1-0"), ("1-2", "2-1")):
        values = {
            f: slope(fwd, rev, f)
            for f in (
                "innerEntropy",
                "outerEntropy",
                "conditionalExteriorEntropy",
                "meanLogWidth",
            )
        }
        if fwd == "0-1":
            assert abs(values["innerEntropy"] + log(2)) < 0.001 and values[
                "innerEntropy"
            ] < -log(2)
            assert isclose(values["meanLogWidth"], log(2), abs_tol=1e-12)
        else:
            assert max(map(abs, values.values())) < 1e-12
        assert isclose(values["outerEntropy"], 0, abs_tol=1e-12)
        assert isclose(
            values["innerEntropy"] + values["conditionalExteriorEntropy"],
            0,
            abs_tol=1e-12,
        )
        slopes[fwd] = values

    def transfer_ratios(count):
        a, b, c = count
        return dict(
            inner=str(Fraction(a, b + c)),
            outer=str(Fraction(a, b)),
            withinDoubletInner="1",
            withinDoubletOuter=str(Fraction(b, c)),
        )

    for name in ("primary", "endpoint64"):
        factors = transfer_ratios(as_measured[name]["counts"])
        assert Fraction(factors["outer"]) / Fraction(factors["inner"]) == 2
    return dict(
        sourceSettings=labels,
        classes=classes,
        runs=runs,
        finiteCounts=as_measured,
        changedTrials=changes,
        centredDifferences=slopes,
        tangentRatios={
            k: transfer_ratios(as_measured[k]["counts"])
            for k in ("primary", "endpoint64")
        },
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    o = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    result = run()
    raw = json.dumps(result, separators=(",", ":"), sort_keys=True).encode()
    p = HERE / "readings.json.gz"
    if o.record:
        p.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
    print(result["finiteCounts"])
    print(result["tangentRatios"])
    print(result["centredDifferences"])
