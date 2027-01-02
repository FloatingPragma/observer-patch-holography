"""Two independent changes of the probabilities on the same 640 records."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "read.py"))
R = F["R"]
load = F["load"]


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    geo = load(R["CUT"] / "books-202-1500.json.gz")
    sites = {int(h): v for h, v in geo["sites"].items()}
    sink = geo["sink"]
    cuts = list(run_path(str(R["CUT"] / "shared/measure.py"))["rims"](sites, sink))
    arms = load(R["FRESH"] / "books.json.gz")["1522"]["arms"]
    previous = load(HERE.parent / "all.json.gz")["1522"]
    trips = load(HERE / "trips.json.gz")
    trials = [(j, m) for j in trips for m in trips[j]]
    assert len(trials) == 640

    def paid(h, v):
        j, m = v
        return (arms[j]["source"].get(str(h), ""), previous[j][m].get(str(h), ""))

    def receipts(h, v):
        return F["payers"](sites, h, bytes.fromhex("".join(paid(h, v))))

    def reports(v):
        first = receipts(2, v)[:1] == (1,)
        return first and receipts(55, v)[:1] == (74,), first and receipts(191, v)[
            2:3
        ] == (236,)

    def flight(v):
        j, m = v
        return F["read_trip"](sites, sink, 226, trips[j][m]["226"])

    def features(out):
        caller, listener, back = out
        e, f = caller[1:2] == (181,), listener[:1] == (328,)
        return e, f, e and f, back == 4

    # These are positive coincidences. A blank is never needed for a hit.
    by_trial = {v: flight(v) for v in trials}
    baseline = tuple(
        sum(flags)
        for flags in zip(
            *(reports(v) + features(by_trial[v]) for v in trials), strict=True
        )
    )
    assert baseline == (5, 4, 303, 217, 165, 177)
    print("Baseline hits", baseline)
    prior_trip = None
    for donor in (0, 3):
        four = list(product((f"2/{donor}", f"3/{donor}"), ("185", "187")))
        assert [receipts(2, v)[0] for v in four] == [1, 1, 9, 9]
        assert [receipts(191, v)[2] for v in four] == [236, 148, 236, 148]
        assert [receipts(55, v)[0] for v in four] == (
            [74, 80, 74, 80] if donor == 0 else [32] * 4
        )
        labels = {h: tuple(paid(h, v) for v in four) for h in sites}
        for h in sites:
            group = [h, *(k for k in sites[h]["near"] if k in sites)]
            a, b, c, d = zip(*(labels[x] for x in group), strict=True)
            assert Counter((a, d)) == Counter((b, c))
        # Net credit changes at fully cleared homes are also fixed by
        # these books. Check the whole interior jointly with both endpoints.
        different = {h for h, (a, b, c, d) in labels.items() if a != b or c != d}
        assert not different & {226, 389}
        assert len(different) == (15 if donor == 0 else 12)
        assert different & cuts[8][0] == ({55, 80, 144} if donor == 0 else set())
        assert not different & cuts[6][0]
        assert different & cuts[7][0] == ({55} if donor == 0 else set())
        assert len(set(labels[226])) == 1
        outs = [by_trial[v] for v in four]
        if prior_trip is not None:
            assert prior_trip == outs
        prior_trip = outs
        assert [y[2] for y in outs] == [1, 1, 2, 4]
        shifts = tuple(
            a - b - c + d
            for a, b, c, d in zip(
                *(reports(v) + features(by_trial[v]) for v in four), strict=True
            )
        )
        assert shifts == (int(donor == 0), 1, 1, 1, 1, 1)
        print(donor, shifts)
    # Keep the control specific to the measured outputs.
    assert trips["3/0"]["187"]["226"] != trips["3/3"]["187"]["226"]


if __name__ == "__main__":
    check()
