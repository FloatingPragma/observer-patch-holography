"""Pair the source intervals, sequential ring survey and final paid decision."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SIX = HERE.parent
FREE = SIX.parent / "free_return"
sys.path.insert(0, str(SIX))
from read_modes import (  # noqa: E402
    GATES,
    RING,
    after_source,
    book,
    incidence,
    load,
    measure,
    response_modes,
    shape,
)  # noqa: E402

sys.path.insert(0, str(FREE))
from source_records import source_archive  # noqa: E402


def task(sites, raw):
    rows, _, _, sent, hits, _, _ = incidence(sites, book(raw))
    assert sent.keys() == hits.keys()
    local = [r for r in rows if r[0] == 26]
    (pay,) = [r for r in local if r[3] < 3]
    (marker,) = [r for r in local if r[3] >= 3 and r[4][0] == 13]
    (offer,) = [r for r in local if r[3] >= 3 and r[4][0] == 47]
    assert offer[1] < pay[1]
    return pay[1] < marker[1], dict(
        payment=pay[:5],
        otherEnd=rows[hits[pay[4]]][:3],
        marker=marker[:5],
        funding=offer[:5],
    )


def check():
    data = load(HERE / "books.json.gz")
    prior = source_archive(1503)
    cold = {int(h): v for h, v in prior["sites"].items()}
    flights = load(FREE / "held-books.json.gz")
    p = [
        [Q(v, 40) for v in row]
        for row in json.loads((SIX / "readings.json").read_text())["counts"]
    ]
    measured = {}
    for m in range(16):
        before = after_source(
            cold, book(prior["modes"]["location"]["runs"][str(m)]["words"])
        )
        bits = [before[h]["debit"] - before[h]["credit"] - 3 for h in (0, 2, 4, 6)]
        xy = (sum(bits[2:]), sum(bits[:2]))
        at = before
        c47 = []
        for i, w in enumerate(flights[f"1503/{m}"]["flights"], 1):
            w = book(w)
            tape = w.get(47, b"")
            # The paid discharge is followed by the next externally admitted
            # unit. Each interval actually changes 47's local entry number.
            assert tape
            if i in (7, 14, 43):
                c47.append(sum(v & 7 >= 3 for v in tape))
            at = after_source(at, w)
        a, b, c = c47
        assert (2 - a // 3 - int(c % 3 == 0), 2 - int(b == 0) - int(c >= 3)) == xy
        for order in ("forward", "reverse") if m in (0, 3) else ("forward",):
            arm = data[f"{m}/{order}"]
            assert c47 == arm["countsAt47"]
            sites = at
            assert len(arm["gateMarks"]) == 9 and sorted(arm["callers"]) == sorted(
                (47, 13, *GATES)
            )
            for idx, (h, w) in enumerate(
                zip(arm["callers"], arm["words"], strict=True)
            ):
                assert arm["gateMarks"][idx] == [
                    sites[g]["debit"] + sites[g]["credit"] for g in GATES
                ]
                n, flow, _ = measure(sites, w, (h, 40) if h in RING else None)
                j = RING.index(h) if h in RING else GATES.index(h)
                if h in GATES:
                    assert flow[h, RING[j]] == 40
                assert n == [40 * x for x in p[j]]
                sites = after_source(sites, book(w))
            assert arm["gateMarks"][-1] == [
                sites[g]["debit"] + sites[g]["credit"] for g in GATES
            ]
            readings = {}
            for mode, raw in arm["tasks"].items():
                early, receipt = task(sites, raw)
                yes = sum(xy) % 2 == 0
                assert early == dict(true=yes, reverse=not yes, blind=True)[mode]
                readings[mode] = receipt
            if order == "forward":
                measured[m] = dict(
                    local47=c47,
                    sourceCounts=xy,
                    early=yes,
                    paidEvidence=readings if m in (0, 1) else None,
                )
    assert len(data) == 18
    reference = {(x, y): Q(0) for x in range(3) for y in range(3)}
    for m, r in measured.items():
        reference[r["sourceCounts"]] += Q(2 + (-1) ** m.bit_count(), 32)
    marg = (Q(1, 4), Q(1, 2), Q(1, 4))
    for (x, y), n in reference.items():
        assert n / (marg[x] * marg[y]) == Q(1, 2) * 3 ** int((x + y) % 2 == 0)
    return dict(
        opening=1503,
        surveyWindows=len(data) * 8,
        paidTrials=3 * len(data),
        sourceAndDeadline=measured,
        slowTriangle=shape(p, response_modes(p)[Q(1, 2)]),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(check(), indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print(
        "The source, eight marked area exposures and three deadline readings agree on one continued history per source."
    )
