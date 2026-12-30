"""Receive or synthesize a pulse at the ring entrance; open a fourth observer's book."""

from collections import Counter
from copy import deepcopy
from functools import lru_cache
from unittest.mock import patch
import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
RIG = A["RIG"]
PROGRAMS = {
    "pass": (0, 0),
    "loan": (1, 0),
    "late_debit": (0, -1),
    "balanced": (1, -1),
    "absorb": (-1, 1),
}


def shots(reverse, delay, arm, reference, surveys=None):
    b, coord, _ = RIG["WIDE"](44, reverse)
    names, _, contacts = RIG["RIG"]["layout"](202)
    fourth = (10, -3)

    def name(i):
        return 2 * int(b.a.names[i // 2]) + int(i % 2)

    ix = {h: i for i, h in enumerate(b.a.names)}

    def idx(u):
        return 2 * ix[u // 2] + u % 2

    anchor, clock = map(idx, (A["ANCHOR"], A["CLOCK"]))
    slot = 3 + list(b.priority[anchor]).index(clock)
    named = [
        (name(coord[x]), name(coord[contacts(x)[2]]))
        for x in (*RIG["RIG"]["STATIONS"], fourth)
    ]
    all_sites = set(A["RING"])
    for u, c in named:
        all_sites.update(name(i) for i in b.near[idx(u)])
        all_sites.add(u)
    for u in A["RING"]:
        all_sites.update(name(i) for i in b.near[idx(u)])
    roster = {u: idx(u) for u in all_sites}
    charts = {
        u: [[name(i) for i in a[k]] for a in (b.near, b.priority)]
        for u, k in roster.items()
    }
    src = coord[RIG["CENTRE"]]
    m = coord[contacts(RIG["CENTRE"])[1]]
    sm = 3 + list(b.priority[src]).index(m)
    if delay:
        while sm not in b.words(src):
            b.advance(limit=1, reverse=reverse)
    early = []
    for j in RIG["ARMS"][arm]:
        for p in RIG["PATHS"][j][:-1]:
            early.append(RIG["BASE"]["PAY"](b, coord[p]))
    assert early == reference["early"]
    panels = {}
    # A local clock determines every intervention. Retain only real local
    # books; service-layer labels do not enter the fourth observer's readout.
    for label in PROGRAMS if arm in ("blank", "both") else ("pass",):
        child = deepcopy(b)
        escrow = 1
        assert child.stock[child.a.sink] >= 0
        dates = Counter()
        pending = None
        interventions = []
        for _ in range(68):
            old = int(child.debit[anchor] + child.credit[anchor])
            view = A["PAY"].__globals__["View"](
                *(getattr(child, k).ctypes.data for k in A["PAY"].__globals__["FIELDS"])
            )
            err = (
                A["PAY"]
                .__globals__["native"]()
                .advance(
                    ctypes.byref(view),
                    child.a.sink,
                    child.a.bea,
                    child.front.shape[1],
                    int(reverse),
                    1,
                )
            )
            assert not err
            assert int(child.stock.sum()) + escrow == int(b.stock.sum()) + 1
            new = child.words(anchor)[old:].tolist()
            if pending is not None:
                assert all(w < 3 for w in new)
                if (
                    surveys is not None
                    and not delay
                    and (arm, label)
                    in (("both", "pass"), ("blank", "loan"), ("blank", "balanced"))
                ):
                    ring = A["RING"]
                    ground = [
                        next(v for v in charts[u][0] if v not in ring) for u in ring
                    ]
                    watch = {u: roster[u] for u in (*ring, *ground, A["CLOCK"])}
                    book = {
                        f"{source}/{dose}": A["purchase"](
                            child, watch, ring, watch, source, dose, reverse
                        )
                        for source, dose in [(None, 0), *((u, 40) for u in ring)]
                    }
                    surveys[f"{int(reverse)}/{arm}/{label}/{pending}"] = {
                        "stock": [int(child.stock[roster[u]]) for u in ring],
                        "hand": [int(child.hand[roster[u]]) for u in ring],
                        "bids": book,
                    }
                pending = None
            if slot in new:
                t = child.words(anchor).tolist().count(slot)
                if t in (6 + delay, 7 + delay):
                    delta = PROGRAMS[label][t - 6 - delay]
                    prior = int(child.stock[anchor])
                    assert prior + delta >= 1
                    child.stock[anchor] += delta
                    escrow -= delta
                    assert escrow >= 0
                    pending = t
                    dates[t] += 1
                    interventions.append([t, old + len(new), prior, delta])
        assert len(dates) == 2 and set(dates.values()) == {1}
        pages = {u: child.words(k).tobytes().hex() for u, k in roster.items()}
        if label == "pass":
            assert all(
                reference["books"][str(u)].startswith(w)
                for u, w in pages.items()
                if str(u) in reference["books"]
            )
        panels[label] = dict(interventions=interventions, pages=pages)
    return dict(stations=named, chart=charts, panels=panels)


@lru_cache(maxsize=1)
def opening(stripe, outer):
    # Change the quiet collar independently of the width of the striped opening.
    wide = run_path(str(HERE.parent / "wider.py"))
    build = wide["opening"].__wrapped__
    with patch.dict(build.__globals__, WINDOW=lambda _: wide["WINDOW"](outer)):
        a, coords = build(stripe, False)
    from engine import Settlement

    return Settlement(a), coords


def comparison(stripe, outer, reverse, delay, arm, shift, trigger_jobs=None):
    template, coord = opening(stripe, outer)
    b = deepcopy(template)
    _, _, contacts = RIG["RIG"]["layout"](202)

    def physical(i):
        return int(b.a.names[i // 2]) * 2 + int(i % 2)

    points = [*RIG["RIG"]["STATIONS"], (10, -3), (13, -3)]
    source = (shift, 0)
    clock = contacts(source)[1]
    published = RIG["PATHS"]
    paths = [[(x + shift, y) for x, y in path] for path in published]
    enrolled = {source, clock, *(p for path in paths for p in path)}
    for p in (*points, source):
        enrolled.add(p)
        enrolled.update(contacts(p))
    roster = {physical(coord[p]): coord[p] for p in enrolled}
    charts = {
        u: [[physical(i) for i in q[k]] for q in (b.near, b.priority)]
        for u, k in roster.items()
    }
    start = {u: [int(b.stock[i]), int(b.hand[i])] for u, i in roster.items()}
    slots = {
        p: 3 + list(b.priority[coord[p]]).index(coord[contacts(p)[2]]) for p in points
    }
    trigger = 3 + list(b.priority[coord[source]]).index(coord[clock])
    clock_due = 2 * (shift // 3) + delay
    steps = 0
    while sum(v == trigger for v in b.words(coord[source]).tolist()) < clock_due:
        b.advance(limit=1, reverse=reverse)
        steps += 1
        assert steps <= 35
    at = {u: len(b.words(i)) for u, i in roster.items()}
    paid = []
    for path_id in RIG["ARMS"][arm]:
        path = paths[path_id]
        for x, y in zip(path, path[1:]):
            ticket = RIG["BASE"]["PAY"](b, coord[x])
            assert ticket and list(map(int, ticket[:2])) == [
                physical(coord[x]),
                physical(coord[y]),
            ]
            paid.append(ticket)
    # These local receivers enroll three input ports and their following
    # issues; per-layer word lengths permit a clock-free intake to be identified.
    lengths = []
    trigger_index = coord[source]
    target = at[physical(trigger_index)] + 5
    probe = {} if stripe == 68 and shift and arm in ("blank", "both") else None
    for _ in range(52 - steps):
        prev = len(b.words(trigger_index))
        b.advance(limit=1, reverse=reverse)
        word = b.words(trigger_index)
        if probe is not None and trigger_jobs is not None:
            if not probe and len(word) == target:
                mark = "serial"
            elif (
                "serial" in probe
                and "next_clock" not in probe
                and trigger in word[prev:]
            ):
                mark = "next_clock"
            else:
                mark = None
            if mark is not None:
                price = {}
                for grant in (0, 1):
                    cp = deepcopy(b)
                    cp.stock[trigger_index] += grant
                    cuts = {u: len(cp.words(i)) for u, i in roster.items()}
                    tickets = []
                    while t := A["PAY"](cp, trigger_index):
                        tickets.append(t)
                    price[grant] = dict(
                        tickets=tickets,
                        words={
                            u: cp.words(i)[cuts[u] :].tobytes().hex()
                            for u, i in roster.items()
                        },
                    )
                probe[mark] = [len(word), price]
                trigger_jobs[f"{reverse}/{delay}/{arm}"] = probe
        lengths.append(
            {str(physical(coord[p])): len(b.words(coord[p])) for p in (*points, source)}
        )
    pages = {u: b.words(i).tobytes().hex() for u, i in roster.items()}
    return dict(
        pages=pages,
        charts=charts,
        stocks=start,
        cuts=at,
        tickets=paid,
        stations=[
            [physical(coord[p]), physical(coord[contacts(p)[2]])] for p in points
        ],
        trigger=[physical(coord[source]), physical(coord[clock]), clock_due, steps],
        pulse_slots=[slots[p] for p in points],
        lengths=lengths,
    )


def extended(trigger_jobs):
    data = {}
    for stripe, outer, reversals in (
        (44, 47, (0,)),
        (44, 51, (1,)),
        (44, 75, (0, 1)),
        (68, 75, (0, 1)),
    ):
        for reverse in reversals:
            for delay in (0, 1):
                for shift in (0, 6):
                    key = f"{stripe}/{outer}/{reverse}/{delay}/{shift}"
                    data[key] = {
                        arm: comparison(
                            stripe, outer, reverse, delay, arm, shift, trigger_jobs
                        )
                        for arm in RIG["ARMS"]
                    }
            print(
                stripe,
                outer,
                reverse,
                "compared both launches and source clocks",
                flush=True,
            )
    return data


def native_atlas(stripe):
    study = run_path(str(HERE / "read_release.py"))
    dist = study["G"]["REGION"](study["CENTRE"], 66)
    b, _ = opening(stripe, 75)
    a = b.a
    ix = {int(h): j for j, h in enumerate(a.names)}

    def name(k):
        return -1 if k < 0 or k == a.sink else 2 * int(a.names[k // 2]) + int(k % 2)

    def rows():
        for h in sorted(dist):
            for bit in (0, 1):
                u = 2 * ix[h] + bit
                yield [
                    name(u),
                    bool(a.active[u]),
                    [name(i) for i in a.near[u]],
                    [name(i) for i in a.priority[u]],
                    int(a.stock[u]),
                    int(a.hand[u]),
                    int(a.mask[u]),
                ]

    return study["digest"](rows())


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    old = json.loads(gzip.decompress((HERE.parent / "wider.json.gz").read_bytes()))
    out = {}
    surveys = {}
    for key, arms in old.items():
        _, _, rev, d = map(int, key.split("/"))
        out[key] = {
            arm: shots(bool(rev), d, arm, ref, surveys) for arm, ref in arms.items()
        }
        print(key, "timed source receipts and fourth receiver", flush=True)
    out["surveys"] = surveys
    trigger_jobs = {}
    out["extended"] = extended(trigger_jobs)
    out["trigger_jobs"] = trigger_jobs
    out["atlas"] = {str(r): native_atlas(r) for r in (44, 68)}
    raw = json.dumps(out, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "release.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
