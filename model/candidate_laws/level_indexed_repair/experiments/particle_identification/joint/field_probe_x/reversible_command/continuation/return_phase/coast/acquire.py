"""Repeat the optical detector purchases on an uninterrupted, independently witnessed clock."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
PHASE = HERE.parent
A = run_path(str(PHASE / "acquire.py"))
R = A["RIG"]
LAB = A["LAB"]
N, W, P, Z = A["CAL"]["CREW"]
CREW = (N, W, P, Z)
H = min(set(R["PEERS"](Z)) - {N})
TICKS = 96
ROSTER = sorted(R["ROSTER"] | set(R["PEERS"](H)))
assert set(R["PEERS"](H)) & set(CREW) == {Z}


def trial(base, protocol, dose, order, installed=True, stride=1):
    lab = LAB["Lab"](LAB["clone"](base.b, base.ids, space=800, roster=ROSTER), base.ids)
    b = lab.b
    assert not b.mask.any()
    old = b.credit + b.debit
    before = lab.price_state(ROSTER)
    chart = {
        u: [
            [lab.names.get(int(j)) for j in arr[lab.ids[u]]]
            for arr in (b.near, b.priority)
        ]
        for u in ROSTER
    }
    pilot = []
    events = []
    funds = []
    reserve = int(b.stock[lab.ids[H]] == 0)
    if installed and reserve:
        lab.funds(H, 1)
    if protocol == "batch":
        lab.funds(Z, dose)
        funds.append((0, Z, dose))
    for mark in range(1, TICKS + 1):
        if installed:
            lab.funds(H, 3)
            for _ in range(3):
                lab.command([lab.ids[H]])
                ticket = lab.ticket(H)
                pilot.append(ticket)
                lab.park(ticket[1])
            assert sum(t[1] == Z for t in pilot[-3:]) == 1
        ready = lambda u: b.stock[lab.ids[u]] > 1
        supplied = sum(f[-1] for f in funds)
        if protocol == "paced" and supplied < dose and not any(map(ready, CREW)):
            lab.funds(Z, 1)
            funds.append((mark, Z, 1))
        if mark % stride:
            continue
        for u in order:
            if ready(u):
                lab.command([lab.ids[u]])
                events.append([mark, lab.ticket(u)])
    assert not any(ready(u) for u in CREW)
    assert sum(f[-1] for f in funds) == dose
    assert len(pilot) == (3 * TICKS if installed else 0)
    pages = lab.pages(old)
    assert 2 * (len(events) + len(pilot)) == sum(len(w) // 2 for w in pages.values())
    return dict(
        before=before,
        after=lab.price_state(ROSTER),
        funds=funds,
        reserve=reserve,
        science=events,
        pilot=pilot,
        pages=pages,
        chart=chart,
    )


def campaign(width, sense):
    _, (cut,) = R["FORK"]["catch"](width, sense, P, True, stop_numbers=(7,))
    commissioned, setup = R["commissioned"](cut, N)
    out = {}
    for name, order in [("NWPZ", CREW), ("ZPWN", tuple(reversed(CREW)))]:
        for mode, dose in [
            ("batch", 0),
            ("batch", 1),
            ("batch", 18),
            ("batch", 36),
            ("paced", 18),
            ("paced", 36),
        ]:
            for installed in (False, True):
                key = f"{name}/{mode}/{dose}/{int(installed)}"
                out[key] = trial(commissioned, mode, dose, order, installed)
        for waypoint in (W, P, Z):
            flight, (incoming,) = R["FORK"]["catch"](
                width, sense, waypoint, True, stop_numbers=(6,)
            )
            assert flight["tickets"][5][1] == W
            for retained in (False, True):
                branch = R["copy"](incoming)
                if not retained:
                    branch.park(W)
                out[f"{name}/caught-{waypoint}/{int(retained)}/1"] = trial(
                    branch, "batch", 0, order
                )
    return dict(setup=setup, trials=out)


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--record"])
    data = {str(w): campaign(w, s) for w, s in [(5, 1), (6, -1)]}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    f = HERE / "books.json.gz"
    if sys.argv[1:]:
        with f.open("xb") as g:
            g.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(f.read_bytes())
    print(
        "Verified",
        sum(len(p["trials"]) for p in data.values()),
        "native exposures at two collars.",
    )
