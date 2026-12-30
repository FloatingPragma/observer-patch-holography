"""Nine clocked outlets follow one actual deposit through one continuous assay."""

from pathlib import Path
from runpy import run_path
import ctypes
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "receipt_phase/acquire.py"))
D = run_path(str(HERE.parent / "departure_residue/acquire.py"))
S = run_path(str(HERE / "schedule.py"))
OLD, G = A["FLIGHT"], A["G"]
CREW = G["REMOTE"]
P, Y, Z = D["P"], D["Y"], D["Z"]
PILOTS = {
    32670726: 32670723,
    32674305: 32674310,
    32676864: 32676871,
    33358340: 32670723,
    33358348: 33363987,
    33358366: 33358363,
    33360903: 33360898,
    33363974: 33363971,
    33363996: 33363987,
}


def course(cut, site):
    pilot_sites = sorted(set(PILOTS.values()))
    roster = sorted({v for u in (*CREW, *pilot_sites) for v in (u, *G["PEERS"](u))})
    ids = cut.ids
    assert set(G["OUT"]) == set(PILOTS)
    assert all(u in ids for u in roster)
    assert all(PILOTS[v] in G["PEERS"](v) for v in PILOTS)
    assert all(set(G["PEERS"](u)).isdisjoint(CREW) for u in pilot_sites)
    parent = OLD["Lab"](OLD["clone"](cut.b, ids, space=20000, roster=roster), ids)
    assert parent.b.stock[ids[site]] == 2
    parent.park(site)
    for v in (*CREW, *pilot_sites):
        if parent.b.stock[ids[v]] == 0:
            parent.funds(v, 1)
        assert parent.b.stock[ids[v]] == 1
    graph = {
        v: [
            [parent.names.get(int(i)) for i in mapping[ids[v]]]
            for mapping in (parent.b.near, parent.b.priority)
        ]
        for v in roster
    }
    for v in (*CREW, *pilot_sites):
        assert graph[v][0] == list(G["PEERS"](v))
    data = dict(
        site=site,
        pilots=PILOTS,
        graph=graph,
        initial=parent.price_state(CREW),
        warm=S["WARM"],
        arms={},
    )
    donors = S["schedule"]()
    for kind in ("held", "redeemed", "fresh"):
        lab = OLD["Lab"](OLD["clone"](parent.b, ids, space=20000, roster=roster), ids)
        b = lab.b
        old = b.debit + b.credit
        starts = {v: [int(b.debit[ids[v]]), int(b.credit[ids[v]])] for v in roster}
        if kind == "redeemed":
            b.stock[b.a.sink] -= 1
        if kind != "held":
            lab.funds(site, 1)
        # The seven clock pilots also pay real jobs. None has a working
        # neighbour; no clock grant can fund a science payment.
        clock_actions = []
        for v in pilot_sites:
            i = ids[v]
            clock_actions.extend((-i - 1, 3, i, i, i))
        for donor in (None, *donors):
            if donor is not None:
                lab.funds(donor, 1)
            while True:
                paid = False
                for u in CREW:
                    i = ids[u]
                    n = int(b.stock[i]) - 1
                    if n > 0:
                        lab.command([i] * n)
                        paid = True
                if not paid:
                    break
            lab.command(clock_actions)
        data["arms"][kind] = dict(books=lab.pages(old), start=starts)
    assert data["arms"]["fresh"] == data["arms"]["redeemed"]
    return data


def run(width, sense):
    stem = f"{width}/{sense}/"
    tickets, cuts = A["flight"](width, sense)
    data = {}
    for site in (P, Y):
        print(stem, site, flush=True)
        row = course(cuts[site], site)
        row.update(tickets=tickets, mode="P" if site == P else "Y")
        data[stem + row["mode"]] = row
    saved = []
    record, _, _ = D["free_flight"](
        width,
        sense,
        [D["N"], Z],
        "original",
        on_arrival=lambda bank: saved.append(bank.copy()),
    )
    (cut,) = saved
    print(stem, Z, flush=True)
    row = course(cut, Z)
    row.update(tickets=record["tickets"], mode="Z")
    data[stem + "Z"] = row
    return data


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = run(5, 1) | run(6, -1)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "receipts.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
