"""Release a second unit into the region already traversed by a counted flight."""

from dataclasses import replace
from pathlib import Path
import gzip
import json
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ENERGY = runpy.run_path(str(HERE.parents[1] / "flight_field_energy/acquire.py"))
FIELD = ENERGY["FIELD"]
BENCH, S, LOSS = (ENERGY[k] for k in ("BENCH", "S", "LOSS"))
peers, reserve, admit, words = (
    ENERGY[k] for k in ("peers", "reserve", "admit", "words")
)
MOUNTS = {
    "base": "011021",
    "matched": "101000",
    "held": "101001",
    "one_door": "101000",
    "compensated": "001001",
}
CLOSE = {1617: 1992, 1996: 1999, 1601: 160}


def experiment(width, mount, source, timing, marked):
    mesh, loc, stock, hand = BENCH["base"](width, 2, 1)
    for j, u in enumerate(BENCH["SHUTTERS"]):
        stock[loc(u)] = int(j % 3 == 2)
    for u in (160, 162, 189, 1992, 1999, *CLOSE):
        stock[loc(u)] = 0
    for u, k in zip(ENERGY["DORMANT"][1], MOUNTS[mount], strict=True):
        hand[loc(u)] = int(k)
    for u, v in ((1936, 2033), *CLOSE.items()):
        hand[loc(u)] = peers(u).index(v)
    assert hand[loc(2033)] == peers(2033).index(2038)
    if mount in ("one_door", "compensated"):
        hand[loc(2038)] = peers(2038).index(2033)
    mask = np.zeros_like(mesh.mask)
    mask[loc(1936)] = marked
    cold = S["Settlement"](replace(mesh, stock=stock, hand=hand, mask=mask)).advance()
    assert cold.settled and not words(cold)
    donor = {"flight": 1940, "local": 1994, "dark": 189}[source]
    bank = reserve(cold, [loc(donor)])
    admit(bank, [loc(donor)], limit=0)
    if timing == "capture" or source == "dark":
        bank.advance()
        assert bank.settled
    else:
        while not bank.credit[loc(2011)]:
            assert not bank.settled
            bank.advance(limit=1)
        assert bank.credit[loc(2011)] == 1 and bank.debit[loc(2011)] == 0
    before = FIELD["snapshot"](cold, loc)
    after = FIELD["snapshot"](bank, loc)
    choices = {}
    for active, site in (("on", 1936), ("off", 162)):
        trial = reserve(bank, [loc(site)])
        admit(trial, [loc(site)])
        assert trial.settled and not trial.stock[mesh.sink]
        final = words(trial)
        cost = {u: ENERGY["price"](trial, loc, u) for u in CLOSE.values()}
        assert all(trial.debit[loc(u)] == trial.credit[loc(u)] == 0 for u in CLOSE)
        funding = {loc(u): 2 for u in CLOSE}
        report = reserve(trial, funding)
        admit(report, funding, limit=0)
        for u in CLOSE:
            assert LOSS["attempt"](report, loc(u))
        choices[active] = dict(donor=site, final=final, cost=cost, closed=words(report))
    return dict(donor=donor, initial=before, atProbe=after, shots=choices)


def acquire(width):
    rows, names = {}, set()
    for mount in MOUNTS:
        sources = (
            ("local", "dark")
            if mount in ("one_door", "compensated")
            else ("flight", "local", "dark")
        )
        for source in sources:
            for timing in ("pass", "capture"):
                for marked in (0, 1):
                    row = experiment(width, mount, source, timing, marked)
                    rows[f"{mount}/{source}/{timing}/{marked}"] = row
                    for cut in (row["initial"], row["atProbe"]):
                        for report in cut["doorReports"].values():
                            names.update(report)
                    for shot in row["shots"].values():
                        names.update(shot["closed"])
                        for attempts in shot["cost"].values():
                            for _, rep in attempts:
                                names.update(rep)
    return dict(
        rows=rows,
        roster={u: peers(int(u)) for u in names},
        faces=[FIELD["FACE"], FIELD["ADJACENT"]],
        mounts=MOUNTS,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(15)
    assert data == acquire(16)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "All 104 probe-on/off exposures and paired face readings match on both physical collars."
    )
