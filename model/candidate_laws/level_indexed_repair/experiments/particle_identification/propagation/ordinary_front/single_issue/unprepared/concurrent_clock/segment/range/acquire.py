"""Survey both actual paths by calibrated grants on copies of the early-pilot gate."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
PILOT = run_path(str(HERE.parent / "acquire.py"))
CONT = PILOT["CONT"]
DOSE = 512


def data():
    prior = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    arm = prior["arms"]["both"]
    parent, path, names = PILOT["OLD"]["specimen"](329)
    assert path == prior["path"] and path[:3] == [1340, 1459, 1582]
    routes = [path[2:], arm["pilot"]]
    members = sorted(set(routes[0]) | set(routes[1]))
    sites = [int(v) for v in np.flatnonzero(parent.a.active)]
    assert len(sites) == 6426
    # Unadmitted reservations supply journal capacity for the altered pilot doors.
    base = CONT["reserve"](parent, [1582, *members, *members])
    assert list(np.flatnonzero(base.stock[:-1] > 1)) == [1340]
    assert np.all(base.stock[sites] >= 1) and base.stock[3432] == 1
    base.stock[3432] -= 1
    base.stock[-1] += 1
    for u, credit, debit, old, new in arm["changes"]:
        assert (base.credit[u], base.debit[u], base.hand[u]) == (credit, debit, old)
        base.hand[u] = new
    CONT["admit"](base, [1582], limit=0)
    assert arm["funds"] == [int(base.credit[1582]), int(base.debit[1582])]
    # Include the counterpart on every measured door, as well as every surplus.
    watched = sorted(
        set(members)
        | {int(v) for u in members for v in base.near[u] if v != base.a.sink}
    )
    assert base.a.sink not in watched
    roster = {
        u: [
            base.near[u].tolist(),
            base.priority[u].tolist(),
            int(base.hand[u]),
            int(base.debit[u]),
            int(base.credit[u]),
        ]
        for u in watched
    }

    def survey(opening, source):
        bank = CONT["reserve"](opening, {} if source is None else {source: DOSE})
        CONT["admit"](bank, {} if source is None else {source: DOSE})
        assert bank.settled and np.all(bank.stock[sites] == 1)
        words = {
            v: bank.words(v)[opening.debit[v] + opening.credit[v] :].tobytes().hex()
            for v in watched
        }
        return bank, dict(
            books=words, collected=int(bank.stock[-1] - opening.stock[-1])
        )

    cleared, blank = survey(base, None)
    assert blank["collected"] == 1
    # Every sale relative to the pilot-only blank has a matching worker receipt
    # at the second end, or contributes to the additional collector debits.
    rows = {}
    for u in members:
        trial, rows[u] = survey(base, u)
        assert rows[u]["collected"] == DOSE + 1
        if u in (1582, routes[0][9], routes[1][13], 3432):
            follow, held = survey(cleared, u)
            assert held["collected"] == DOSE
            assert np.array_equal(trial.sent - cleared.sent, follow.sent - cleared.sent)
            rows[u]["after"] = held["books"]
    return dict(
        dose=DOSE,
        sink=base.a.sink,
        routes=routes,
        addresses={v: names[v] for v in watched},
        roster=roster,
        blank=blank,
        rows=rows,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(data(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("Reproduced both path surveys and four independent post-clearance controls.")
