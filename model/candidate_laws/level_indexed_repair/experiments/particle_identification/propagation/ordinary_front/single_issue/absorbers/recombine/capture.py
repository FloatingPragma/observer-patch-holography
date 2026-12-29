"""Full, unrestricted 158 releases through two balanced face arms to the original jobs."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "capture.py"))
BASE = OLD["BASE"]
reserve, admit = OLD["reserve"], OLD["advance_reserved"]
TARGET, WATCH, PILOT = (OLD[k] for k in ("TARGET", "WATCH", "PILOT"))
S, F, J, V, GUARD = 158, 155, 238, 233, 215
FACES = ((148, 243, 246, 241, 144, 151), (138, 143, 136, 225, 230, 229))
LEADS = ((241, 200, 207, 202, 219, 212, 235, J), (225, 176, 183, 180, 227, 248, 237, J))
OUTPUTS = (
    (V, 208, 393, 398, 397, 408, 387, 390),
    (
        V,
        168,
        175,
        170,
        187,
        190,
        189,
        164,
        1603,
        1606,
        1605,
        1628,
        1619,
        1622,
        1617,
        1640,
    ),
)
STATIONS = {S, F, J, V, GUARD, *WATCH, *PILOT}.union(*FACES, *LEADS, *OUTPUTS)
MODES = ("dark", "left-ref", "right-ref", "left", "right", "both")


def take(probe=None):
    op = BASE["prepare"](202)
    ids = {2 * h + i: 2 * j + i for j, h in enumerate(op.names) for i in (0, 1)}
    assert ids[S] == op.sources[0] and not {ids[u] for u in STATIONS}.intersection(
        op.sources[1:]
    )

    def name(i):
        return 2 * op.names[i // 2] + int(i) % 2 if 0 <= i < op.sink else None

    roster = {
        u: [[name(j) for j in op.near[ids[u]]], [name(j) for j in op.priority[ids[u]]]]
        for u in STATIONS
    }
    hands = op.hand.copy()

    def guide(h, route):
        for u, v in zip(route, route[1:]):
            h[ids[u]] = roster[u][0].index(v)

    for face in FACES:
        # The switch selects a sense; the remainder of both alternatives is fixed.
        guide(hands, face[1:4])
        guide(hands, face[:2:-1])
    for path in (
        *LEADS,
        (S, F),
        (J, V),
        *(r[1:] for r in OUTPUTS),
        *zip(TARGET, WATCH),
        *zip(PILOT, WATCH),
    ):
        guide(hands, path)
    parked = op.active.astype(np.int32)
    for u in (*TARGET, *WATCH, GUARD):
        parked[ids[u]] = 0
    rows = {}
    for flags in (0, 1):
        mask = op.mask.copy()
        if flags:
            for f in FACES:
                mask[ids[f[1]]] = 2
                mask[ids[f[-1]]] = 4
        for i in range(2):
            for j in range(2):
                for port, path in enumerate(OUTPUTS):
                    for mode in MODES:
                        h = hands.copy()
                        left = mode == "left"
                        guide(h, (F, FACES[0 if left else 1][0]))
                        guide(h, path[:2])
                        for choice, f in zip((i, j), FACES):
                            guide(h, (f[0], f[-1 if choice else 1]))
                        funds = parked.copy()
                        funds[ids[F]] += int(mode == "both")
                        bank = BASE["Settlement"](
                            replace(op, stock=funds, hand=h, mask=mask)
                        )
                        src = {"dark": None, "left-ref": 148, "right-ref": 138}.get(
                            mode, S
                        )
                        admissions = [] if src is None else [ids[src]]
                        bank = reserve(bank, admissions)
                        admit(bank, admissions, limit=0)
                        old = np.zeros_like(bank.credit)
                        timeline = {}
                        while not bank.settled:
                            bank.advance(limit=1)
                            new = bank.credit + bank.debit
                            for k in np.flatnonzero(new != old):
                                u = name(k)
                                assert u in STATIONS, (mode, u)
                                timeline.setdefault(u, []).append(
                                    [
                                        int(bank.progress[0]),
                                        bank.words(k)[old[k] : new[k]].tobytes().hex(),
                                    ]
                                )
                            old = new
                        assert not bank.stock[-1] and int(bank.debit.sum()) == int(
                            bank.credit.sum()
                        )
                        if probe is not None and not flags and port == 1:
                            probe((i, j, mode), bank, ids)
                        asks = [ids[u] for u in TARGET]
                        clocks = [ids[u] for u in PILOT]
                        child = reserve(bank, asks + clocks)
                        admit(child, asks, limit=0)
                        jobs = [BASE["pay"](child, ids[u]) for u in TARGET]
                        admit(child, clocks, limit=0)
                        closes = [BASE["pay"](child, ids[u]) for u in PILOT]
                        assert all(closes)
                        w = {
                            u: child.words(ids[u])[old[ids[u]] :].tobytes().hex()
                            for u in WATCH
                        }
                        rows[f"{flags}/{i}{j}/{port}/{mode}"] = dict(
                            science=timeline, jobs=jobs, closes=closes, witness=w
                        )
    return dict(roster=roster, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    raw = json.dumps(take(), sort_keys=True, separators=(",", ":")).encode()
    f = HERE / "books.json.gz"
    if sys.argv[1:] and not f.exists():
        with f.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(f.read_bytes())
    print(
        "All 96 unrestricted free launches or dark controls and paired work jobs match the archive."
    )
