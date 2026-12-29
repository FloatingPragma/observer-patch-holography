"""Independently reverse one exterior contact before the identical common passage."""

from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "acquire.py"))
S, R, M = (LAB[k] for k in ("S", "RING", "RIM"))
A, B = R[2:4]
Y = M[3]
X = 33360900
LEAD = (33360898, 33360921, 33360926, 33360925)
FACES = [LAB["face"](X, Y), LAB["face"](Y, X)]
SITES = sorted(set(R + M + LEAD + (X,)).union(*FACES))


BYPASS = (
    33360925,
    33360914,
    33360919,
    33360916,
    33360923,
    33360906,
    33360911,
    33360908,
    32674323,
    32674332,
    32674335,
    32674328,
    32674317,
    32676882,
    32676893,
    32676894,
    32676889,
    32676866,
    32670725,
    32670726,
)


def run(width, prime):
    sites = SITES if prime else sorted(set(SITES) | set(BYPASS))
    mesh, ids = LAB["geometry"](width, sites)
    cases, roster = {}, {}
    for side in ("positive", "negative"):
        origin = R[0] if side == "positive" else R[5]
        prefix = [R[0], R[1]] if side == "positive" else [R[5], R[4], B]
        for mode in ("out", "in", "sham_out", "sham_in", "quiet"):
            for active in (True, False):
                # These doors differ during loading. The two releases reach A
                # with equal subsequent doors and holdings on every reporter.
                opening = (
                    (0, 0, 0, 0, 0, 0) if side == "positive" else (1, 1, 0, 2, 2, 2)
                )
                aims = {u: S.chart(u)[d] for u, d in zip(R, opening)}
                aims.update(dict(zip(LEAD[:-1], LEAD[1:])))
                aims[Y] = B if mode == "sham_out" else X
                aims[X] = LEAD[-1] if mode == "sham_in" else Y
                parked = (set(R) | set(LEAD[:-1])) - (set() if active else {A})
                if not prime:
                    aims.update(zip(BYPASS[:-1], BYPASS[1:]))
                    parked.update(BYPASS[:-1])
                bank = LAB["cold"](mesh, ids, parked, aims)
                events, panels = [], {}

                def survey(name):
                    panels[name] = dict(
                        at=len(events), prices=LAB["panel"](bank, ids, sites, roster)
                    )

                def step(grants=(), sender=None):
                    nonlocal bank
                    bank = LAB["fund"](bank, ids, grants)
                    books = LAB["issue"](bank, ids, [] if sender is None else [sender])
                    events.append(dict(grants=list(grants), books=books))

                survey("opening")
                for n, u in enumerate(prefix):
                    step([origin] if not n else [], u)
                survey("loaded")
                for n, u in enumerate((B, R[4], R[5], R[0]) if prime else ()):
                    step([B] if not n else [], u)
                survey("primed")
                if mode == "out":
                    step([Y, Y], Y)
                elif mode == "in":
                    step([X, X], X)
                else:
                    step([X, Y])
                survey("field")
                # First deposit of one pilot at Y. A is held. All relays
                # continue using their original door and available work.
                step([Y], Y)
                while True:
                    # Find the next possible payer among pilot relays only.
                    # All are still enabled together. Audit demands exactly
                    # one spendable unit outside the held site at every stage.
                    pending = [u for u in sites if u != A and bank.stock[ids[u]] > 1]
                    if not pending:
                        break
                    assert len(pending) == 1
                    step(sender=pending[0])
                survey("cleared")
                for j in range(2):
                    events.append(dict(grants=[], books=LAB["next_free"](bank)))
                    survey(f"free{j + 1}")
                cases[f"{side}/{mode}/{'loaded' if active else 'vacant'}"] = dict(
                    events=events, panels=panels
                )
    return dict(
        ring=R, rim=M, field=[Y, X], lead=LEAD, faces=FACES, roster=roster, cases=cases
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    for prime, name in ((True, "books.json.gz"), (False, "carriage.json.gz")):
        data = run(3, prime)
        assert data == run(6, prime)
        LAB["archive"](HERE / name, data)
        print(
            name, "20 common-receiver preparations match on both collars.", flush=True
        )
