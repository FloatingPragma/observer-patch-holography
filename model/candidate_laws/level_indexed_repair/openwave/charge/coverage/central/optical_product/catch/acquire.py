"""Compare the same unweighted payment counters before and after opening B."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
OPT = (
    HERE.parents[5]
    / "experiments/particle_identification/photon/charged_target/converted_pair"
)
RIG = run_path(str(OPT / "opened_x.py"))
LAB, EXP, DRIVE, D, X, B, L, R, N = (
    RIG[k] for k in ("LAB", "EXP", "DRIVE", "D", "X", "B", "L", "R", "N")
)
T, U = 32676884, 32676874
PILOT = 32670739
CENTRES = dict(D=D, X=X, B=B)
TRIALS = LAB["load"](OPT / "opened_x.json.gz")["flights"]


def prepare(width, sense, case):
    if case in ("flight", "last", "blank"):
        bank, ids = RIG["flight"](width, sense, case, X, assay=False)
        ref = TRIALS[f"{sense}/{case}/{X}"]
        assert sum(map(int, bank.credit)) == ref["counts"][-1][1]
        assert all(
            EXP["assay"](bank, ids, int(u)) == p for u, p in ref["clear"].items()
        )
    else:
        mesh, ids, starts = DRIVE["mount"](width, sense, "blank", "V-first")
        assert not starts and not mesh.mask.any()
        hand = mesh.hand.copy()
        hand[ids[D]] = LAB["peers"](D).index(X)
        if case == "preset":
            # Reproduce D's and B's later ready doors without a flight.
            hand[ids[D]] = LAB["peers"](D).index(B)
            hand[ids[B]] = LAB["peers"](B).index(U)
        cold = LAB["SP"]["Settlement"](replace(mesh, hand=hand)).advance()
        bank = LAB["reserve"](cold, [ids[X]])
        LAB["admit"](bank, [ids[X]])
        assert bank.settled and not LAB["book"](bank)
    return bank, ids


def apparatus(cut, ids, opened):
    workers = [D, X] + ([B] if opened else [])
    exterior = sorted({v for u in workers for v in LAB["peers"](u)} - set(workers))
    watched = sorted(set(workers + exterior + [PILOT] + list(LAB["peers"](PILOT))))
    period = 21 if opened else 8

    def prices(bank):
        return {u: EXP["assay"](bank, ids, u) for u in workers}

    def position(bank):
        return {u: len(bank.words(ids[u])) for u in watched}

    def suffix(bank, origin):
        return {u: bank.words(ids[u])[origin[u] :].tobytes().hex() for u in watched}

    def give(bank, letters):
        LAB["admit"](bank, [ids[CENTRES[c]] for c in letters], limit=0)
        RIG["FLUX"]["PHASE"]["clear"](bank, [ids[u] for u in workers])

    def run(dose, drive, n):
        # K is already resident. It closes each test with one receipt at L.
        funds = [ids[CENTRES[c]] for c in dose + drive * n] + [ids[PILOT]] * (3 * n)
        bank = LAB["reserve"](cut, funds)
        start = position(bank)
        if dose:
            give(bank, dose)
        setup = suffix(bank, start)
        start = position(bank)
        for _ in range(n):
            give(bank, drive)
            LAB["admit"](bank, [ids[PILOT]] * 3, limit=0)
            for _ in range(3):
                assert LAB["ATTEMPT"](bank, ids[PILOT])
        assert not bank.remaining
        return dict(setup=setup, words=suffix(bank, start), final=prices(bank))

    doses = ["", "X", "D", "DD"] + (
        ["B", "DB", "BB", "BBBB", "DBDB", "B" * 8, "BDDB"] if opened else []
    )
    probes = {dose: run(dose, "X", period * 2) for dose in doses}
    cycles = {k: run("", k, period) for k in ("DXB" if opened else "DX")}
    return dict(
        opening=prices(cut),
        pilot=EXP["assay"](cut, ids, PILOT),
        probes=probes,
        cycles=cycles,
    )


def take(width):
    result = {}
    for sense in (-1, 1):
        for case in ("flight", "last", "blank", "direct", "preset"):
            bank, ids = prepare(width, sense, case)
            key = f"{sense}/{case}"
            result[key] = dict(
                xcredit=int(bank.credit[ids[X]]),
                xbook=bank.words(ids[X]).tobytes().hex(),
                held=apparatus(bank, ids, False),
                released=apparatus(bank, ids, True),
            )
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    path = HERE / "books.json.gz"
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("Two listeners and the paid pilot matched on both collars.")
