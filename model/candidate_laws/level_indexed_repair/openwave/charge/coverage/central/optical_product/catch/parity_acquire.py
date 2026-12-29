"""Two local clocks on the same catch. The five test grants all go to D."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
EXP = run_path(str(HERE / "acquire.py"))
LAB, D, X, B, L, T, K = (EXP[k] for k in ("LAB", "D", "X", "B", "L", "T", "PILOT"))
J = 32676979
ACTIVE = D, X, B
WATCH = sorted({*ACTIVE, K, J}.union(*(LAB["peers"](u) for u in (*ACTIVE, K, J))))


def survey(parked, ids, controls=False, *, held=False, menu=None):
    workers = (D, X) if held else ACTIVE
    tests = "D" * (7 if held else 5)

    def prices(bank):
        return {u: EXP["EXP"]["assay"](bank, ids, u) for u in (*ACTIVE, K, J)}

    def one(dose):
        funds = [ids[EXP["CENTRES"][k]] for k in dose + tests] + [ids[K], ids[J]] * (
            3 * (1 + len(tests))
        )
        bank = LAB["reserve"](parked, funds)
        start = {u: len(bank.words(ids[u])) for u in WATCH}
        for letters in (dose, *tests):
            if letters:
                LAB["admit"](bank, [ids[EXP["CENTRES"][k]] for k in letters], limit=0)
                EXP["RIG"]["FLUX"]["PHASE"]["clear"](bank, [ids[u] for u in workers])
            for v in (K, J):
                LAB["admit"](bank, [ids[v]] * 3, limit=0)
                for _ in range(3):
                    assert LAB["ATTEMPT"](bank, ids[v])
        assert not bank.remaining
        return dict(
            words={u: bank.words(ids[u])[start[u] :].tobytes().hex() for u in WATCH},
            final=prices(bank),
        )

    samples = ["X" * i for i in range(42)] + [
        "D",
        "DD",
        "B",
        "BB",
        "DB",
        "BD",
        "BBBB",
        "DBDB",
        "B" * 8,
        "D" + "B" * 5,
        "XDB",
        "BXDD",
        "XXDBBB",
        "BBDDXXD",
        "DDDDBB",
        "XXXBBBDDD",
    ]
    if menu is not None:
        samples = menu
    if controls:
        samples = ["X", "XX"]
    return dict(opening=prices(parked), records={dose: one(dose) for dose in samples})


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = survey(*EXP["prepare"](3, 1, "flight"))
    for width, sense in ((4, -1), (3, -1), (4, 1)):
        assert data == survey(*EXP["prepare"](width, sense, "flight"))
    path = HERE / "parity.json.gz"
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("58 two-clock preparations matched across both collars and circulations.")
