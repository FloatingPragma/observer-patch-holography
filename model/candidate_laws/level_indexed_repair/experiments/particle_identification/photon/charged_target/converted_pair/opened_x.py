"""Open the held X recipient, price its two exterior contacts, and follow free clearance."""

from dataclasses import replace
import gzip
import hashlib
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
FIRST = run_path(str(HERE / "first_handoff.py"))
JOIN = run_path(str(HERE / "joined.py"))
LAB, EXP, DRIVE, OPTICAL = (FIRST[k] for k in ("LAB", "EXP", "DRIVE", "OPTICAL"))
FLUX = JOIN["FLUX"]
C, N, D, B = (JOIN["C"], JOIN["N"], FIRST["D"], FIRST["B"])
X = 32676889
L, R = 32676876, 32676866
SITES = (*JOIN["SITES"], X)
assert len(SITES) == len(set(SITES)) == 8 and set(LAB["peers"](X)) == {D, L, R}
DOSE = 822


def flight(width, sense, case, payee, *, assay, x_door=None):
    mesh, ids, starts = DRIVE["mount"](width, sense, case, "V-first")
    hand = mesh.hand.copy()
    hand[ids[D]] = LAB["peers"](D).index(payee)
    if x_door is not None:
        hand[ids[X]] = x_door
    cold = LAB["SP"]["Settlement"](replace(mesh, hand=hand)).advance()
    assert cold.settled and not LAB["book"](cold) and not cold.mask.any()
    assert (cold.stock[ids[D]], cold.stock[ids[X]], cold.stock[ids[N]]) == (1, 0, 0)
    funds = [ids[u] for u in starts]
    bank = LAB["reserve"](cold, funds)
    ref = OPTICAL["trials"][f"{sense}/{case}"]
    prefix = ref["prefixes"]["final" if case == "blank" else "at_D"]

    def prices():
        if not assay:
            return None
        return {u: EXP["assay"](bank, ids, u) for u in (D, B, X, N, L, R)}

    if case == "blank":
        assert not funds and not prefix
        before = prices()
        arrive = None
    else:
        LAB["admit"](bank, funds, limit=len(prefix) // 4 - 1 + starts[0] % 2)
        before = prices()
        arrive = FIRST["one"](bank, ids, B, D)
    raw = LAB["book"](bank)
    path = DRIVE["READ"]["path_of"](raw, starts[0]) if starts else []
    assert EXP["RIG"]["serialize"](raw, path) == prefix
    assert len(path) == 0 or path[-2:] == [B, D]
    available = prices()
    paid = FIRST["one"](bank, ids, D, payee) if case != "blank" else None
    after = prices()
    end = LAB["book"](bank)
    initial_count = [int(bank.debit.sum()), int(bank.credit.sum())]
    bank.advance()
    assert bank.settled and end == LAB["book"](bank)
    settled_count = [int(bank.debit.sum()), int(bank.credit.sum())]
    assert initial_count == settled_count
    if not assay:
        return bank, ids
    return dict(
        source=starts[0] if starts else None,
        prefixSHA256=hashlib.sha256(bytes.fromhex(prefix)).hexdigest(),
        arrive=arrive,
        pay=paid,
        before=before,
        available=available,
        after=after,
        clear=prices(),
        counts=[initial_count, settled_count],
    )


def take(width):
    menu = {str(u): [u] * DOSE for u in SITES}
    for name, u in (("C", C), ("N", N), ("D", D), ("X", X)):
        menu[name + "3"] = [u] * 3
        menu[name + "three"] = [v for v in LAB["peers"](u) if v in SITES]
    settings = {}
    flights = {}
    for case in ("blank", "flight", "last"):
        # Calibrate at the settled optical opening whose selected destination
        # is X itself. All 822-grant reference batches have a separate copy.
        parked, ids = flight(width, 1, case, X, assay=False)
        samples = FLUX["batches"](parked, ids, SITES, SITES * 3, menu)
        settings.update({f"{case}/{key}": row for key, row in samples.items()})
        for sense in (-1, 1):
            for v in (X, N):
                flights[f"{sense}/{case}/{v}"] = flight(
                    width, sense, case, v, assay=True
                )
    return {"settings": settings, "flights": flights}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "opened_x.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both physical collars matched 48 source batches and 12 free clearances at X or N."
    )
