"""Three observers read the response of the mounted optical catch on their own clocks."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "acquire.py"))
OPTICS, LAB, X, R, L, D, P, N = (
    BASE[k] for k in ("OPTICS", "LAB", "X", "R", "L", "D", "P", "N")
)
PILOTS = {L: 32670739, D: 32676891, P: 32676864}
DOSES = [1] * 4 + [0, 2, 0, 1, 2, 2, 1, 0, 1, 1, 0, 2, 1]
RELEASE = {
    "optical": ("flight", X),
    "short": ("last", X),
    "divert": ("flight", N),
    "dark": ("blank", X),
}


def expose(width, sense, source, door):
    case, landing = RELEASE[source]
    rest, ids = OPTICS["flight"](width, sense, case, landing, assay=False, x_door=door)
    extras = [p for p in PILOTS.values() if rest.stock[ids[p]] == 0]
    total = [ids[R]] * sum(DOSES) + [ids[k] for k in extras]
    for u, pilot in PILOTS.items():
        assert set(LAB["peers"](pilot)) & ({R, X, *PILOTS, *PILOTS.values()}) == {u}
        total.extend([ids[pilot]] * (3 * len(DOSES)))
    bank = LAB["reserve"](rest, total)
    LAB["admit"](bank, [ids[k] for k in extras], limit=0)
    observed = [R, X, *PILOTS, *PILOTS.values()]
    starts = {u: int(bank.credit[ids[u]] + bank.debit[ids[u]]) for u in observed}
    for dose in DOSES:
        LAB["admit"](bank, [ids[R]] * dose, limit=0)
        # Registered single issues. Each cleared exposure parks both workers.
        while True:
            paid = [LAB["paid"](bank, ids, u) for u in (R, X)]
            if all(event is None for event in paid):
                break
        for p in PILOTS.values():
            LAB["admit"](bank, [ids[p]] * 3, limit=0)
            assert all(LAB["paid"](bank, ids, p) is not None for _ in range(3))
    assert not bank.remaining
    return {
        "words": {u: bank.words(ids[u])[starts[u] :].tobytes().hex() for u in observed},
        "startCredits": {u: int(rest.credit[ids[u]]) for u in PILOTS},
        "final": {u: BASE["local_price"](bank, ids, u) for u in (X, R)},
    }


def acquire(width):
    return {
        f"{sense}/{source}/{door}": expose(width, sense, source, door)
        for sense in (-1, 1)
        for source in RELEASE
        for door in range(3)
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(3)
    assert data == acquire(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "bearings.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("Two collars, 24 optical preparations, three local pilot clocks.")
