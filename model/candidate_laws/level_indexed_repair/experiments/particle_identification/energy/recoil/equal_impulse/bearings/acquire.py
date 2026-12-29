"""Measure restoring four-source work surveys on copies of the genuine target shots."""

import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from acquire import fixture, whole  # noqa: E402

from engine import FIELDS, View, native  # noqa: E402


def attempt(bank, i):
    view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
    site = ctypes.c_int32(i)
    status = native().mounted(
        ctypes.byref(view),
        bank.a.sink,
        bank.a.bea,
        bank.front.shape[1],
        ctypes.addressof(site),
        1,
    )
    assert status in (0, 8)
    return status == 0


FORKS = {2: (1896, 1900), 4: (1960, 1964)}


def acquisition():
    with gzip.open(HERE.parent / "books.json.gz", "rt") as f:
        original = json.load(f)
    guide, used, ready = fixture(2000)
    apertures = {}
    enrolled = set(used)
    for port, (fork, extra) in FORKS.items():
        donors = [fork, *whole.chart(fork)]
        for extended, dose in ((False, 18), (True, 141)):
            interior = donors + ([extra] if extended else [])
            watched = set(interior) | {v for u in interior for v in whole.chart(u)}
            assert all(not whole.drain(v // 2) for v in watched)
            enrolled.update(watched)
            apertures[port, extended] = (donors, interior, dose, watched)
    mesh = whole.native_map(enrolled)
    ids = {u: 2 * mesh.names.index(u // 2) + u % 2 for u in enrolled}
    surveyed = set().union(*(a[-1] for a in apertures.values()))
    for u in surveyed:
        i = ids[u]
        actual = [2 * mesh.names[v // 2] + v % 2 for v in mesh.priority[i] if v >= 0]
        assert tuple(actual) == whole.priorities(u)
    stock, hand = mesh.stock.copy(), mesh.hand.copy()
    for p in guide["ports"].values():
        stock[ids[p["trap"]]] = 0
    for u, k in ready.items():
        hand[ids[u]] = k
    cold = whole.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
    records = {}
    for (port, extended), (donors, interior, dose, watched) in apertures.items():
        for hit in (False, True):
            starts = [2027] + ([guide["ports"][port]["donors"][0]] if hit else [])
            rest = whole.reserve(cold, [ids[u] for u in starts])
            whole.advance_reserved(rest, [ids[u] for u in starts])
            ref = original["trials"][f"1/{port if hit else 0}/0"]["pages"]
            prefix = {
                str(u): rest.words(i).tobytes().hex()
                for u, i in ids.items()
                if rest.debit[i] + rest.credit[i]
            }
            assert rest.settled and prefix == ref and not rest.stock[mesh.sink]
            assert all(rest.stock[ids[u]] == 1 for u in interior)
            baseline = {
                u: int(rest.debit[ids[u]] + rest.credit[ids[u]]) for u in watched
            }
            trials = {}
            for src in [None, *donors]:
                funds = {} if src is None else {ids[src]: dose}
                bank = whole.reserve(rest, funds)
                whole.advance_reserved(bank, funds, limit=0)
                # External clock shutters limit service to the paid aperture.
                while True:
                    sales = [attempt(bank, ids[u]) for u in interior]
                    if not any(sales):
                        break
                assert all(
                    bank.stock[ids[u]] == 1 and bank.hand[ids[u]] == rest.hand[ids[u]]
                    for u in interior
                )
                trials[str(src)] = {
                    u: bank.words(ids[u])[baseline[u] :].tobytes().hex()
                    for u in watched
                }
            records[f"{port}/{int(extended)}/{int(hit)}"] = dict(
                interior=interior,
                dose=dose,
                stock={u: int(rest.stock[ids[u]]) for u in watched},
                hand={u: int(rest.hand[ids[u]]) for u in interior},
                prefix={u: prefix.get(str(u), "") for u in watched},
                trials=trials,
            )
    return dict(
        near={u: whole.chart(u) for u in surveyed},
        priority={u: whole.priorities(u) for u in surveyed},
        records=records,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquisition(), separators=(",", ":"), sort_keys=True).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(dest.read_bytes())
    print("Reproduced 32 funded surveys and 8 blanks on settled single-target shots.")
