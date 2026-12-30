"""Two stopped commands. The controller reads the last issues, never a row label."""

import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "turns/acquire.py"))
from engine import FIELDS, Settlement, View, native

HEADERS = [s.split("|")[2].strip().strip("-")
           for s in (HERE / "CHAMBER_PLAN.md").read_text(encoding="utf-8").splitlines()
           if s.startswith("| ") and s[2].isdigit()]
DRIVES = ("", "X", "Y", "XY"*57, "YX"*57, "XY"*114)


def collect(width):
    mesh, names, ring, rim, _ = LAB["mount"](width)
    heads = ((32670723, 33358338, 33363971, 33360898, 32674307, 32676866)
             if width else (32, 19, 56, 57, 50, 33))
    lookup = {name: i for i, name in names.items()}
    pilots = [lookup[u] for u in heads]
    passive = {int(v) for p in pilots for v in mesh.near[p]}
    assert len(passive) == 18 and passive.issuperset(rim)
    assert passive.isdisjoint([*ring, *pilots, mesh.sink])
    assert all(rim[i] in mesh.near[u] for i, u in enumerate(pilots))
    stock = np.zeros_like(mesh.stock)
    stock[ring + pilots] = 1
    mesh = replace(mesh, stock=stock)
    exits = sorted(passive)
    sites = exits + ring + pilots
    roster = {str(names[u]): [[names.get(v) for v in mesh.near[u]],
                              [names.get(v) for v in mesh.priority[u]], int(mesh.hand[u])]
              for u in sites}
    service = native().advance

    def run(header, drive):
        b = Settlement(mesh).advance()
        # At most three issues per worker on a single-grant path before exit.
        capacity = np.zeros(mesh.sink+1, np.int64)
        capacity[sites] = 65536
        b.start = np.r_[np.int64(0), capacity.cumsum()]
        b.tape = np.zeros(int(b.start[-1]), np.uint8)
        b.front = np.zeros((2, 65536), np.int64)
        view = View(*(getattr(b, key).ctypes.data for key in FIELDS))

        def admit(u, amount=1):
            b.stock[u] += amount
            b.progress[1] = 0
            error = service(ctypes.byref(view), mesh.sink, mesh.bea, b.front.shape[1],
                            int(width == 5), -1)
            assert not error and b.settled and b.stock[exits].sum() == amount
            b.stock[exits] = 0

        def ready():
            for i in (0, 1, 3):
                u = ring[i]
                side = next(k for k in reversed(b.words(u)) if k < 3)
                if mesh.near[u, side] != rim[i]:
                    return False
            return True

        for digit in "012345"+header:
            admit(ring[int(digit)])
        assert ready()
        for letter in drive:
            for _ in range(40):
                admit(ring[0 if letter == "X" else 2])
                if ready():
                    break
            else:
                raise AssertionError("Stop exceeded the calibrated bound")
        for order in ("012345", "031254"):
            for digit in "-"+order:
                if digit != "-":
                    admit(ring[int(digit)])
                for u in pilots:
                    admit(u, 3)
        assert np.array_equal(b.stock, mesh.stock)
        return {str(names[u]): b.words(u).tobytes().hex() for u in sites}

    return dict(roster=roster, ring=[names[u] for u in ring], rim=[names[u] for u in rim],
                pilots=heads, cases=[[run(h, drive) for drive in DRIVES] for h in HEADERS])


def check(record):
    data = {"1": collect(0), "202": collect(4)}
    assert data["202"] == collect(5)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "chamber.json.gz"
    if record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All openings match on Level 1 and both Level 202 collars.")


if __name__ == "__main__":
    import sys
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    check(bool(sys.argv[1:]))
