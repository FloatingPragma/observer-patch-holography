"""Reproduce the ordinary settled books and 18 placements of the two readers."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
WIRE = runpy.run_path(str(HERE / "wiring.py"))
sys.path.insert(0, str(HERE.parents[4]))
from model.candidate_laws.level_indexed_repair import VERSION, Settlement, prepare
from model.candidate_laws.level_indexed_repair.experiments.paired_ticks.acquire import registration

CASES = {"3": (3, 4, False), "reverse": (3, 4, True), "thin": (3, 2, False),
         "2": (2, 4, False), "4": (4, 4, False), "202": (202, 4, False)}


def sample(level, stock, reverse):
    options = dict(level=level, placement=1, seed=1477, stock=stock, reverse_priority=reverse)
    a = prepare(**options)
    graph = {int(i): a.near[i].tolist() for i in np.flatnonzero(a.active)}
    mount = WIRE["mount"](graph)
    stations = {u for i, j, _ in WIRE["links"](mount) for u in (i, j)}
    opening = sha256()
    for col in (a.near, a.priority, a.hand, a.stock, a.mask):
        opening.update(col.tobytes())
    baseline = Settlement(a).advance()
    assert baseline.settled and VERSION == "level_indexed_repair/0.1"
    words = {u: baseline.words(u) for u in graph}
    fingerprint = baseline.fingerprint()
    # Reverse independent service traversals, retaining each receiver priority.
    assert Settlement(a).advance(reverse=True).fingerprint() == fingerprint
    echoes = []
    for even, odd, _ in WIRE["links"](mount):
        new, f = registration(a, even, odd)
        assert f[even] == 0 and f[odd] == new.bea
        assert all(a.address(u) == new.address(int(f[u])) for u in graph)
        check = Settlement(new).advance()
        assert check.settled
        # The reader placements may change the delivered clock reports.
        # Compare every compact ticket in physical order, including all masks.
        assert all(np.array_equal(w, check.words(f[u])) for u, w in words.items())
        fronts = [check.front[side, :min(48, int(check.credit[f[u]]))].tolist()
                  for side, u in enumerate((even, odd))]
        echoes.append([even, odd, *fronts])
        del check
    return dict(law=VERSION, options=options, mounting=mount, opening=opening.hexdigest(),
                settled=fingerprint, contacts=len(baseline.tape), echoes=echoes,
                stations={i: a.address(i) for i in sorted(stations)},
                books={u: [graph[u], a.priority[u].tolist(), w[:144].tobytes().hex()]
                       for u, w in words.items()})


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=CASES)
    parser.add_argument("--record", action="store_true", help="create missing archives")
    opts = parser.parse_args()
    for key in ([opts.case] if opts.case else CASES):
        row = sample(*CASES[key])
        target = HERE / f"books-{key}.json.gz"
        raw = json.dumps(row, separators=(",", ":"), sort_keys=True).encode()
        if opts.record and not target.exists():
            with target.open("xb") as out:
                out.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(target.read_bytes()) == raw
        print(key, row["mounting"]["origin"], row["contacts"], target.stat().st_size, flush=True)
