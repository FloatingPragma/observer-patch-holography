"""Release two unmarked native beams into an occupied or vacant working target."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
parent = runpy.run_path(str(HERE.parent / "acquisition.py"))
physical, assemble, record, original = (
    parent[k] for k in ("physical", "assemble", "record", "fixture")
)
from acquire import Q  # noqa: E402

SELECTED = ((32676887, 0), (32670721, 2))


def fixture(hub, role):
    core = original(hub, role)
    h, c, a, b, m, n = core
    sides = physical.chart(c)
    anchor = sides.index(h)
    entrance, target = sides[(anchor - 1) % 3], sides[(anchor + 1) % 3]
    donors = set(physical.chart(entrance)) - {c}
    (opposite,) = donors & Q.keys()
    (zero,) = donors - {opposite}
    assert Q[opposite] == 3 - Q[c]
    sites = (*core, entrance, target, opposite, zero)
    assert len(set(sites)) == len(sites)
    return sites


def run(width):
    rosters, cases = [{}, {}], {}
    groups = [fixture(h, role) for h, role in SELECTED]
    for i, sites in enumerate(groups):
        h, c, a, b, m, n, e, p, opp, zero = sites
        for priority, roster in enumerate(rosters):
            mesh, ids, _ = assemble(width, priority, False)
            for occupied in (0, 1):
                stock, hand = np.zeros_like(mesh.stock), np.zeros_like(mesh.hand)
                stock[[ids[v] for v in (h, a, b, opp, zero, e)]] = 1
                stock[ids[c]] = occupied
                for v, dest in (
                    (h, c),
                    (a, h),
                    (b, h),
                    (c, h),
                    (opp, e),
                    (zero, e),
                    (e, c),
                ):
                    hand[ids[v]] = physical.chart(v).index(dest)
                    assert mesh.near[ids[v], hand[ids[v]]] == ids[dest]
                cold = physical.Settlement(
                    replace(mesh, stock=stock, hand=hand)
                ).advance()
                for src_name, source in (("blank", None), ("A", a), ("B", b)):
                    for beam_name, beam in (
                        ("off", None),
                        ("opposite", opp),
                        ("zero", zero),
                    ):
                        grants = [v for v in (source, beam) if v is not None]
                        key = f"{i}/{priority}/{occupied}/{src_name}/{beam_name}"
                        cases[key] = record(cold, ids, sites, roster, grants)
    return dict(groups=groups, rosters=rosters, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a missing archive.")
    data = run(4)
    assert data == run(7)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "72 full/vacant target records, both simultaneous beam signs and solo standards reproduced."
    )
