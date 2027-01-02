"""Repeat the opening-54 release with one or six additional grants at the rim."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "acquire.py"))
FILES = {"one": 1, "six": 6}


def acquire(grant):
    base, nodes, units, shifts, _ = LAB["R"]["prepare"](202, False)
    enrolled = set(nodes.values())
    rim = sorted(u for u, j in nodes.items() if set(base.a.near[j]) - enrolled)
    assert len(rim) == 30 and len(enrolled) == 166 and not set(rim) & set(units)
    ref = decompress((HERE.parents[1] / "second.json.gz").read_bytes())
    assert (
        sha256(ref).hexdigest()
        == "e558a59e0975db2796c6967faeb39553ed676330d3a6a8834ff92adb7c301fec"
    )
    [before] = [
        arms
        for rev, flip, i, readers, arms in json.loads(ref)
        if not rev and not flip and i == 54 and readers == sorted(nodes)
    ]
    runs = []
    for u in rim:
        # The common budget is the surplus above one at each ordinary worker.
        # Increment only the launch template. Cold holdings stay unchanged.
        stock = base.a.stock.copy()
        assert stock[nodes[u]] >= 1
        stock[nodes[u]] += grant
        trial = type(base)(replace(base.a, stock=stock))
        readers, arms = LAB["experiment"](
            trial, nodes, units, shifts, 54, False, False, 1
        )
        assert readers == sorted(nodes)
        assert json.loads(json.dumps([a[:3] for a in arms])) == [a[:3] for a in before]
        assert all(a[5] == b[5] + grant for a, b in zip(arms, before, strict=True))
        runs.append([u, readers, [a[3] for a in arms]])
        print(u, flush=True)
    return json.dumps(runs, separators=(",", ":")).encode()


if __name__ == "__main__":
    if (
        not __debug__
        or len(sys.argv) < 2
        or sys.argv[1] not in FILES
        or sys.argv[2:] not in ([], ["--record"])
    ):
        raise SystemExit(
            "Enable assertions. Use one or six and --record only to create a missing archive."
        )
    file = HERE / (sys.argv[1] + ".json.gz")
    raw = acquire(FILES[sys.argv[1]])
    if sys.argv[2:]:
        with file.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(file.read_bytes())
    print(sha256(raw).hexdigest())
