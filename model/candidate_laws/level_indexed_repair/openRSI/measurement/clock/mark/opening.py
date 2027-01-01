"""Fund the near X experiment at release. No later commands or grants."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
Q = A["Q"]


def opening(base, previous):
    t = previous["turn"]
    quiet, ids, cells, e, g, u, x, j = A["start"](base, t)
    revmap = {index: str(site) for site, index in ids.items()}
    v = cells[t]["v"]
    assert previous["sites"] == [e, g, v, u, x, j]
    trials = {}
    for tag, cfg, turn in Q["Q"]["programs"]():
        if turn != t:
            continue
        prep = Q["prepare"](quiet, ids, cells, cfg, t)
        old = base["records"][tag + "0"]
        for rev in (False, True):
            result = {}
            for dose in previous["trials"][tag]:
                if dose == "direct":
                    continue
                pay = {c["u"]: 2 for c in cells}
                for site, cost in zip((g, v, u), dose, strict=True):
                    pay[site] = pay.get(site, 0) + int(cost)
                b = A["release"](prep, ids, pay, rev)
                changes = {
                    revmap[i]: b.words(i).tobytes().hex()
                    for i in np.flatnonzero(b.debit + b.credit)
                }
                assert all(k in changes or not w for k, w in old.items())
                result[dose] = dict(
                    reply=A["readings"](ids, b, e, x, j),
                    changed={k: w for k, w in changes.items() if old.get(k) != w},
                )
            assert trials.setdefault(tag, result) == result
        if len(trials) % 32 == 0:
            print(base["mount"], t, len(trials), flush=True)
    return dict(mount=base["mount"], turn=t, trials=trials)


def main():
    data = json.loads(decompress((A["SOURCE"] / "books.json.gz").read_bytes()))
    previous = json.loads(decompress((HERE / "books.json.gz").read_bytes()))
    raw = json.dumps(
        [opening(data[i // 2], p) for i, p in enumerate(previous)],
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    path = HERE / "opening.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(path.read_bytes())
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit(
            "Enable assertions. --record is for the first acquisition only."
        )
    main()
