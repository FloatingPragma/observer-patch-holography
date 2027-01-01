"""Acquire only the missing one-unit copies and the two-unit control."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "mixer" / "acquire.py"))
F = A["F"]


def acquire(priced):
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    data = []
    for sites, w in zip(A["APP"]["SITES"], (662996, 1728350), strict=True):
        a, lookup = F["REG"]["register"](base, ids, readers=(w, sites[1]))
        result = dict(sites=sites, w=w, chart={}, runs={})
        trials = ((2, "FVYW"), (9, "FVYW")) if priced else ((1, "VW"), (2, "FVYW"))
        for budget, first in trials:
            for fast in first:
                for slow in "SX":
                    pair = fast + slow
                    key = pair + str(budget)
                    for reverse in (False, True):
                        offers = []

                        def bid(b, ids, p):
                            offers.append(A["APP"]["purchase"](b, ids, (p,)))

                        chart, run = A["release"](
                            a,
                            lookup,
                            sites,
                            pair,
                            reverse,
                            budget,
                            after_grant=bid if priced else None,
                        )
                        if priced:
                            (run["offer"],) = offers
                        for k, v in chart.items():
                            assert result["chart"].setdefault(k, v) == v
                        assert result["runs"].setdefault(key, run) == run
                    print(sites[0], key, flush=True)
        data.append(result)
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in (
        [],
        ["--record"],
        ["--priced"],
        ["--priced", "--record"],
    ):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    priced = "--priced" in sys.argv[1:]
    raw = json.dumps(acquire(priced), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("priced.json.gz" if priced else "answers.json.gz")
    if "--record" in sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
