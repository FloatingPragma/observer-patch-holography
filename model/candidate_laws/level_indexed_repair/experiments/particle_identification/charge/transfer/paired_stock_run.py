"""Ordinary unmarked clearance of the mixed 85-station Level 202 preparation."""

from dataclasses import replace
from hashlib import sha256
from itertools import permutations
import json
import lzma
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
openings = run_path(str(HERE / "junction_acquire.py"))["region_openings"]
from acquire import Q, SITES, measure, physical  # noqa: E402


def collect(width):
    rosters = [{}, {}]
    rows = {}
    codes = {}
    edge = {u: k for u in Q for k, v in enumerate(physical.chart(u))
            if physical.drain(v // 2)}
    assert len(edge) == 3
    interior = sorted(Q.keys() - edge.keys())
    for rev, roster, ids, base in openings(width, rosters):
        bank = physical.Settlement(base).advance()
        ordinary = sorted(SITES) * 3

        def run(start, label, grants):
            assert start.settled and not start.credit.any()
            _, step = measure(start, ids, grants, roster)
            # Lossless dictionary of repeated local words. Keep even the
            # exterior books for a second implementation to check in full.
            rows[f"{rev}/{label}"] = {
                u: codes.setdefault(raw, len(codes)) for u, raw in step["books"].items()
            }

        run(bank, "blank", ordinary)
        for u, v in permutations(interior, 2):
            grants = ordinary.copy()
            grants[grants.index(u)] = v
            run(bank, f"{u}/{v}", grants)
        for mask in range(8):
            hand = base.hand.copy()
            grants = ordinary.copy()
            for i, u in enumerate(sorted(edge)):
                short = (mask >> i) & 1
                hand[ids[u]] = (edge[u] + short) % 3
                if short:
                    grants.remove(u)
            cold = physical.Settlement(replace(base, hand=hand)).advance()
            run(cold, f"edge/{mask}", grants)
        print(width, rev, len(rows), len(codes), flush=True)
    return encode(rosters, rows, list(codes))


def encode(rosters, rows, words):
    names = sorted(rows)
    stations = sorted(set().union(*(r.keys() for r in rows.values())))
    codes = {"": 0}
    columns = {}
    for u in stations:
        column = []
        for key in names:
            i = rows[key].get(u)
            column.append(0 if i is None else codes.setdefault(words[i], len(codes)))
        columns[u] = column
    data = dict(rosters=rosters, names=names, columns=columns, words=list(codes))
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create the missing archive.")
    raw = collect(14)
    assert collect(19) == raw
    path = HERE / "paired_stock.json.xz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(lzma.compress(raw, preset=2))
    assert lzma.decompress(path.read_bytes()) == raw
    print(len(raw), path.stat().st_size, sha256(raw).hexdigest())
