"""Place independent paid closing receipts at three exterior catchers."""
from dataclasses import replace
from pathlib import Path
import gzip
import json
import runpy
import sys

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parents[1] / "acquire.py"))
SOURCE = runpy.run_path(str(HERE.parent / "read.py"))
RING, RIM, S = LAB["RING"], LAB["RIM"], LAB["sphere"]
BLOCKS = ((0, 2, 4, 1, 3, 5), (1, 5, 3, 0, 4, 2), (4, 5, 0, 3, 2, 1))
HEARD = (0, 2, 4)


def run(width):
    mesh, index, stock = LAB["apparatus"](width)
    by_index = {i: v for v, i in index.items()}
    ring = [index[u] for u in RING]
    catches = [RIM[i] for i in HEARD]
    # These donors have at most one incoming payment before any assay.
    marks = [min(v for v in S.chart(u) if v not in RING) for u in catches]
    cj = [index[u] for u in catches]
    mj = [index[u] for u in marks]
    hand = mesh.hand.copy()
    for v, u in zip(RIM, RING, strict=True):
        hand[index[v]] = (S.chart(v).index(u) + 1) % 3
    for v, u in zip(marks, catches, strict=True):
        hand[index[v]] = S.chart(v).index(u)
    sites = {}
    for u in (*RING, *RIM, *marks):
        out = S.chart(u)
        ins = [by_index[i] for i in mesh.priority[index[u]] if i >= 0]
        assert ins == sorted((v for v in out if not S.drain(v // 2)), reverse=True)
        sites[u] = [list(out), ins]
    openings = SOURCE["calibration"](SOURCE["load"](SOURCE["PARTICLES"] / "charge/buried_target/books.json.gz"))[1]

    def close(bank):
        assert bank.settled and all(bank.debit[j] == 0 and bank.credit[j] <= 1 for j in mj)
        grants = {j: 2 for j in mj}
        probe = S.reserve(bank, grants)
        S.advance_reserved(probe, grants, limit=0)
        for _ in range(2):
            S.advance_reserved(probe, limit=1)
            if all(probe.credit[j] > bank.credit[j] for j in cj):
                break
        for c, m, u, v in zip(cj, mj, catches, marks, strict=True):
            assert probe.credit[c] == bank.credit[c] + 1 and probe.debit[c] == bank.debit[c]
            assert probe.words(c)[-1] == 3 + sites[u][1].index(v)
            assert probe.words(m)[bank.credit[m]] == sites[v][0].index(u)
        return [[probe.words(j).tobytes().hex() for j in (c, m)] for c, m in zip(cj, mj, strict=True)]

    cases = {}
    for h in openings:
        ready = hand.copy()
        ready[ring] = h
        bank = S.Settlement(replace(mesh, hand=ready, stock=stock)).advance()
        assert bank.settled and not (bank.credit + bank.debit).any()
        trials = [close(bank)]
        for block in BLOCKS:
            for i in block:
                grant = [ring[i]]
                bank = S.reserve(bank, grant)
                S.advance_reserved(bank, grant)
                assert bank.settled
                trials.append(close(bank))
            assert tuple(bank.hand[ring]) == h
        # Full unqueried journals establish the bare readout and boundary checks.
        bare = [bank.words(index[u]).tobytes().hex() for u in (*RING, *RIM)]
        cases["".join(map(str, h))] = [trials, bare]
    return dict(ring=RING, rim=RIM, marks=marks, sites=sites, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    result = run(2)
    assert result == run(4)
    encoded = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(encoded, mtime=0))
    assert gzip.decompress(path.read_bytes()) == encoded
    print("All 6,080 three-catcher closing trials and 320 uninterrupted controls agree on both collars.")
