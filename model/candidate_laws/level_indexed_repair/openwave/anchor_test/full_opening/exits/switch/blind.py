"""Replay every ordered pair and find out what an isolated receiver can read."""

from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
X = R["X"]
OPTIONS = tuple(product((2, 4), (1, 4), (2, 3)))
SIGNAL = [1, 2, 13, 22, 13, 14, 13, 2, 1, 10, 15, 12, 3, 0, 5, 16, 19, 16, 27, 36, 38]


def archive():
    raw = decompress((HERE / "blind.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "068123b77f264eebe99327a97ce43e034d9d4dd4e689b23bbcb3d04c03ac8c38"
    )
    return json.loads(raw)


def reports(ref, slots, flip):
    """Compare the pages and each participant's grants on its signed clock."""

    def match(job):
        a, b, k = job
        return (a == 4) == (b == 4)

    def fires(job):
        return job[2] == 2 and match(job)

    def page(job, v):
        cut, main, tail, last = ref[job]
        return (cut.get(str(v)), main[v], tail[v], last[v])

    for job, other in product(OPTIONS, repeat=2):
        a, b, k = job
        x, y, j = other
        assert (page(job, 0) == page(other, 0)) == (k == j)
        assert (page(job, 34) == page(other, 34)) == (a == x)
        assert (page(job, 37) == page(other, 37)) == (b == y)
        assert (page(job, 26) == page(other, 26)) == (b == y)
        if k == j:
            for v, eq in [(7, a == x), (37, b == y), (26, b == y)]:
                assert (page(job, v) == page(other, v)) == eq
        assert (page(job, 31) == page(other, 31)) == (fires(job) == fires(other))
        z = ref[job][1]
        q = ref[other][1]
        # The first difference is an issue to 36 versus a receipt from 36
        # in normal priority. With priority reversed, identify the sign.
        assert len(z[31]) == 48 and len(R["receipts"](slots, z, 31)) == 12
        n = 14 if flip else 15
        assert z[31][: 2 * n] == q[31][: 2 * n]
        assert (z[31][2 * n : 2 * n + 2] == q[31][2 * n : 2 * n + 2]) == (
            fires(job) == fires(other)
        )
        assert R["positions"](z, 31)[:8] == R["positions"](q, 31)[:8]
        assert R["positions"](z, 31)[8] == (16 if fires(job) else 15)
        if not flip:
            assert bytes.fromhex(z[31])[15] == (249 if fires(job) else 253)
        assert (bytes.fromhex(z[31])[15] < 251) == fires(job)
        assert R["counts"]([z]) == R["counts"]([q])
        assert ref[job][2:] == ref[other][2:]
        if not flip:
            assert R["receipts"](slots, z, 31) == R["receipts"](slots, q, 31)
    for k in (2, 3):
        for v in (34, 7, 37, 26):
            matched = [page(t, v) for t in OPTIONS if t[2] == k and match(t)]
            differing = [page(t, v) for t in OPTIONS if t[2] == k and not match(t)]
            assert sorted(matched) == sorted(differing)


def check():
    total = 0
    previous = R["load"]("books")
    for (flip, cold, rows), (seed, f, before, cases) in zip(
        archive(), previous[:2], strict=True
    ):
        assert seed == 1744 and f == flip and cold == before
        slots, hand, lane = X["initial"](seed, flip, R["compact"](cold))
        prep, _, probe = cases[8][2]
        assert cases[8][0] == [37, 34]
        ref = {}
        for (jobs, (setup, rounds, final)), ordered in zip(
            rows, product(OPTIONS, repeat=2), strict=True
        ):
            assert tuple(map(tuple, jobs)) == ordered
            assert setup == prep and final == probe
            h, next_lane = hand, lane
            for u, page in zip((37, 34), setup, strict=True):
                h, next_lane = R["flight"](slots, h, next_lane, [u], page)
                assert R["compact"](page) == {str(u): "f9"}
            start = h
            for setting, part in zip(ordered, rounds, strict=True):
                assert part == ref.setdefault(setting, part)
                cuts, main, close, tail = part
                assert tuple(cuts[str(v)][0] for v in (34, 37, 0)) == setting
                assert h == start and next_lane == 1
                h, next_lane = R["routed"](
                    slots, h, next_lane, setting, part[:3], amount=2
                )
                assert X["RUN"](X["DOORS"], slots, h, [1])[2] == [SIGNAL]
                h, next_lane = R["flight"](slots, h, next_lane, [1], tail)
                assert h == start and next_lane == 1
                counts = R["counts"](part[1:])
                assert counts == R["counts"](cases[0][2][1][0][1:])
                assert sum(counts) == 762 and sum(R["counts"]([main])) == 479
                total += 1
            R["flight"](slots, h, next_lane, [26], final)
        reports(ref, slots, flip)
    assert total == 256
    print("128 ordered pairs across two priorities, 256 readings, 128 unchanged probes")
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
