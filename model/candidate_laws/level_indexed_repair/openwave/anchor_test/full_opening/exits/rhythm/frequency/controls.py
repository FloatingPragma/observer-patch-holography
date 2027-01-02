"""Compare the forecast of the exhaustive calculation to further native books."""

from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "domain/read.py"))
R, X = G["R"], G["X"]
PAIRS = ((17, 22), (22, 26), (20, 37), (34, 37), (25, 16))


def check():
    raw = decompress((HERE / "controls.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "38ee04ed6bcdc2ef78bec23379c74a7e9e2e492b40110e23b6934f513e3649d9"
    )
    reference = R["archive"]()
    outcomes = {}
    for (flip, p, (setup, trigger, pages, probe), received), (rev, pair, turn) in zip(
        json.loads(raw), product((False, True), PAIRS, (False, True)), strict=True
    ):
        assert flip == rev and tuple(p) == (pair[::-1] if turn else pair)
        s, h, lane = X["initial"](1744, flip, reference[int(flip)][1])
        for u, page in zip(p, setup, strict=True):
            h, lane, saved = X["replay"](h, s, [u], lane)
            assert saved == page
        end, final = R["replay"](h, s, lane, 240, 240, trigger, pages)
        assert h == end and X["replay"](end, s, [26], final)[2] == probe
        cut, _, _, _, dates = G["project"](h, lane, s)
        assert trigger == cut and list(map(tuple, dates)) == list(map(tuple, received))
        src, dst = R["measuring"](pages, s, received)
        longest, hits = G["run_length"](received)
        assert (longest >= 4) == (pair == (34, 37))
        if pair == (25, 16):
            assert longest == 3 and hits[:5] == [17, 24, 30, 36, 48]
            assert (
                min(
                    sum(x >= 251 for x in bytes.fromhex(probe.get(str(v), "")))
                    for v in (13, 16)
                )
                < 3
            )
        else:
            q = R["price"](h)
            out = (q, src, dst)
            assert outcomes.setdefault(pair, out) == out
            assert [j for _, j in src] == [j for _, j in dst]
    for p, (q, i, j) in zip(
        PAIRS[:4], ((0, 5, 9), (1, 4, 9), (2, 1, 8), (2, 1, 7)), strict=True
    ):
        value, a, b = outcomes[p]
        assert q == value and R["regular"](2, a, 30)
        assert [x for x, _ in b] == [12 * m + w for m in range(10, 14) for w in (i, j)]
    print("20 additional records including the three-pulse control")
    return outcomes


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
