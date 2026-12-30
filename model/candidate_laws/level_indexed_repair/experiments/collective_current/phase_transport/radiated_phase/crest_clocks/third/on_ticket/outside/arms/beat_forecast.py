"""Forecast a live clock with F, R and B records only."""

from hashlib import sha256
import json
import lzma
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "interval.py"))
F, P, R, B = 62737, 63112, 62742, 62832
LEFT, RIGHT = 63119, 63206


def load():
    return json.loads(lzma.decompress((HERE / "beats.json.xz").read_bytes()))


def book(row, u):
    near, order, word = row["books"][str(u)]
    return near, order, bytes.fromhex(word)


def arm(row, side):
    return {u: book(row, u) for u in row["arms"][side]}


def intervals(source):
    seq = list(LAB["blocks"](source))
    for (a, b), (c, d), (e, f) in zip(seq, seq[1:], seq[2:]):
        if [tuple(u for u, _ in part) for part in (a, b, c, d, e, f)] == [
            (B, P), (P, R), (R,), (B,), (B, P), (P, R)
        ]:
            assert f[0][1] == b[0][1] + 1
            yield b[0][1], (b[1][1], c[0][1]), (d[0][1], e[0][1])


class Paths:
    """Signed lengths by component. Check for forward routes separately."""

    def __init__(self, panel):
        self.graph = LAB["passages"](panel, F)
        self.index = {}
        for start in self.graph:
            if start in self.index:
                continue
            self.index[start] = start, 0
            todo = [start]
            for u in todo:
                for v, _, sign in self.graph[u]:
                    dest = start, self.index[u][1] + sign
                    if v in self.index:
                        assert self.index[v] == dest
                    else:
                        self.index[v] = dest
                        todo.append(v)

    def length(self, a, b):
        if a not in self.index or b not in self.index:
            return None
        u, x = self.index[a]
        v, y = self.index[b]
        return y - x if u == v else None

    def exchange(self, peer, pair):
        start, end = (F, peer, pair[0]), (peer, F, pair[1])
        n = self.length(start, end)
        if n is None:
            return None, False
        assert n > 0 and n % 2 == 1
        sites = {start}
        for _ in range(n):
            sites = {v for u in sites for v, _, sign in self.graph[u] if sign == 1}
        return n, end in sites


def forecast(source, r_side, b_side):
    assert set(r_side).isdisjoint(b_side)
    assert not {F, P, LEFT, RIGHT}.intersection(r_side.keys() | b_side.keys())
    r, b = Paths(r_side), Paths(b_side)
    near, order, word = r_side[R]
    incoming = [i for i, t in enumerate(word) if t == order.index(F) + 3]
    outgoing = [i for i, t in enumerate(word) if t == near.index(F)]
    predictions = {}
    for mark, rp, bp in intervals(source):
        x, rf = r.exchange(R, rp)
        y, bf = b.exchange(B, bp)
        n = x + y + 2 if x is not None and y is not None else None
        lo, hi = incoming[rp[0] - 1], outgoing[rp[1] - 1]
        assert lo < hi
        clock = None if n is None else 0
        if n == 4:
            clock = RIGHT if word[lo:hi + 1] == bytes((3, 4, 2)) else LEFT
        predictions[mark] = (clock, n, rf and bf)
    return predictions


def forecasts(rows):
    return {key: forecast(book(row, F), arm(row, 1), arm(row, 2)) for key, row in rows.items()}


COMMITMENT = "4674fb561146d7231b34b0a474f866535b87ab73caaaefacc89558c5b70c2c6c"


def digest(results):
    return sha256(json.dumps(results, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    value = digest(forecasts(load()))
    assert value == COMMITMENT
    print(value)
