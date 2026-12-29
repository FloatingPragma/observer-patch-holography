"""Reconstruct the paid books, signed changes, priced outputs and third receipt."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
A, B, T, D, N, W, U = (R[k] for k in ("A", "B", "T", "D", "N", "W", "U"))
peers, inbound, load = (R[k] for k in ("peers", "inbound", "load"))
working = R["BASE"]["BASE"]["working"]
Y, Z, V, C, M = 32676982, 32676882, 32676977, 32676887, 32676880
L, P, J, E = 32676981, 32674317, 32674318, 32674313
PANEL = {T, B, D, A, N, Y, Z, V, C, M, L, P, E}
GUIDE = load(HERE.parent / "guide.json.gz")
Q, OFFSET = R["BASE"]["BASE"]["CHARGE"]["calibrate"](
    load(HERE.parents[2] / "charge/books.json.gz")
)
CASES = ("flight", "miss", "blank", "last")
ORIGINAL = load(HERE / "joint.json.gz")["flights"]


def route(db, turn, case):
    key = f"{turn}/{case}"
    raw = db["flights"][key]
    if case in CASES:
        assert raw == (ORIGINAL[key] or "")
    else:
        i = GUIDE.index(int(case))
        flight = ORIGINAL[f"{turn}/flight"]
        assert raw == flight[-4 * (len(GUIDE) - i + 3) :]
    source = B if case == "last" else 1940 if case in CASES else int(case)
    path = R["BASE"]["decode_prefix"](raw, source)
    if case in ("blank", "miss"):
        assert not path or path[-1] == 2011
        return []
    assert path[-5:] == [B, T, B, D, N] and all(u not in Q for u in path[:-4])
    # The upstream guide is unchanged except at the payers it has already used.
    return path[max(0, len(path) - len(GUIDE) - 4) :]


class Detector:
    def __init__(self, path, mode, gap=None):
        self.reverse = mode not in ("C-first", "separate")
        self.closed = {N, W, U, Y, Z, M, L, P, E, 32676879, 32676984}
        if mode in ("separate", "no-V"):
            self.closed.add(V)
        if mode in ("separate", "no-C"):
            self.closed.add(C)
        doors = dict(zip(GUIDE, GUIDE[1:] + [T], strict=True))
        doors.update(
            {
                T: B,
                D: N,
                N: D,
                A: Y,
                Y: L if mode == "separate" else V,
                Z: P if mode == "separate" else C,
                V: M,
                C: M,
                M: E,
            }
        )
        if gap is not None:
            self.closed.remove(P)
            if gap:
                self.closed.add(J)
            doors.update({P: J, J: E, E: M})
        self.start = {u: peers(u).index(v) for u, v in doors.items()}
        self.h = defaultdict(int, self.start)
        self.s = {}
        self.delta = Counter()
        if path:
            for u, v in zip(path, path[1:]):
                assert peers(u)[self.h[u]] == v
                self.h[u] = (self.h[u] + 1) % 3
                self.transfer(u, v)
            self.s[N] = 1
        self.second = {}
        self.credits = Counter()

    def transfer(self, u, v):
        self.delta[u] -= Q.get(v, 0)
        self.delta[v] += Q.get(v, 0)

    def priority(self, u):
        order = inbound(u)
        return order[::-1] if self.reverse and u == M else order

    def stock(self, u):
        return self.s.setdefault(u, int(u not in self.closed))

    def price(self, raw, u):
        free, rescue, paid = raw
        assert rescue in (1, 2) and (not free or rescue == 1)
        k = (free or [paid])[0][0]
        for i, pair in enumerate(free + [paid]):
            side = (k + i) % 3
            v = peers(u)[side]
            assert pair == [side, 3 + self.priority(v).index(u)]
        return len(free) + 2 - rescue, k

    def prices(self, raw, sites, opening):
        assert set(map(int, raw)) == sites
        for u in sites:
            n, k = self.price(raw[str(u)], u)
            orig, first = int(u not in self.closed), self.start.get(u, 0)
            if opening:
                assert (n, k) == (orig, first)
            else:
                assert (n, k) == (self.stock(u), self.h[u])
                b = OFFSET.get(u, [0] * 3)
                assert (
                    Q.get(u, 0) * (n - orig) + b[k] - b[first] - self.delta[u]
                ) % 3 == 0

    def run(self, grants, close=False):
        # Admission is all on one lane. Work left after a full turn can wait
        # for the following visit. Only receiving priority orders a local tie.
        for u, n in grants.items():
            assert u % 2 == 1 and u not in Q
            self.s[u] = self.stock(u) + n
        words = defaultdict(bytearray)
        lane = 1
        while any(x > 1 for x in self.s.values()):
            incoming = []
            for u, n in list(self.s.items()):
                if u % 2 != lane:
                    continue
                for _ in range(min(3, n - 1)):
                    k = self.h[u]
                    v = peers(u)[k]
                    words[u].append(k)
                    self.s[u] -= 1
                    self.h[u] = (k + 1) % 3
                    self.transfer(u, v)
                    if working(v):
                        incoming.append((v, self.priority(v).index(u)))
            for v, r in sorted(incoming):
                self.s[v] = self.stock(v) + 1
                words[v].append(3 + r)
                self.credits[v] += 1
                if v in (Y, Z) and self.credits[v] == 2:
                    self.second[v] = (self.s[v], self.h[v])
            lane = 1 - lane
            if close:
                break
        assert sum(self.delta.values()) % 3 == 0
        return {str(u): s.hex() for u, s in words.items()}

    def payers_at(self, u, books):
        return [self.priority(u)[x - 3] for x in bytes.fromhex(books[str(u)]) if x >= 3]

    def payers(self, books):
        return self.payers_at(M, books)


def first():
    db = load(HERE / "drive.json.gz")
    assert len(db["trials"]) == 72 and len(db["flights"]) == 8
    for turn in (1, -1):
        signatures = {}
        for case in CASES:
            path = route(db, turn, case)
            for mode in ("separate", "V-first", "C-first", "no-V", "no-C"):
                doses = (
                    ((0, 0), (4, 0), (0, 5), (4, 5), (3, 5))
                    if mode == "separate"
                    else ((3, 5),)
                )
                for a, n in doses:
                    d = Detector(path, mode)
                    d.prices(db["openings"][mode], PANEL, True)
                    rec = db["trials"][f"{turn}/{case}/{mode}/{a}/{n}"]
                    books = d.run({A: a, N: n})
                    assert books == rec["books"], (turn, case, mode, a, n)
                    assert d.second == {
                        int(u): d.price(raw, int(u))
                        for u, raw in rec["on_second"].items()
                    }
                    assert all(x[0] == 2 for x in d.second.values())
                    d.prices(rec["final"], PANEL, False)
                    if mode == "separate":
                        signed = R["nonzero"](d.delta)
                        if case == "flight" and a != 3:
                            assert signed == {Y if a else T: 1, Z if n else D: 2}
                            assert set(d.second) == ({Y} if a else set()) | (
                                {Z} if n else set()
                            )
                        if (a, n) == (3, 5) and case != "last":
                            assert signed == {A: 1, T: 2, Y: 1, Z: 2}
                        if (a, n) == (4, 5) and case != "last":
                            assert signed == {Y: 1, Z: 2}
                            assert set(d.second) == {Y, Z}
                            assert (
                                books[str(L)] == bytes([3 + inbound(L).index(Y)]).hex()
                            )
                            assert (
                                books[str(P)] == bytes([3 + inbound(P).index(Z)]).hex()
                            )
                            signatures[case] = [books[str(u)] for u in (Y, Z, L, P)]
                    else:
                        expected = {
                            "no-V": [C],
                            "no-C": [V, C] if case == "last" else [V],
                            "C-first": [C, V],
                            "V-first": [V, C] if path else [C, V],
                        }
                        if mode == "no-C" and case == "last":
                            assert d.payers_at(C, books) == [Z, T]
                        assert d.payers(books) == expected[mode], (
                            case,
                            mode,
                            d.payers(books),
                            expected[mode],
                        )
        assert signatures["flight"] == signatures["blank"] == signatures["miss"]
    print("72 comparisons. Both signs and both paid witnesses reproduced in the dark.")


def third():
    db = load(HERE / "third.json.gz")
    assert len(db["trials"]) == 54 and len(db["flights"]) == 18
    for turn in (1, -1):
        for mode, gap in (("V-first", 0), ("V-first", 1), ("C-first", 0)):
            setting = f"{mode}/{gap}"
            for case in (*CASES, *map(str, GUIDE[-6:-1])):
                path = route(db, turn, case)
                d = Detector(path, mode, gap)
                d.prices(db["panels"][setting], {P, J, E, M, V}, True)
                books, close = db["trials"][f"{turn}/{case}/{setting}"]
                assert books == d.run({A: 3, N: 5}), (turn, case, mode, gap)
                assert close == d.run({V: 3}, close=True)
                pair = [V, C] if path and mode == "V-first" else [C, V]
                extra = not gap and case in ("last", "32676988")
                assert d.payers(books) == pair + ([E] if extra else [])
                assert d.payers(close) == [V]
                same = db["trials"][f"{turn}/flight/{setting}"] == [books, close]
                assert same == (case in ("flight", "32676991", "32676986"))
    print(
        "54 held comparisons. VCV from 1940, CVV on a blank, VCE from B with V priority and the return intact."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    assert [Q.get(i, 0) for i in (A, N, T, D, Y, Z)] == [0, 0, 1, 2, 2, 1]
    first()
    third()
