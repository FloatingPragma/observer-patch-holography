"""Sharp common-flight and recording-wait bounds in the proposed clock family."""
from collections import defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


class Bounds:
    def __init__(self):
        self.payments = 0
        self.rows = defaultdict(set)
        self.steps = set()
        self.cases = defaultdict(set)
        self.case = None
        self.pairs = set()
        self.blocked = set()
        self.open_case = None

    def local(self, u, last, g, r, k):
        if u in last:
            h, a, b = last[u]
            self.steps.add((g-h, r-a, k, b))
        last[u] = g, r, k

    def edge(self, u, v, k, delta):
        self.payments += 1
        self.rows[u, v].add((k, delta))
        if self.open_case != self.case:
            self.pairs.clear()
            self.open_case = self.case
        # A reciprocal pair with rank sum eight and credit differences
        # summing to one forces p > 8 even with new offsets at each start.
        if (v, u, 8-k, 1-delta) in self.pairs:
            self.blocked.add(self.case)
        self.pairs.add((u, v, k, delta))
        if self.case[-1] == "kept":
            self.cases[self.case].add((u, v, k, delta))

    def witness(self, t, width, cost=48, reset=False):
        """In twelfths of one issue. cost is the price of G less common flight."""
        # At t=0, equal dates in a receiving group are used only as an endpoint.
        def rank(k):
            return 1+(k-1) % 3 if reset and k else k

        assert all(cost*g + t*r + 12*(rank(k)-rank(b)) >= (t != 0)
                   for g, r, k, b in self.steps)
        bounds = {}
        for (u, v), rows in self.rows.items():
            for k, delta in rows:
                a = 12*rank(k) - t*delta - cost
                # 0 <= o[v]-o[u]-a <= width.
                bounds[u, v] = max(bounds.get((u, v), a), a)
                bounds[v, u] = max(bounds.get((v, u), -width-a), -width-a)
        z = {u: 0 for edge in bounds for u in edge}
        for _ in z:
            for (u, v), floor in bounds.items():
                z[v] = max(z[v], z[u]+floor)
        assert all(z[v]-z[u] >= floor for (u, v), floor in bounds.items())
        waits = {z[v]-z[u]+cost+t*delta-12*rank(k)
                 for (u, v), rows in self.rows.items() for k, delta in rows}
        assert (min(waits), max(waits)) == (0, width)
        return len(z)

    def proof(self):
        x, y, z = 32670744, 32670723, 32670751

        def kept(a, b, order, source=x):
            return self.cases["5/1", source, 0, a, b, order, "kept"]

        # Kept releases alone give the lower bounds.
        assert (x, y, 6, 2) in kept(0, 2, 1)
        assert (y, x, 2, -2) in kept(0, 0, 1)
        assert (x, y, 1, 2) in kept(2, 1, 0)
        assert (x, z, 5, 2) in kept(0, 0, 0)
        assert (x, z, 1, 6) in kept(0, 0, 0, 32670748)
        # Even if origins reset between preparations, four units survive.
        case = self.cases["6/-1", x, 1, 2, 2, 1, "kept"]
        assert {(x, z, 5, 2), (x, z, 1, 2)} <= case
        assert (self.payments, len(self.rows)) == (360986, 204)
        for t, h in ((0, 60), (3, 60), (4, 64)):
            assert self.witness(t, h) == 105
        assert len(self.blocked) == 346
        assert (32670744, 32670723, 6, 3) in kept(0, 0, 1)
        # Recover issue positions within a visit. If further issues follow
        # without an intake, the preceding visit spent its full three.
        u = 32670726
        assert {(3, -1), (1, 5)} <= self.rows[u, y]
        assert (2, -4) in self.rows[y, u]
        assert self.witness(4, 48, cost=40, reset=True) == 105
        return self.payments


def check():
    panel = Bounds()
    result = run_path(str(HERE / "check.py"))["check"](panel)
    return result, panel.proof()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
