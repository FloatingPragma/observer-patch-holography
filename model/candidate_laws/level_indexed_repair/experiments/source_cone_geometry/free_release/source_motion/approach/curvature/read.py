"""Certify planar space-form embeddings or exclusions from bilateral work purchases."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq

HERE = Path(__file__).resolve().parent
EXPERIMENT = run_path(str(HERE.parent / "read.py"))
ctx.prec = 180


def ball(x):
    x = F(x)
    return arb(fmpq(x.numerator, x.denominator))


def intervals(a, b):
    return ball(a).union(ball(b))


def chart(box):
    ray = EXPERIMENT["RAY"]
    charts = {}
    routes = {}
    for mode, trial in box["trials"].items():
        ((home, row),) = [
            (h, r) for h, r in trial["continuation"].items() if h.endswith("788132")
        ]
        routes[mode] = ray["path"](int(home), row["cut"], box["roster"])
        assert len(routes[mode]) == 4 and row["bids"] == trial["opening_bids"]
        assert set(map(str, box["sources"])).isdisjoint(row["cut"])
        survey = row["survey"]

        def local(words):
            return {j: words.get(j, "") for j in survey["local"]}

        priced = {
            "local": survey["local"],
            "blank": local(survey["zero"]),
            "columns": {
                n: {j: local(b) for j, b in cols.items()}
                for n, cols in survey["columns"].items()
            },
        }
        for n, ds in ray["CAL"](priced, box["members"], box["roster"]).items():
            assert ds == charts.setdefault(n, ds)
    assert routes["blank"] == routes["direct"]
    u, v, y, z = routes["C3"]
    assert [u, v, y] == routes["blank"][:3]
    names = dict(
        zip("CUVYFO", (box["sources"][1], u, v, y, z, routes["blank"][-1]), strict=True)
    )
    assert len(set(names.values())) == 6
    return {
        n: {i + j: ds[names[i], names[j]] for i, j in combinations(names, 2)}
        for n, ds in charts.items()
    }


def positive_at_origin(sq, vertices, hyperbolic):
    # At 0 <= k <= 1/2, h=(1-cos(kd))/k² or (cosh(kd)-1)/k²
    # is d²/2 times a squared sinc or sinhc. Bound the latter by monotonicity
    # on this interval, using the endpoint and the removable value 1 at 0.
    def enclosure(value, a, b):
        d = value.sqrt()
        assert d * ball(b) / 2 < arb.pi()

        def sinc(k):
            if k == 0:
                return arb(1)
            z = ball(k) * d / 2
            return z.sinh() / z if hyperbolic else z.sinc()

        return value / 2 * sinc(a).union(sinc(b)) ** 2

    sign = 1 if hyperbolic else -1

    def certify(a, b, depth):
        h = {(i, j): enclosure(sq[i, j], a, b) for i, j in combinations(vertices, 2)}
        h.update({(j, i): v for (i, j), v in list(h.items())})
        c, *tail = vertices
        k2 = intervals(a, b) ** 2

        def entry(i, j):
            return h[c, i] + h[c, j] - h.get((i, j), 0) + sign * k2 * h[c, i] * h[c, j]

        x, y, z = tail
        aa, bb, cc = entry(x, x), entry(y, y), entry(z, z)
        ab, ac, bc = entry(x, y), entry(x, z), entry(y, z)
        det = aa * bb * cc + 2 * ab * bc * ac - aa * bc**2 - bb * ac**2 - cc * ab**2
        if det > 0:
            return
        assert depth < 30
        mid = (a + b) / 2
        certify(a, mid, depth + 1)
        certify(mid, b, depth + 1)

    certify(F(0), F(1, 2), 0)


def exponential_terms(ds, vertices):
    # Expand every determinant permutation with cos(x)=(exp(ix)+exp(-ix))/2,
    # or cosh(x) with real exponents. Combine equal formal sums exactly.
    edges = list(combinations(vertices, 2))
    index = {edge: i for i, edge in enumerate(edges)}
    index.update({(j, i): k for (i, j), k in list(index.items())})
    terms = defaultdict(F)
    for p in permutations(range(4)):
        sign = (-1) ** sum(p[i] > p[j] for i in range(4) for j in range(i + 1, 4))
        active = [index[vertices[i], vertices[j]] for i, j in enumerate(p) if i != j]
        for signs in product((-1, 1), repeat=len(active)):
            powers = [0] * 6
            for k, v in zip(active, signs, strict=True):
                powers[k] += v
            terms[tuple(powers)] += F(sign, 2 ** len(active))
    return [
        (sum((ds[e] * k for e, k in zip(edges, powers, strict=True)), arb(0)), ball(c))
        for powers, c in terms.items()
        if c
    ]


class Determinant:
    def __init__(self, ds, vertices, hyp):
        self.hyp = hyp
        terms = exponential_terms(ds, vertices)
        if hyp:
            leading = max(range(len(terms)), key=lambda i: float(terms[i][0]))
            top, coef = terms[leading]
            self.constant = coef
            self.terms = [
                (e - top, c) for i, (e, c) in enumerate(terms) if i != leading
            ]
            assert coef > 0 and all(e < 0 for e, c in self.terms)
        else:
            self.constant = arb(0)
            self.terms = terms

    def evaluate(self, k, derivative=False):
        initial = arb(0) if derivative else self.constant
        if self.hyp:
            return initial + sum(
                ((c * e if derivative else c) * (e * k).exp() for e, c in self.terms),
                arb(0),
            )
        if derivative:
            return -sum((c * e * (e * k).sin() for e, c in self.terms), arb(0))
        return sum((c * (e * k).cos() for e, c in self.terms), arb(0))

    def tail(self, k):
        return self.constant > sum(
            (abs(c) * (e * k).exp() for e, c in self.terms), arb(0)
        )

    def bounded(self, a, b):
        mid = (a + b) / 2
        return self.evaluate(ball(mid)) + arb(0, ball((b - a) / 2)) * self.evaluate(
            intervals(a, b), True
        )

    def roots(self, hi):
        isolated = []

        def scan(a, b, depth):
            if 0 not in self.bounded(a, b):
                return
            derivative = self.evaluate(intervals(a, b), True)
            if 0 not in derivative:
                pa, pb = self.evaluate(ball(a)), self.evaluate(ball(b))
                assert 0 not in pa and 0 not in pb
                if (pa > 0) == (pb > 0):
                    return
                while b - a > F(1, 10**12):
                    m = (a + b) / 2
                    pm = self.evaluate(ball(m))
                    assert 0 not in pm
                    if (pa > 0) == (pm > 0):
                        a = m
                    else:
                        b = m
                isolated.append((a, b))
                return
            assert depth < 55
            m = (a + b) / 2
            scan(a, m, depth + 1)
            scan(m, b, depth + 1)

        scan(F(1, 2), hi, 0)
        return isolated


def predictions(ds, endpoint, k, hyp):
    # Use only CU, CV, UV, CE and UE. CE is the source-to-exit range.
    c = (lambda d: (k * d).cosh()) if hyp else (lambda d: (k * d).cos())
    s = (lambda d: (k * d).sinh()) if hyp else (lambda d: (k * d).sin())
    cu, cv, ce = (ds["C", i] for i in ("U", "V", endpoint))
    sg = -1 if hyp else 1

    def angle(cr, ur):
        result = (c(ur) - c(cu) * c(cr)) / (sg * s(cu) * s(cr))
        assert result > -1 and result < 1
        return result, (1 - result**2).sqrt()

    a, sa = angle(cv, ds["U", "V"])
    b, sb = angle(ce, ds["U", endpoint])
    candidates = []
    for z in (-1, 1):
        cos_separation = c(cv) * c(ce) + sg * s(cv) * s(ce) * (a * b + z * sa * sb)
        if hyp:
            assert cos_separation > 1
            candidates.append(cos_separation.acosh() / k)
        else:
            assert cos_separation > -1 and cos_separation < 1
            candidates.append(cos_separation.acos() / k)
    measured = ds["V", endpoint]
    assert all(abs(x - measured) > ball(F(7, 2000)) for x in candidates)
    return sorted(candidates, key=float)


def check(panel):
    sq = {tuple(k): ball(v) for k, v in panel.items()}
    ds = {key: v.sqrt() for key, v in sq.items()}
    for hyp in (False, True):
        vs = "CUVY"
        positive_at_origin(sq, vs, hyp)
        f = Determinant(ds, vs, hyp)
        if hyp:
            hi = F(2)
            while not f.tail(ball(hi)):
                hi *= 2
                assert hi < 2048
        else:
            # Distances here are shortest arcs, so the search ends at pi/dmax.
            hi = F(3)
            assert (
                ball(hi) * max((ds[i, j] for i, j in combinations(vs, 2)), key=float)
                > arb.pi()
            )
        roots = f.roots(hi)
        assert len(roots) == 1
        k = intervals(*roots[0])
        if not hyp:
            assert (
                max((ds[i, j] * k for i, j in combinations(vs, 2)), key=float)
                < arb.pi()
            )
            assert k * (ds["C", "U"] + ds["U", "V"] + ds["C", "V"]) < 2 * arb.pi()
        for first, second, third in combinations(vs, 3):
            sides = [ds[first, second], ds[first, third], ds[second, third]]
            assert 2 * max(sides, key=float) < sum(sides)
        print(
            "H" if hyp else "S",
            "k",
            float(k),
            "curvature",
            float((-1 if hyp else 1) * k**2),
            "tail/end",
            float(hi),
            "held V-to-exit: alternatives and measured",
        )
        for e in "FO":
            candidates = predictions(ds, e, k, hyp)
            print(e, *[f"{float(x):.8f}" for x in candidates], "/", float(ds["V", e]))


def main():
    process = {}
    for archive in ("books", "held"):
        data = EXPERIMENT["M"]["load"](HERE.parent / f"{archive}.json.gz")
        for width, row in data.items():
            for dose, panel in chart(row).items():
                key = tuple(panel.values())
                if key in process:
                    print("same six-site panel", width, dose, "as", process[key])
                else:
                    process[key] = (width, dose)
                    print("collar", width, "dose", dose, flush=True)
                    check(panel)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
