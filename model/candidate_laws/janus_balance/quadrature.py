"""Cross the final questions only and bound time aliases from two quadratures."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from flint import arb, ctx

from ..janus_exchange.audit import check, digest
from . import odds, odds_replay, odds_trial


def score(books, counts, transverse):
    left, right = [{h: v for entry in log for h, v in entry.new} for log in (books[0], books[79])]
    check(len(left) == 80 and left == right)
    for h, peer in enumerate(odds.partners(1)):
        local = odds_trial.pages(books[h], peer)
        copied = odds_trial.pages(books[peer], h)
        path = tuple(odds_trial.history(books[peer], copied))
        check(path == tuple(odds_trial.history(books[h], local)) and len(path) == 3)
        check(copied[0] == left[h].page)
        label = "plus" if copied[0].x > 0 else "minus"
        sign = -copied[1].w if transverse else 1
        check([p.q for p in copied[8:]] == [0, 5, 0, 5])
        for i in (0, 1):
            counts[label, i, path[-1], sign*copied[8+i].w*copied[10+i].w] += 1


def split(counts):
    return {name: [[[counts[name, i, n, k] for k in (-1, 1)] for n in range(4)]
                   for i in (0, 1)] for name in ("plus", "minus")}


def collect(arm):
    start, size = ((18820000, 256), (18830000, 256), (18840000, 128))[arm]
    options = dict(transverse=arm != 0, reverse=arm == 2)
    counts = Counter()
    sha = sha256()
    for seed in range(start, start+size):
        books = odds.settle(1, seed, seed % 3, **options)
        if seed == start:
            for order in range(3):
                check(books == odds.settle(1, seed, order, **options))
            if arm == 1:
                old = odds.settle(1, seed, seed % 3)
                check(all(x[:10] == y[:10] for x, y in zip(books, old, strict=True)))
        odds_replay.inspect(1, seed, books, **options)
        sha.update(bytes.fromhex(digest(books)))
        score(books, counts, arm != 0)
    if not arm:
        old = json.loads(Path(__file__).with_name("odds_held.json").read_text(encoding="utf-8"))
        check(sha.hexdigest() == old[1]["sha256"])
    return dict(start=start, size=size, **options, sha256=sha.hexdigest(), groups=split(counts))


def band(cell):
    minus, plus = cell
    radius = (2*arb(1920).log()/(minus+plus)).sqrt()
    value = arb(plus-minus)/(minus+plus)
    return (value-radius).union(value+radius)


def channel(name, side):
    g = 1/arb(5).sqrt()
    if not side:
        return 2*((1+g)/2).sqrt().atanh(), arb(0)
    r2 = (3+(2*g if name == "plus" else -2*g))/5
    p = g*g if name == "plus" else g
    return 2*r2.sqrt().atanh(), p*p/r2


def likelihood(cell):
    """Enclose both binomial Chernoff roots, including all-equal observations."""
    m, p = cell
    r = arb(p)/(m+p)
    threshold = arb(1920).log()

    def endpoint(outside):
        inside = r
        for _ in range(48):
            x = (inside+outside)/2
            loss = arb(0)
            if p:
                loss += p*(r/x).log()
            if m:
                loss += m*((1-r)/(1-x)).log()
            if loss > threshold:
                outside = x
            elif loss < threshold:
                inside = x
            else:
                break
        return 2*outside-1

    return endpoint(arb(0)).union(endpoint(arb(1)))


def defect(rows, name, n, sharper):
    total = arb(0)
    read = likelihood if sharper else band
    tilt = endpoint_weight(name, n) if sharper else 0
    a, b = [channel(name, i)[0] for i in (0, 1)]
    for side in (0, 1):
        gap, z = channel(name, side)
        direct, cross = (read(row["groups"][name][side][n]) for row in rows[:2])
        sine, cosine = (gap*n).sin_cos()
        weight = tilt if side else -tilt*b/a
        # Combine coefficients first. Each sign mean enters only once.
        total += 1-(cosine+weight*sine)*(direct-z)/(1-z)
        total += (weight*cosine-sine)*cross/(1-z).sqrt()
    return total.upper()


def endpoint_weight(name, n):
    return {0: 2, 3: -2}.get(n, 0) if name == "plus" else 0


def floor(name, n, sharper):
    """Cover 1/2 <= absolute lag <= max(n, 3-n) without sampling point minima."""
    a, b = [channel(name, i)[0] for i in (0, 1)]
    tilt = abs(endpoint_weight(name, n)) if sharper else 0
    if tilt:
        # The remaining half-unit has a nonnegative quadratic lower bound.
        check(b > a and (a*a+b*b)/2-(a**4+b**4)/96-tilt*b*(b*b-a*a)/12 > 0)
    values = []
    for k in range(512, 1024*max(n, 3-n)):
        interval = arb(k).union(arb(k+1))/1024
        value = 2-(a*interval).cos()-(b*interval).cos()
        if tilt:
            value += tilt*((b*interval).sin()-b/a*(a*interval).sin())
        values.append(value.lower())
    return min(values)


def limits(rows, *, sharper=False):
    with ctx.workprec(128):
        result = {}
        for name in ("plus", "minus"):
            for count in range(4):
                gap = floor(name, count, sharper)
                check(gap > 0)
                risk = defect(rows, name, count, sharper)/gap
                check(risk >= 0)
                result[name, count] = (gap, risk.upper())
        return result


if __name__ == "__main__":
    print(json.dumps([collect(i) for i in range(3)], indent=2))
