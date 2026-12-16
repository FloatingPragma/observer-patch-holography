"""Uniform-exterior bounds for the measured sign entropies, in nats."""

from itertools import product
import json
from pathlib import Path

from flint import arb, ctx, fmpq

from . import bit_range as br
from .regional_null import STOPS, nb

OUT = Path(__file__).with_suffix(".json")
SCALE = 100000
KINDS = ("joint", "count", "separate")


def signs(g, links):
    for bits in product((0, 1), repeat=len(links)):
        e = nb.ID
        for i, bit in zip(links, bits, strict=True):
            e = e @ (nb.P[i] if bit else nb.ID - nb.P[i])
        yield nb.pull(g, e)


def rows(ms, g, links):
    """For 20 rho=I+sum t_i M_i, read constant then four coefficients."""
    for e in signs(g, links):
        x = 128 * e
        assert (x.real == x.real.round()).all() and (x.imag == x.imag.round()).all()
        a = br.lift(x)
        # Real embedding doubles the complex trace.
        yield [fmpq(br.trace(a * m), 2 * 128 * 20) for m in [br.EYE, *ms]]


def regroup(p):
    assert min(p) >= 0 and sum(p) == 1
    n = len(p).bit_length() - 1
    counts = [
        sum(v for i, v in enumerate(p) if i.bit_count() == k) for k in range(n + 1)
    ]
    singles = [sum(v for i, v in enumerate(p) if i & (1 << k)) for k in range(n)]
    return p, counts, [v for q in singles for v in (q, 1 - q)]


def bounds(p, blank):
    """Lower via vertex entropy. Upper via blank surprisal and D>=0."""
    lo = -sum(arb(q) * arb(q).log() for q in p if q)
    hi = -sum(arb(q) * arb(r).log() for q, r in zip(p, blank, strict=True))
    return lo, hi


def cut(t, data):
    rates = [a + sum(x * y for x, y in zip(b, t, strict=True)) for a, *b in data]
    return [
        bounds(p, q)
        for p, q in zip(regroup(rates), regroup([r[0] for r in data]), strict=True)
    ]


def enclose(pairs):
    # Integer outward rounding avoids tie breaking between repeated extrema.
    low = min(int((a * SCALE).floor().unique_fmpz()) for a, _ in pairs)
    high = max(int((b * SCALE).ceil().unique_fmpz()) for _, b in pairs)
    assert high - low < SCALE * arb(2).log()
    return {"lower": low, "upper": high, "width": high - low}


def receipt():
    raw = json.loads(br.OUT.read_text())
    ms = br.basis()
    tables = [list(rows(ms, u, edges)) for u, edges in STOPS]
    panels = {k: {name: [] for name in KINDS} for k in ("B", "A", "sum")}
    with ctx.workprec(128):
        count = 0
        for w in br.vertices(raw["rays"], ms):
            count += 1
            b, a = [cut(w.entries(), data) for data in tables]
            for k, x, y in zip(KINDS, b, a, strict=True):
                panels["B"][k].append(x)
                panels["A"][k].append(y)
                panels["sum"][k].append((x[0] + y[0], x[1] + y[1]))
        assert count == raw["summary"]["vertices"]
        return dict(
            manifest=raw["manifest"],
            vertices=count,
            scale=SCALE,
            intervals={
                k: {name: enclose(v) for name, v in p.items()}
                for k, p in panels.items()
            },
        )


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2))
