"""Two neutral labels with distinct origins on one live nine-holder fork."""

from collections import defaultdict
from functools import cache
import json
from pathlib import Path

from flint import acb, arb, ctx

from ..row_26 import probe_paths as pp

OUT = Path(__file__).with_suffix(".json")
SITES = "HGIDCEFBA"
TAG, LOWER, EMPTY = -2, -1, -3
START = (0, 1, 2, EMPTY, LOWER, TAG, 3, 4, 5)
LAYERS = (("CB", "GI"), ("CD", "BF"), ("DE", "BA"), ("DG",), ("GH",))
SIDES = dict(pp.CUTS, DE="E")
SCALE = 10**15


def field(w, link):
    """Thirds, outward from the first named holder. H feeds 3 to parked V."""
    labels = (w[SITES.index(i)] for i in SIDES[link])
    charge = sum(1 if c >= 0 else -3 if c == LOWER else 0 for c in labels)
    charge -= 3 * int("H" in SIDES[link])
    return charge if link == "CD" else -charge


def walks(stop=11):
    """Track colour origins, merging amplitudes before the terminal tests."""

    @cache
    def turn(change):
        d = arb(change) / 216
        g = arb.pi() / 4
        k = (g * g + d * d).sqrt()
        z = acb(0, -g - d).exp()
        return z * acb(k.cos(), d * k.sin() / k), z * acb(0, g * k.sin() / k)

    state = {START: acb(1)}
    for j in range(stop):
        for w in state:
            state[w] *= acb(0, -arb(sum(field(w, e) ** 2 for e in SIDES)) / 108).exp()
        for link in LAYERS[j % 5]:
            a, b = map(SITES.index, link)
            nxt = defaultdict(acb)
            for w, amp in state.items():
                swapped = list(w)
                swapped[a], swapped[b] = w[b], w[a]
                alt = tuple(swapped)
                stay, move = turn(field(alt, link) ** 2 - field(w, link) ** 2)
                nxt[w] += amp * stay
                nxt[alt] += amp * move
            state = nxt
        yield state


def readings(state, receivers):
    # Group by the two *ordered* neutral outcomes. Delete the tag, then
    # pp.predictions groups the vacancy and lower by their remaining mask.
    groups = defaultdict(dict)
    for w, amp in state.items():
        i, j = w.index(TAG), w.index(EMPTY)
        x, y = SITES[i], SITES[j]
        if x in receivers or y in receivers:
            groups[x, y][w[:i] + w[i + 1 :]] = amp
    out = {k + r: [arb(0)] * 10 for k in "ED" for r in receivers}
    for (x, y), terms in groups.items():
        for _, t in pp.predictions(terms, pp.parameters()):
            for key in ("E" + x, "D" + y):
                if key in out:
                    out[key] = [a + b for a, b in zip(out[key], t, strict=True)]
    return out


def fixed(x):
    answer = (x * SCALE + arb(1) / 2).floor().unique_fmpz()
    assert answer is not None
    return int(answer)


def control(rows):
    """Cofactor null vector at fixed two triple marginals and fixed E total."""
    h, i = rows["EH"][6:], rows["EI"][6:]
    a, b = [[arb(t.numerator) / t.denominator for t in r] for r in pp.parameters()]
    c = [x + y for x, y in zip(h, i, strict=True)]

    def det(j):
        x, y, z = [i for i in range(4) if i != j]
        return (
            a[x] * (b[y] * c[z] - b[z] * c[y])
            + a[y] * (b[z] * c[x] - b[x] * c[z])
            + a[z] * (b[x] * c[y] - b[y] * c[x])
        )

    v = [(-1) ** j * det(j) for j in range(4)]
    norm = sum(abs(x) for x in v)
    v = [x / norm for x in v]

    def project(w):
        return sum(x * y for x, y in zip(w, v, strict=True))

    if project(h) < 0:
        v = [-x for x in v]
    assert all(0 in project(w) for w in (a, b, c))
    return v


def contrast(rows, drive):
    """Logs of cross ratios and E's centroid angle, high minus low at ±1/16."""
    result = []
    s = arb(5).sqrt()
    for sign in (1, -1):
        p = {
            k: row[5]
            + sign * sum(x * y for x, y in zip(drive, row[6:], strict=True)) / 16
            for k, row in rows.items()
        }

        def cross(x):
            return (p["E" + x] * p["DI"] / (p["EI"] * p["D" + x])).log()

        angle = (2 * p["EI"] / (s * p["EH"] - p["EI"])).atan()
        result.append([cross("H"), cross("G"), angle, p["EH"], p["EI"]])
    return [x - y for x, y in zip(*result, strict=True)]


def report():
    with ctx.workprec(144):
        stops = {}
        for j, state in enumerate(walks(), 1):
            if j in (6, 11):
                rows = readings(state, "HIG")
                stops[str(j)] = {k: list(map(fixed, row)) for k, row in rows.items()}
        v = control(rows)
        target = contrast(rows, [1, 0, 0, 0])

        def scaled(r):
            return contrast(rows, [r * x for x in v])

        assert scaled(arb(954) / 1000)[0] < target[0] < scaled(arb(955) / 1000)[0]
        held = scaled(arb("0.9545", "0.0005"))[1]
        assert 0 < held < arb("0.00013") < arb("0.002") < target[1]
        return dict(
            manifest=pp.n.reg.DIGEST,
            scale=SCALE,
            rows=stops,
            columns="independent then joint, each reference and four derivatives Y1 Y2 Y3 Y4",
            fixed_local=list(map(fixed, v)),
            differences="log H:I cross, log G:I cross, E angle radians, EH, EI",
            Y1=list(map(fixed, target)),
            control=list(map(fixed, contrast(rows, v))),
            match_interval=[".954", ".955"],
            matched_G_I_bound=["0", ".00013"],
        )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
