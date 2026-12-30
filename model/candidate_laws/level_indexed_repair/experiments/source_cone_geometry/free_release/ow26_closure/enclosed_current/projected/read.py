"""Compare two independently located releases at the same oriented detectors."""

from collections import Counter
from fractions import Fraction as Q
import gzip
import json
from math import sqrt
from pathlib import Path
from runpy import run_path

PARENT = Path(__file__).resolve().parent.parent
baseline = run_path(str(PARENT / "read.py"))


def signed_ordinals(pages, roster, sender, receiver):
    """The kth issue on u→v matches the kth receipt of u at v."""
    issue = roster[sender][0].index(receiver)
    receipt = 3 + roster[receiver][1].index(sender)
    issued = [
        j
        for j, op in enumerate(bytes.fromhex(pages.get(str(sender), "")), 1)
        if op == issue
    ]
    received = [
        j
        for j, op in enumerate(bytes.fromhex(pages.get(str(receiver), "")), 1)
        if op == receipt
    ]
    return tuple(zip(issued, received, strict=True))


def projected(r_head_sq, r_tail_sq, edge_sq, fraction):
    """Twice the unnormalized signed projection and squared point radius."""
    projection = r_head_sq - r_tail_sq + (2 * fraction - 1) * edge_sq
    radius_sq = (
        (1 - fraction) * r_tail_sq
        + fraction * r_head_sq
        - fraction * (1 - fraction) * edge_sq
    )
    assert radius_sq > 0 and projection**2 <= 4 * edge_sq * radius_sq
    return projection, radius_sq


def analyse(panel, dose):
    roster = {int(u): v for u, v in panel["roster"].items()}
    cuts = baseline["cut_contacts"](roster, panel["sink"])
    sources = (0, panel["displaced"])
    assert sources[1] in roster[0][0] and sources[1] in cuts[2][0]
    books = [panel["books"][f"{arm}/{dose}"] for arm in ("central", "displaced")]
    surveys = {
        int(key.split("/")[0]): baseline["tickets"](pages, roster, panel["sink"])[1]
        for key, pages in panel["ruler"].items()
        if key.endswith(f"/{dose}")
    }
    assert books[0] == panel["ruler"][f"0/{dose}"]
    # The shifted-source shot pays the same dose from the new buyer. Its
    # debits supply the missing reciprocal purchase on the common opening.
    surveys[sources[1]] = baseline["tickets"](books[1], roster, panel["sink"])[1]

    def square(u, v):
        a, b = surveys[u], surveys[v]
        return Q(a[u] + b[v] - a[v] - b[u], 3 * dose)

    rows = {}
    for depth in (3, 4, 5):
        inside, edges = cuts[depth]
        for u, v in edges:
            assert (
                u in inside
                and v not in inside
                and sources[0] in inside
                and sources[1] in inside
            )
            flows = []
            for pages in books:
                out = signed_ordinals(pages, roster, u, v)
                back = signed_ordinals(pages, roster, v, u)
                flows.append((len(out), len(back)))
            edge_sq = square(u, v)
            shapes = [(square(s, v), square(s, u), edge_sq) for s in sources]
            assert all(min(triangle) > 0 for triangle in shapes)
            rows[u, v] = (flows, shapes)
    assert len(rows) == 57
    return rows


def mid_bounds(rows, tolerance=1):
    lower, upper = {}, {}
    for edge, (flows, shapes) in rows.items():
        currents = [a - b for a, b in flows]
        geometry = []
        for shape in shapes:
            projection, radius_sq = projected(*shape, Q(1, 2))
            if projection > 0:
                geometry.append(projection**2 / (4 * shape[2] * radius_sq**3))
        if len(geometry) != 2 or min(currents) <= tolerance:
            continue
        ratio_sq = geometry[0] / geometry[1]
        c, d = currents
        lower[edge] = ratio_sq * Q(d - tolerance, c + tolerance) ** 2
        upper[edge] = ratio_sq * Q(d + tolerance, c - tolerance) ** 2
    lo = max(lower, key=lower.__getitem__)
    hi = min(upper, key=upper.__getitem__)
    return (lo, lower[lo]), (hi, upper[hi])


def sign_window(flows, shapes, tolerance):
    """Open sign bounds inside an edge allowing any positive area and source."""
    lower, upper = Q(0), Q(1)
    for (out, back), shape in zip(flows, shapes, strict=True):
        head, tail, bond = shape
        zero = (bond + tail - head) / (2 * bond)
        if out - back > tolerance:
            lower = max(lower, zero)
        elif back - out > tolerance:
            upper = min(upper, zero)
    return lower, upper


def main():
    cases = json.loads(gzip.decompress((PARENT / "books.json.gz").read_bytes()))
    assert set(cases) == {
        f"{level}/{seed}" for level in (2, 3, 202) for seed in (1477, 2026)
    }
    for key, panel in cases.items():
        rows = analyse(panel, 96)
        errors = Counter()
        for flows, shapes in rows.values():
            assert sign_window(flows, shapes, 1)[0] < sign_window(flows, shapes, 1)[1]
            for (out, back), shape in zip(flows, shapes, strict=True):
                head, _ = projected(*shape, Q(1))
                assert head > 0
                if back > out:
                    errors[back - out] += 1
        assert max(errors) >= 4
        (lo, kmin), (hi, kmax) = mid_bounds(rows)
        assert kmin > kmax
        print(
            key,
            "largest reversed net",
            max(errors),
            "midpoint requires a ratio at least",
            round(sqrt(kmin), 6),
            "and at most",
            round(sqrt(kmax), 6),
        )
        if key == "202/1477":
            flows, shapes = rows[12, 25]
            assert flows == [(29, 24), (24, 29)]
            assert [projected(*shape, Q(1))[0] for shape in shapes] == [
                Q(221, 288),
                Q(161, 288),
            ]
            assert sign_window(flows, shapes, 1) == (Q(163, 384), Q(223, 384))
            assert (lo, hi) == ((16, 33), (8, 19))
            assert rows[lo][0] == [(28, 17), (16, 9)] and rows[hi][0] == [
                (24, 13),
                (42, 23),
            ]
            assert kmin > Q(1273, 1000) ** 2 and kmax < Q(633, 1000) ** 2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
