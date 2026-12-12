"""Field accounting with the free evolution held during the strokes."""

from fractions import Fraction as Q

from .. import read as held

r = held.r


def replay(db, cut, tours):
    ids, lo, hi, _ = r.price.chart(db, 5)
    i, j = cut["outward_bridge"]
    assert set(cut["owners"]) <= set(ids)

    def one(cols, exchanges):
        q = r.Matrix([int(k in cols) - 3 * int(k == r.A) for k in ids])
        assert lo * q == hi * q
        u = dict(zip(ids, map(Q, lo * q), strict=True))
        stock = {
            k: (6 if k == r.A else 0 if k == r.B else 1 if k in cols else 4)
            for k in ids
        }
        flux = {}
        prices = []
        seen = []
        for a, b in exchanges:
            term = r.swap_term(stock[a], stock[b])
            stock[a], stock[b] = term.left, term.right
            before = u[a] - u[b] + flux.get((a, b), 0)
            prices.append(((before + term.flux) ** 2 - before**2) / 36)
            flux[a, b] = flux.get((a, b), 0) + term.flux
            flux[b, a] = -flux[a, b]
            assert (i, j) not in flux
            seen.append((stock[i], stock[j]))
        return prices, seen

    result = []
    slope = Q(0)
    for t in tours:
        arms = [one(c, t["exchanges"]) for c in r.MATCHED]
        (low, bridge), (_, middle), (high, other) = arms
        assert bridge == middle == other
        assert all(sum(x) == Q(3, 2) for x, _ in arms)
        gross = [sum(max(p, 0) for p in x) for x, _ in arms]
        slope += Q(t["tickets"], 408) * (gross[2] - gross[0])
        result.append(
            dict(
                face=t["face"],
                net_each="3/2",
                positive_steps=list(map(str, gross)),
                bridge_stock_changes=sum(p != (4, 4) for p in bridge),
            )
        )
    _, potentials = r.patch()
    v = [potentials(c)[r.A, r.B] for c in r.MATCHED]
    service = [((z + 3) ** 2 - z**2) / 72 for z in v]
    work = service[2] - service[0]
    assert work == Q(25, 1224)
    gross = max(0, service[2]) - max(0, service[0]) - slope
    return dict(
        service=list(map(str, service)),
        tours=result,
        weighted_reference_positive_slope=str(slope),
        service_minus_reference_positive_slope=str(gross),
        net_slope=str(work),
    )
