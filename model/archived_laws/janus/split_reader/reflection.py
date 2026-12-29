"""An exact comparison of joint readers. No settlement or particle model."""

from functools import cache

from .. import law, network


def requests(center, first, second):
    """Orient the five other axes toward the center. Order them around its link."""
    ring = {p for p in network.ports if p != center and network.side(center, p) > 0}
    if not {first, second} <= ring or first == second or network.side(first, second) < 0:
        raise ValueError("Choose a directed edge of the center's link")
    cycle = [first, second]
    while len(cycle) < 5:
        nxt, = (p for p in ring.difference(cycle) if network.side(p, cycle[-1]) > 0)
        cycle.append(nxt)
    return (center, *cycle, center)


def rows(menu):
    """One private draw with the ordinary pole-axis probabilities at the center."""
    c, *rim, _ = menu
    yield menu
    for j in range(5):
        reflected = [c if t == j else rim[(2*j - t) % 5] for t in range(5)]
        yield (rim[(j + 1) % 5], *reflected, rim[j - 1])


@cache
def _decoder(menu):
    if len(menu) != 7 or menu != requests(*menu[:3]):
        raise ValueError("Unregistered comparison order")
    table = {}
    for p in network.ports:
        for poles in rows(menu):
            word = tuple(law.compare(*law.reports(p, q, k))
                         for q, k in zip(menu, poles, strict=True))
            if word in table:
                raise ValueError("Ambiguous joint reply")
            table[word] = p
    return table


def read(pages):
    """Decode from ordered public pages alone, using the agreed orientation."""
    menu = tuple(page.q for page in pages)
    if any(page.x not in (-1, 1) or page.y not in (-1, 1)
           or page.w != page.x * page.y for page in pages):
        raise ValueError("Invalid signs")
    return _decoder(menu)[tuple(page.w for page in pages)]
