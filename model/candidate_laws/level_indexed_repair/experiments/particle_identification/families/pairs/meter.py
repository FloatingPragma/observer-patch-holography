"""Read the first deflected payment against two independently funded pilot arrivals."""

from dataclasses import replace
from flights import LEVEL, chart, compare_archive, opening, record, roster, working


def lead(backwards, contacts, occupied):
    if len(backwards) == contacts + 1:
        return tuple(reversed(backwards))
    for u in sorted(chart(backwards[-1])):
        homes = {v // 2 for v in backwards}
        if u // 2 in occupied | homes or not working(LEVEL, u // 2):
            continue
        path = lead((*backwards, u), contacts, occupied)
        if path:
            return path
    return ()


def geometry():
    v = 0
    for sign in (1, -1):
        _, _, ring = opening(v, sign, 7)
        for j, h in enumerate(ring):
            a = 2 * h
            doors = chart(a)
            f = 2 * ring[(j + sign) % 5] + 1
            b = doors[(doors.index(f) + 1) % 3]
            if b // 2 in ring or not working(LEVEL, b // 2):
                continue
            extras = sorted(set(chart(b)) - {a})
            if not (a < min(extras) or a > max(extras)):
                continue
            p, q = extras
            first = lead((b, p), 3, set(ring) | {q // 2})
            if not first:
                continue
            second = lead((b, q), 5, set(ring) | {u // 2 for u in first})
            if second:
                return v, sign, j, a, b, first, second
    raise ValueError("No instrument fits the registered geometry.")


def fixture(spec, wide, reversed_priority):
    v, sign, _, a, b, first, second = spec
    base, loc, ring = opening(v, sign, wide)
    hand, stock, priority = base.hand.copy(), base.stock.copy(), base.priority.copy()
    for path in (first, second):
        for start, end in zip(path, path[1:]):
            stock[loc(start)] = 1
            hand[loc(start)] = chart(start).index(end)
    hand[loc(b)] = chart(b).index(first[-2])
    order = sorted(chart(b), reverse=a == min(chart(b)))
    assert order[-1] == a
    if reversed_priority:
        order.reverse()
    priority[loc(b)] = [loc(u) for u in order]
    return replace(base, stock=stock, hand=hand, priority=priority), loc, ring


def measure():
    spec = geometry()
    v, sign, j, a, b, first, second = spec
    cases = {}
    rosters = {}
    for rev in (0, 1):
        base, loc, ring = fixture(spec, 7, rev)
        enlarged, loc2, _ = fixture(spec, 8, rev)
        rosters[rev] = {}
        for mode in ("blank", "solo", "0", "2", "4", "-2", "-4"):
            incoming = [] if mode == "blank" else [a]
            if mode not in ("blank", "solo"):
                depth = int(mode)
                incoming.append(2 * ring[(j - sign * depth) % 5])
            for mask in range(4):
                grants = list(incoming)
                if mask & 1:
                    grants.append(first[0])
                if mask & 2:
                    grants.append(second[0])
                primary = record(base, loc, grants, 5)
                assert primary == record(enlarged, loc2, grants, 5)
                for frame in primary:
                    for u in frame.keys() - rosters[rev].keys():
                        rosters[rev][u] = roster(base, int(u))
                cases[f"{rev}/{mode}/{mask}"] = primary
    return dict(
        corner=v,
        sense=sign,
        sector=j,
        anchor=a,
        receiver=b,
        pilots=[first, second],
        ring=ring,
        rosters=rosters,
        cases=cases,
    )


if __name__ == "__main__":
    result = measure()
    compare_archive(result, "timing.json.gz")
    print("Verified 56 timed exposures on two physical collars.")
