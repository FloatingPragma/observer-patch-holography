"""Retest the same receiver with shorter pilots and an equal-budget separate flight."""

from dataclasses import replace
from flights import LEVEL, chart, compare_archive, record, roster, working
from meter import fixture, geometry


def detached(spec):
    base, _, ring = fixture(spec, 7, False)
    protected = {2 * h + lane for h in ring for lane in range(2)}
    protected.update(u for path in spec[-2:] for u in path)
    for _ in range(2):
        protected |= {v for u in protected for v in chart(u)}
    names = set(base.names)
    for h in base.names:
        w = 2 * h
        if w in protected or not working(LEVEL, h):
            continue
        for t in chart(w):
            if (
                t not in protected
                and t // 2 in names
                and working(LEVEL, t // 2)
                and all(u // 2 in names for u in chart(w) + chart(t))
            ):
                return w, t
    raise AssertionError("No disjoint one-contact guide")


def acquire():
    spec = geometry()
    _, sign, j, a, b, first, second = spec
    w, target = detached(spec)
    cases = {}
    rosters = {}
    for wide in (7, 8):
        for rev in (0, 1):
            base, loc, ring = fixture(spec, wide, rev)
            hand, stock = base.hand.copy(), base.stock.copy()
            assert stock[loc(w)] == stock[loc(target)] == 0
            stock[loc(w)] = 1
            hand[loc(w)] = chart(w).index(target)
            mesh = replace(base, hand=hand, stock=stock)
            rosters.setdefault(rev, {})
            for mode in ("0", "2", "4", "separate", "pilots"):
                grants = [] if mode == "pilots" else [a]
                if mode == "separate":
                    grants.append(w)
                elif mode != "pilots":
                    grants.append(2 * ring[(j - sign * int(mode)) % 5])
                for mask in range(4):
                    pilots = [
                        path[2]
                        for bit, path in enumerate((first, second))
                        if mask & (1 << bit)
                    ]
                    key = f"{rev}/{mode}/{mask}"
                    trial = record(mesh, loc, grants + pilots, 5)
                    if wide == 8:
                        assert trial == cases[key]
                    else:
                        cases[key] = trial
                        for frame in trial:
                            for u in frame.keys() - rosters[rev].keys():
                                rosters[rev][u] = roster(mesh, int(u))
    return dict(
        anchor=a,
        receiver=b,
        pilots=[first[2:], second[2:]],
        separate=[w, target],
        cases=cases,
        rosters=rosters,
    )


if __name__ == "__main__":
    compare_archive(acquire(), "calibrated.json.gz")
    print(
        "Verified 40 independently retimed and equal-budget exposures on both collars."
    )
