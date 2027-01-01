"""Train on paths from 110[15] to one return and test later payment comparisons."""

from collections import defaultdict
from pathlib import Path
from runpy import run_path

INTAKE = Path(__file__).resolve().parents[1]
READ = run_path(str(INTAKE / "readings.py"))
TEST = READ["TEST"]
CLOSE = TEST["CLOSE"]
add, reduce_row = CLOSE["add"], CLOSE["reduce_row"]
# First credit sufficient to cover all future shapes, total shapes by priority,
# full reachable closes, non-tree edges, and the long ratio.
CASES = {
    "A": (21, (50, 50), 2579, 514, 39),
    "0": (22, (53, 53), 2570, 528, 27),
    "5": (22, (52, 52), 2574, 531, 28),
    "14": (23, (52, 52), 2593, 530, 31),
    "B": (19, (47, 49), 2535, 503, 36),
}


def classify(key, words, pred, edges):
    """Give each payment its five local readings. Count every issue in stock."""
    funds = dict.fromkeys(TEST["BUYERS"], 7)
    funds[14] += 1
    funds[46] -= 1
    if key.isdigit():
        funds[int(key)] += 1

    width, batch = {}, {}
    for u, book in words.items():
        spare = funds.get(u, 0)
        run = 0
        for k, (inc, _) in enumerate(book):
            spare += 1 if inc else -1
            run = run + 1 if inc else 0
            if inc:
                width[u, k] = run
                batch[u, k] = min(3, spare)

    links = {}
    for p, q in edges:
        (u, k), (v, end) = p, q
        a, h, n = width[p], width[q], batch[p]
        assert 1 <= a <= 3 and 1 <= h <= 3
        (m,) = [t for t in range(end - h + 1, end + 1) if words[v][t] == (1, u)]
        (issue,) = [t for x, t in pred[v, m] if x == u]
        assert words[u][issue] == (0, v) and 1 <= issue - k <= n
        assert all(not inc for inc, _ in words[u][k + 1 : k + 1 + n])
        assert k + n < len(words[u])
        assert n == 3 or k + n + 1 == len(words[u]) or words[u][k + n + 1][0]
        assert (p, q) not in links
        links[p, q] = a, issue - k, n, h, h + m - end
    return links, width


def paths(origin, links, *, stop=None, allowed=None):
    """Enumerate a path basis. At training restrict to ancestors of the stop."""
    keep = None
    if stop is not None:
        incoming = defaultdict(list)
        for p, q in links:
            incoming[q].append(p)
        keep = TEST["R"]["reached"](incoming, stop)
        assert origin in keep
    outgoing = defaultdict(list)
    for (p, q), shape in links.items():
        if keep is not None and q not in keep:
            continue
        if allowed is None or shape in allowed:
            outgoing[p].append((q, shape))
    path, shapes, joins = {origin: {}}, set(), []
    todo = [origin]
    for p in todo:
        for q, shape in outgoing[p]:
            shapes.add(shape)
            proposed = add(path[p], {shape: 1})
            if q in path:
                joins.append(add(proposed, path[q], -1))
            else:
                path[q] = proposed
                todo.append(q)
    if stop is not None:
        assert stop in path
    return path, shapes, joins


def train(origin, links, stop):
    path, shapes, joins = paths(origin, links, stop=stop)
    basis, modes = {}, {}
    for diff in joins:
        assert sum(diff.values()) == 0
        reduce_row(diff, basis, True)
    # A constant and two differences of intake-width offsets.
    for a, _, _, h, _ in shapes:
        mode = (1, (h == 2) - (a == 2), (h == 3) - (a == 3))
        reduce_row({i: v for i, v in enumerate(mode) if v}, modes, True)
    assert len(modes) == 3
    # Every ordered width pair occurs, including the largest downward offset.
    assert len({(a, h) for a, _, _, h, _ in shapes}) == 9
    return path, shapes, basis, len(joins)


def comparisons(paths_by_close, at, long_units, d_units=1):
    """Compare actual routes in units of two edges. D has four on +29."""

    def gap(n):
        return add(paths_by_close[at[n + 1]], paths_by_close[at[n]], -1)

    d = gap(21)
    assert sum(d.values()) == 2 * d_units
    for n, units in ((15, 3), (28, long_units), (30, 2)):
        yield add(gap(n), d, -units, d_units)


def test(paths_by_close, joins, basis, at, long_units, d_units=1):
    """Use frozen rows for every membership check."""
    for diff in joins:
        assert not reduce_row(diff, basis)

    for row in comparisons(paths_by_close, at, long_units, d_units):
        assert not reduce_row(row, basis)


def early_stop(links, at, stop, long_units, d_units=1):
    """Separate a failed prediction on a route from a second consistent clock."""
    fit, shapes, basis, count = train(at[15], links, at[stop])
    assert len(shapes) - len(basis) > 3
    short, used, joins = paths(at[15], links, allowed=shapes)
    assert used == shapes
    for row in comparisons(short, at, long_units, d_units):
        assert reduce_row(row, basis)
    # Imposing all joins on the very same alphabet removes those perturbations.
    extended = basis.copy()
    for diff in joins:
        reduce_row(diff, extended, True)
    assert len(shapes) - len(extended) == 3
    test(short, joins, extended, at, long_units, d_units)
    return len(fit), count, len(shapes), len(basis)


def sender_control(pred, succ, edges, at):
    """Changing just three senders' prices preserves all orders in B."""
    path, root = CLOSE["forest"](edges, {})
    shift = {(u, v): {11: 1, 41: -3, 43: -2}.get(u, 0) for (u, _), (v, _) in edges}
    CLOSE["fit"](pred, succ, edges, path, root, shift)
    for n, length, effect in ((21, 2, 0), (28, 72, 1)):
        assert root[at[n]] == root[at[n + 1]]
        d = add(path[at[n + 1]], path[at[n]], -1)
        assert sum(d.values()) == length
        assert sum(x * shift[k] for k, x in d.items()) == effect


def check(key, panel, mode):
    early, totals, reached, count, ratio = CASES[key]
    pred, succ, rc, edges = TEST["register"](panel)
    links, width = classify(key, panel[0], pred, edges)
    at = {n: rc[110, n] for n in range(15, 32)}
    assert all(width[p] == 1 for p in at.values())
    start = at[15]
    early_stop(links, at, 18, ratio)

    fit, known, frozen, train_count = train(start, links, at[19])
    assert len(known) - len(frozen) == 3
    assert sum(fit[at[16]].values()) == 6
    assert sum(fit[at[19]].values()) == 30
    assert all(at[n] not in fit for n in range(20, 32))
    path, used, joins = paths(start, links, allowed=known)
    assert used == known
    test(path, joins, frozen, at, ratio)

    # Independent extension to every encountered shape, using one return.
    total = totals[int(mode)]
    for n in range(19, early + 1):
        _, shapes, basis, _ = train(start, links, at[n])
        if n < early:
            assert len(shapes) < total
    assert len(shapes) == total == len(basis) + 3
    full, used, all_joins = paths(start, links)
    assert used == shapes and (len(full), len(all_joins)) == (reached, count)
    test(full, all_joins, basis, at, ratio)
    if key == "B":
        sender_control(pred, succ, edges, at)
    print(
        mode,
        key,
        len(fit),
        train_count,
        len(known),
        len(frozen),
        len(path),
        len(joins),
        early,
        total,
        reached,
        count,
        ratio,
    )


def pilot_29():
    """The original-priority +29 purchase changes the first sufficient stop."""
    pilot = run_path(str(INTAKE / "pulse" / "branches.py"))
    panel = pilot["panels"]()["29"]
    pilot["register"]("29", panel)
    pred, _, rc, edges = TEST["register"](panel)
    links, width = classify("29", panel[0], pred, edges)
    at = {n: rc[110, n] for n in (15, 16, 19, 20, 21, 22, 28, 29, 30, 31)}
    assert all(width[p] == 1 for p in at.values())
    assert early_stop(links, at, 19, 25, 2) == (73, 13, 22, 13)
    assert early_stop(links, at, 20, 25, 2) == (101, 30, 37, 30)
    fit, known, frozen, count = train(at[15], links, at[21])
    assert (len(fit), count, len(known), len(frozen)) == (165, 61, 40, 37)
    assert sum(fit[at[16]].values()) == 6 and sum(fit[at[21]].values()) == 40
    assert all(at[n] not in fit for n in (22, 28, 29, 30, 31))
    path, used, joins = paths(at[15], links, allowed=known)
    assert used == known and (len(path), len(joins)) == (2264, 376)
    test(path, joins, frozen, at, 25, 2)
    print(
        "+29 at ordinary priority: 19 and 20 insufficient, 21 gives X:D:G:Z = 3:2:25:2"
    )


def main():
    samples = list(TEST["R"]["H"]["panels"]())
    old = {"A": samples[2], "B": samples[3]}
    old.update({str(k): p for k, p in TEST["extra"](old["A"])})
    records = READ["archive"](
        "marks", "d73dbb50af4aaab50411071d5dc321ef5cb6943ebb35a9089dc849e9f781186b"
    )
    assert set(records) == {"0", "1"} and old.keys() == CASES.keys()
    print(
        "priority case train joins shapes rank tested joins cover shapes full joins G/D"
    )
    for mode, cases in records.items():
        assert cases.keys() == CASES.keys()
        for key in CASES:
            panel = READ["panel"](cases[key], old[key], mode == "1", key)
            check(key, panel, mode)
    pilot_29()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
