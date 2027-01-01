"""At what receipt does the causal past force the two interval ratios?"""

from pathlib import Path
from runpy import run_path

W = run_path(str(Path(__file__).resolve().with_name("waiting.py")))
Z = W["Z"]
R = W["T"]["PEER"]["TEST"]["R"]
RATIOS = (W["B"], W["A"])
OUTBOUND = {(131, 27): 13, (131, 30): -15, (131, 45): 2}
THREE = [((131, x), (170, y), 1, (135,)) for x, y in [(27, 20), (30, 23), (45, 35)]]


def forces(form, basis):
    return not W["reduce"](form, basis)


def short_edges(es):
    return [e for e in es if len(e[-1]) <= 1]


def weighted(es, exception):
    basis = W["build"](short_edges(es))
    if exception:
        a, b, c, d = [W[k] for k in ("FIRST", "SECOND", "THIRD", "FOURTH")]
        if {a, b, c, d} <= set(es):
            x = W["compare"](a, b)
            y = W["compare"](c, d)
            W["pivot"](W["plus"](W["plus"]({}, x, 25), y, 13), basis)
    return basis


def available(w, r, es):
    # Entry indices, including all intermediate receipts. The matching
    # graph can use the other readers even though the equations cannot.
    positions = {}
    for u in W["READERS"]:
        n = r["start"][str(u)][0]
        for j, (inc, _) in enumerate(w[u]):
            if inc:
                n += 1
                positions[u, n] = (u, j)
    graph = R["H"]["graph"](w, r["sink"])

    def get(u, n, include=True):
        stop = positions[u, n]
        past = R["reached"](graph, stop)
        if not include:
            past = past - {stop}
        edges = [e for e in es if positions[e[1]] in past]
        # The launching close is already in the matched past. Every
        # remote receiving close is followed by a visible issue.
        for x, y, _, _ in edges:
            assert positions[x] in past
            v, j = positions[y]
            if y != (u, n):
                assert (v, j + 1) in past and not w[v][j + 1][0]
        return edges

    return get, positions, graph


def early(w, get, positions, graph):
    # At 131 the immediate outgoing issue confirms the current close.
    # Pool the short labels away from the receiver 170 only.
    prior = short_edges(get(131, 45))
    assert len(prior) == 195
    assert THREE[0] in prior and THREE[1] in prior and THREE[2] not in prior
    pooled = [(x, y, i, t if y[0] == 170 else ()) for x, y, i, t in prior]
    assert forces(OUTBOUND, W["build"](pooled))
    assert not forces(OUTBOUND, W["build"]([e for e in pooled if e[1] != (131, 45)]))
    assert not forces(OUTBOUND, W["build"](prior))
    # Both complete books and the prospective stop at credit 34 have
    # a separate role. Only the earlier matches train the comparison.
    for x, y, issue, tail in THREE:
        u, i = positions[x]
        v, j = positions[y]
        assert w[u][i + 1] == (0, 170)
        assert w[v][j - 1 : j + 1] == ((1, 131), (1, 135))
        assert (u, i + 1) in graph[v, j - 1]
    before = short_edges(get(170, 34))
    assert len(before) == 197
    projected = before + [THREE[2]]
    assert not forces(W["B"], W["build"](projected))
    count_only = [(x, y, i, len(t)) for x, y, i, t in projected]
    assert not forces(W["B"], W["build"](count_only))
    pooled = [(x, y, i, t if y[0] == 170 else ()) for x, y, i, t in projected]
    assert forces(W["B"], W["build"](pooled))


def check(size, arm, w, r):
    es = W["arrows"](w, r, W["READERS"])
    assert set(THREE) <= set(es)
    assert Z["P"]["read"](w, r) == ((20, 29), (23, 31), (35, 46))
    days = Z["existence"](w, r, [(x, y) for x, y, _, _ in es], "168", W["READERS"])
    for form in (*RATIOS, OUTBOUND):
        a, b, c = sorted(form)
        assert (days[b] - days[a], days[c] - days[b]) == (4, 26)
    get, positions, graph = available(w, r, es)
    assert positions[170, 35] in R["reached"](graph, positions[131, 46])
    # Even the stronger hypothesis repeating every full label
    # fails to fix the ratio by the time of the later last pulse.
    last = get(131, 46)
    for basis in (W["build"](last), weighted(last, True)):
        assert not any(forces(form, basis) for form in RATIOS)
    exception = size == 11 and arm == "B"
    if exception:
        assert not any(forces(form, W["build"](short_edges(es))) for form in RATIOS)
    stops = (48, 61) if size == 11 else (47, 59) if arm == "B" else (44, 57)
    for u, k in zip((170, 131), stops, strict=True):
        earlier = weighted(get(u, k - 1), exception)
        assert not any(forces(form, earlier) for form in RATIOS)
        # Leave out the new local receipt as a possible close. Its
        # incoming history alone supplies the additional equations.
        now = weighted(get(u, k, False), exception)
        assert all(forces(form, now) for form in RATIOS)
    early(w, get, positions, graph)
    print(size, arm, "first credits at 170 and 131", *stops, flush=True)


def main():
    for size in (10, 11):
        arms = []
        for key, w, r, _ in Z["trials"](size):
            if key[1:] == ("168", "27-50-71"):
                check(size, key[0], w, r)
                arms.append(key[0])
        assert sorted(arms) == list("ABC")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
