"""Replay the words independently, with the registered v4 generators.

No composition at detections or rank assumption enters the dynamics
here. Each prefix propagates as an unnormalized density matrix, adding
probabilities for the distinct positive reports.
"""

from fractions import Fraction as F
from itertools import combinations, pairwise, permutations, product

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import blind_flight as blind
from . import meeting_source as source
from . import return_frames as frames
from . import return_reader as reader
from . import return_sky as sky
from .test_motion import same, saved

ALL = "ABCDEFG"
END = reader.END


def instrument(raw, tag):
    reg = source.read()
    numbers = reg["fork"]
    links = source.inspect(reg)
    edges = [(numbers[i], numbers[j]) for i, j in source.FORK_EDGES]
    assert [links[a][b][2] for a, b in edges] == [4, 5, 6, 10, 15, 26]
    labels = dict.fromkeys(numbers, 1)
    labels[numbers[0]] = tag
    s = Sector(edges, labels, [3, 4, -1, 6, -1, 1])
    assert (
        s.exterior[s.owners.index(numbers[-1])] == 7 and sum(map(abs, s.exterior)) == 7
    )
    assert len(s.words) == 7 and len(set(s.fluxes)) == 1
    assert [
        [
            ALL[numbers.index(a)] + ALL[numbers.index(b)]
            for a, b in (edges[k] for k in group)
        ]
        for group in s.layers
    ] == raw["contacts"]
    sites = {
        i: next(k for k, w in enumerate(s.words) if w[s.owners.index(a)] == tag)
        for i, a in zip(ALL, numbers, strict=True)
    }
    steps = [expm(-1j * s._generator(g)) for g in s.layers]
    visits = {
        i: next(
            k for k, g in enumerate(s.layers) if a in {h for j in g for h in s.edges[j]}
        )
        for i, a in zip(ALL, numbers, strict=True)
    }
    return steps, sites, visits


def history(machine, word, horizon=20, expanded=False, dephase=False):
    maps, z, visits = machine
    n = len(word) - 1
    r = np.zeros((n, 7, 7), complex)
    r[0, z[word[0]], z[word[0]]] = 1
    initial = visits[word[0]]
    out = np.zeros(horizon + 1)
    for tick in range(1, 4 * horizon + 1):
        time, slot = divmod(initial + tick, 4)
        u = maps[slot]
        r = u @ r @ u.T.conj()
        if dephase:
            r *= np.eye(7)
        hit = [i for i in (ALL if expanded else END) if visits[i] == slot]
        after = r.copy()
        for a in hit:
            i = z[a]
            after[:, i, :] = 0
            after[:, :, i] = 0
        for a in hit:
            i = z[a]
            for m, letter in enumerate(word[1:]):
                p = r[m, i, i].real
                if a != letter:
                    if expanded:
                        after[m, i, i] += p
                elif m == n - 1:
                    assert a == word[0]
                    out[time] += p
                else:
                    after[m + 1, i, i] += p
        r = after
    return out


def test_direct_clock_dynamics():
    raw = reader.read()
    v = instrument(raw, 2)
    other = instrument(raw, 3)
    for a, b in zip(v[0], other[0], strict=True):
        np.testing.assert_allclose(a, b, atol=1e-14)
    assert v[1:] == other[1:]
    assert len(raw["seven_clocks"]) == 42
    assert len(raw["repeated"]) == 12
    for a, b in permutations(ALL, 2):
        h, p = raw["seven_clocks"][a + b]
        tape = history(v, a + b + a, 7, expanded=True)
        assert np.max(abs(tape[:h])) < 1e-24
        assert abs(tape[h] / float(F(p)) - 1) < 1e-12
    for a, b in permutations(END, 2):
        h, p = raw["repeated"][a + b]
        tape = history(other, a + (b + a) * 3)
        assert np.max(abs(tape[:h])) < 1e-24
        assert abs(tape[h] / float(F(p)) - 1) < 1e-12
    for path in reader.cycles():
        expect = [float(F(x)) for x in raw["by_clock"][path[0]]["probability"][path]]
        assert np.max(abs(history(v, path) - expect)) < 1e-14
    for path, line in raw["all_contacts_measured"].items():
        expect = [float(F(x)) for x in line]
        assert np.max(abs(history(v, path, dephase=True) - expect)) < 1e-14
    assert abs(history(v, "AFA")[4] - 1 / 128) < 1e-14
    assert abs(history(v, "AFA", dephase=True)[4] - 1 / 64) < 1e-14


def test_alternative_family():
    # Independently count labelled shapes from unlabelled trees. Strip
    # interior names; all pairwise leaf distances determine a reduced
    # tree, including the lengths of its unsubdivided paths.
    theoretical = set()
    for n in range(6, 10):
        for g in nx.nonisomorphic_trees(n):
            leaves = [k for k, v in g.degree if v == 1]
            if len(leaves) != 4 or max(dict(g.degree).values()) > 3:
                continue
            d = dict(nx.all_pairs_shortest_path_length(g))
            for p in permutations(leaves):
                theoretical.add(tuple(d[i][j] for i, j in combinations(p, 2)))
    oriented = set()
    for _, edges in blind.candidates():
        g = nx.Graph(edges)
        assert nx.is_tree(g)
        shape = tuple(nx.shortest_path_length(g, i, j) for i, j in combinations(END, 2))
        assert shape in theoretical
        turns = []
        for fork in ("U", "V"):
            branches = []
            for a, b in edges:
                if fork not in (a, b):
                    continue
                h = g.copy()
                h.remove_edge(a, b)
                away = nx.node_connected_component(h, b if a == fork else a)
                branches.append("".join(sorted(set(END) & away)))
            m = branches.index(min(branches))
            turns.append(tuple(branches[m:] + branches[:m]))
        oriented.add((shape, tuple(turns)))
    assert len(oriented) == 4 * len(theoretical) == 672


def test_blind_readers():
    rows = blind.run()
    same(rows, saved("blind_flight"))
    assert rows["union_risk"] < 2e-13
    for i, r in rows["readers"].items():
        assert r["allowed"] == ["FAEG:|"]
        assert len(r["allowed_at_looser_bound"]) == (2 if i in "FE" else 1)
    # The survivors at the looser resolution predict an extra visit
    # on a particular measured return.
    for alt, path in (("FAEG:G|", "FGF"), ("FAEG:A|", "EAE")):
        forecasts = []
        for key in ("FAEG:|", alt):
            t = blind.forecast(key, 8)
            forecasts.append(sum(reader.leading(t[a][b]) for a, b in pairwise(path)))
        assert forecasts == [5, 6]


def test_alternative_probabilities():
    # Independently propagate all four columns from their respective
    # first contacts, projecting out all positive replies. Do not use
    # scan's integer scaling or the analytic word law.
    raw = reader.read()
    samples = (
        np.array([[raw["untimed"][i][j] for j in END + "?"] for i in END])
        / raw["repeats_per_source"]
    )
    keep = {i: [] for i in END}
    loose = {i: [] for i in END}
    gate = expm(-1j * np.pi / 4 * np.array([[1, -1], [-1, 1]]))
    for key, edges in blind.candidates():
        nodes = list(END) + sorted({i for e in edges for i in e} - set(END))
        ids = [(nodes.index(a), nodes.index(b)) for a, b in edges]
        x = np.zeros((len(nodes), 4), complex)
        out = np.zeros((4, 4))
        for step in range(blind.HORIZON + 1):
            for a, b in ids:
                x[a], x[b] = gate @ np.stack([x[a], x[b]])
                if a < 4:
                    out[:, a] += abs(x[a]) ** 2
                    x[a] = 0
                    if not step:
                        x[a, a] = 1
        tail = np.linalg.norm(x, axis=0)[:, None] ** 2
        assert abs(out.sum(axis=1) + tail[:, 0] - 1).max() < 1e-12
        miss = np.maximum(
            out - samples[:, :4] - samples[:, 4:], samples[:, :4] - out - tail
        ).max(axis=1)
        for i, v in zip(END, miss, strict=True):
            if v <= float(blind.EPS):
                keep[i].append(key)
            if v <= float(blind.LOOSE):
                loose[i].append(key)
    forecasts = saved("blind_flight")["readers"]
    for i in END:
        assert sorted(keep[i]) == sorted(forecasts[i]["allowed"])
        assert sorted(loose[i]) == sorted(forecasts[i]["allowed_at_looser_bound"])


def test_recutting_clocks():
    # Every strict priority on the selected seven holders. At most
    # the two cyclic orders at each trivalent holder can differ.
    _, es = next(t for t in blind.candidates() if t[0] == "FAEG:|")
    found = set()
    for edges in permutations(es):
        clocks = []
        for i in END:
            row, _d, _ = blind.scan(edges, i, 10)
            clocks.append([reader.leading(row[j]) for j in END])
        key = []
        for word in reader.cycles():
            key.append(
                sum(clocks[END.index(i)][END.index(j)] for i, j in pairwise(word))
            )
        found.add(tuple(key))
    assert len(found) == 4


def test_series_and_frames():
    tested = reader.run()
    same(tested, saved("return_reader"))
    for a in tested["single_clock"].values():
        assert a["coefficients"] == 737
        assert a["words"] == 36
    assert tested["next_name_only"]["coefficients"] == 1260
    raw = reader.read()
    ans = frames.run()
    same(ans, saved("return_frames"))
    assert ans["front_count"] == 125
    assert ans["volume_times_six_squared"] == "3321/128"
    assert ans["port_control"]["volume_times_six"] < 1e-12
    assert (
        abs(
            ans["port_control"]["distances"][1][3]
            - ans["port_control"]["distances"][0][1]
        )
        < 1e-12
    )
    for stations, rec in ans["alignment"].items():
        assert rec["maximum_error"] < 1e-12
        near = set(stations) in (set("AF"), set("EG"))
        assert abs(rec["ignoring_clock_shift"] - (0.25 if near else 0.5)) < 1e-12
    for a in END:
        f = ans["frames"][a]
        t = np.array(f["front_durations"])
        skew = (t - t.T) / 2
        for i, j, k in permutations(range(4), 3):
            assert abs(skew[i, j] + skew[j, k] + skew[k, i]) == 0.5
        for i, j in permutations(END, 2):
            assert (t + t.T)[END.index(i), END.index(j)] == raw["seven_clocks"][i + j][
                0
            ]
    for p, q, s in product(END, repeat=3):

        def transform(i, j):
            if i == j:
                return np.eye(3), np.zeros(3), np.zeros(4)
            g = ans["alignment"][i + j]
            return tuple(
                np.array(g[k])
                for k in ("matrix", "offset", "clock_shift_up_to_constant")
            )

        r, h, b = transform(p, q)
        u, k, c = transform(q, s)
        v, l, d = transform(p, s)
        assert abs(r @ u - v).max() < 1e-12 and abs(h @ u + k - l).max() < 1e-12
        assert np.ptp(b + c - d) == 0


def test_de_sitter_bearing_family():
    result = sky.run()
    same(result, saved("return_sky"))
    assert abs(result["flat_cosine"] - 0.82) < 1e-12
    assert result["polarization"]["max_spread_per_conditional_probability"] < 1e-12
    evidence = result["direct_transfer_test"]
    assert evidence["union_risk_including_name_test"] < 2e-13
    raw = reader.read()
    for path, bound in evidence["short_returns"].items():
        assert bound["count_lower"] > 0.0074 and bound["ideal_lower"] > 0.01268
        p = raw["by_clock"][path[0]]["probability"][path]
        mass = list(map(F, p))
        assert mass[3] == F(1, 32)
        assert float(2 * mass[3] - sum(mass)) >= bound["ideal_lower"]
        assert bound["total_upper"] < 2 * bound["visit_three_lower"]
        # Independent polynomials at the proposed first zeros. The
        # all-frequency statement uses the mass bound above.
        for check in result["hypotheses"]:
            w = check["predicted_spectrum"]["first_zero"][0]
            assert (
                abs(np.polyval(list(map(float, mass[::-1])), np.exp(1j * w))) > 0.01268
            )
    # Explicit four points and a separate Lorentzian rest projection.
    for check in result["hypotheses"]:
        assert check["max_frame_error"] < 1e-11
        k = check["inverse_radius_per_visit"]
        a, b = np.sinh(0.75 * k), np.cosh(0.75 * k)
        h = np.arccosh(np.cosh(2.5 * k) / b**2)
        x = np.array(
            [
                [b, -a, 0, 0],
                [b, a, 0, 0],
                [b * np.cosh(h), 0, -a, b * np.sinh(h)],
                [b * np.cosh(h), 0, a, b * np.sinh(h)],
            ]
        )
        assert np.linalg.matrix_rank(x) == 4
        u = x[2:] - np.cosh(2.5 * k) * x[0]
        cosine = -(u[0] @ sky.ETA @ u[1]) / np.sinh(2.5 * k) ** 2
        for q in check["angle_cosines"].values():
            assert abs(q - cosine) < 1e-12
        freq = check["predicted_spectrum"]["first_zero"]
        assert abs(freq[1] / freq[0] - 3 / 5) < 1e-13
        for d, w in zip((1.5 * k, 2.5 * k), freq, strict=True):
            assert np.sin(0.99 * w * d) > 0 > np.sin(1.01 * w * d)
