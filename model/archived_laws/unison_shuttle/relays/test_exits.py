"""Offline outlet checks from the delivered contrasts and charge tables."""

from collections import defaultdict
from hashlib import sha256
from itertools import combinations
import json
from math import exp, fsum, log, log1p, sqrt
from pathlib import Path
from statistics import NormalDist

import numpy as np
import pytest
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import factorized

from . import exit, odds

HERE = Path(__file__).parent
TRIPS = HERE.parent / "journeys"
SEEDS = ("717002", "818010", "919006", "1020040", "1130007")
BOOK = json.loads((HERE / "exits.json").read_bytes())
ODDS = json.loads((HERE / "odds.json").read_bytes())


def log_average(values):
    high = max(values)
    return high + log(fsum(exp(x - high) for x in values) / len(values))


def cutoff(n):
    return NormalDist().inv_cdf(1 - 0.005 / n)


def test_pins():
    assert BOOK["plan"] == sha256((HERE / "EXIT_PLAN.md").read_bytes()).hexdigest()
    assert BOOK["normal_cutoff"] == pytest.approx(cutoff(160), abs=1e-11)
    assert BOOK["log_cutoff"] == pytest.approx(log(16000), abs=1e-13)
    assert ODDS["plan"] == sha256((HERE / "ODDS_PLAN.md").read_bytes()).hexdigest()
    assert ODDS["exits"] == sha256((HERE / "exits.json").read_bytes()).hexdigest()
    assert ODDS["strengths"] == [0.5**i for i in range(8)]
    for n, limits in zip((40, 200), ODDS["cutoffs"], strict=True):
        assert limits["normal"] == pytest.approx(cutoff(n), abs=1e-11)
        assert limits["log_e"] == pytest.approx(log(100 * n), abs=1e-13)
    assert set(BOOK["histories"]) == set(ODDS["histories"]) == set(SEEDS)


@pytest.fixture(scope="module")
def geometry():
    faces = np.load(HERE / "faces.npy", allow_pickle=False)
    shared = defaultdict(list)
    for i, tri in enumerate(faces.tolist()):
        for key in combinations(sorted(tri), 2):
            shared[key].append(i)
    sides = [shared[k] for k in sorted(shared)]
    sites = [{} for _ in faces]
    for e, (a, b) in enumerate(sides):
        sites[a][e] = b
        sites[b][e] = a
    nearby = []
    for i, local in enumerate(sites):
        assert len(local) == 3
        two = set(local.values())
        for j in local.values():
            two.update(sites[j].values())
        two.remove(i)
        nearby.append(sorted(two))
    a, b = np.asarray(sides).T
    graph = csr_matrix((np.ones(len(a)), (a, b)), shape=(len(faces),) * 2)
    L = 3 * csr_matrix(np.eye(len(faces))) - graph - graph.T
    return sites, np.asarray(nearby), factorized(L[1:, 1:].tocsc())


def check_charge(seed, d, geometry):
    sites, near, solve = geometry
    run = json.loads((TRIPS / "survey.json").read_bytes())["histories"][seed]
    assert BOOK["histories"][seed]["manifest"] == run["manifest"]
    with np.load(TRIPS / f"{seed}.npz", allow_pickle=False) as table:
        q = table["charge"]
    assert sha256(q.tobytes()).hexdigest() == run["charge"]
    t, i = d["t"] - 1, d["i"]
    assert min(t) >= 1 and max(t) < len(q) - 1
    assert np.array_equal(d["q"], q[t, i]) and np.all(abs(d["q"]) == 1)
    assert not q[t[:, None], near[i]].any()
    assert np.all(d["a"] < d["b"])
    assert len(set(zip(t, i))) == len(t)
    for key in ("a", "b"):
        assert all(e in sites[j] for e, j in zip(d[key], i, strict=True))
    assert len(set(zip(np.tile(t, 2), np.r_[d["a"], d["b"]]))) == 2 * len(t)
    # Anchor the absolute gradient with the opening loads from both copies.
    pins = json.loads((HERE / "initial.json").read_bytes())
    assert pins["receivers"] == [0, 1279]
    assert pins["exits"] == sha256((HERE / "exits.json").read_bytes()).hexdigest()
    opening = pins["histories"][seed]
    assert opening["manifest"] == run["manifest"]
    with np.load(HERE / "initial.npz", allow_pickle=False) as saved:
        initial = saved[seed]
    assert sha256(initial.tobytes()).hexdigest() == opening["loads"]
    assert initial.shape == (len(sites),) and initial.sum() == len(sites)
    assert opening["selected"] == len(t)
    assert opening["positive_pair"] == np.count_nonzero(d["winner"])
    assert opening["positive_pair"] + opening["positive_third"] == opening["positive"]
    assert opening["positive_ties"] == 0 and opening["minimum_margin"] > 0
    phi0 = np.r_[0.0, solve(initial[1:].astype(float) - 1)]
    offsets = {}
    phi = {}
    for k, (j, u, v, w) in enumerate(zip(i, t, d["a"], d["b"], strict=True)):
        if u not in phi:
            phi[u] = np.r_[0.0, solve(q[u, 1:].astype(float))]
        raw = phi[u][sites[j][w]] - phi[u][sites[j][v]]
        offset = raw - d["q"][k] * d["gradient"][k]
        assert abs(offset - (phi0[sites[j][w]] - phi0[sites[j][v]])) < 1e-9
        assert abs(offset - offsets.setdefault((j, v, w), offset)) < 1e-9
    assert len(offsets) < len(t)
    assert min(abs(d["gradient"])) > 1e-4


def check_sources(seed, d, sites):
    # Every positive first contact is also a recorded fresh odd source.
    pin = json.loads((HERE / "receipts.json").read_bytes())["histories"][seed]
    assert pin["manifest"] == BOOK["histories"][seed]["manifest"]
    with np.load(HERE / f"{seed}.npz", allow_pickle=False) as arc:
        data = dict(arc)
    fields = "t src e delta s d f Y Ynext close".split()
    assert (
        sha256(b"".join(data[k].tobytes() for k in fields)).hexdigest() == pin["digest"]
    )
    index = {
        (t, e): r
        for r, (t, e) in enumerate(zip(data["t"].tolist(), data["e"].tolist()))
    }
    assert len(index) == pin["targets"]
    contrasts = defaultdict(int)
    for k, (t, i, a, b) in enumerate(zip(d["t"], d["i"], d["a"], d["b"], strict=True)):
        qa, qb = [int(d["q"][k]) * (1 if i < sites[i][e] else -1) for e in (a, b)]
        for e, s in ((a, qa), (b, qb)):
            if (t, e) in index:
                assert data["f"][index[t, e]] * s == d["f"][k]
        for h, key, raw in (
            (0, "y", "Y"),
            (0, "close", "close"),
            (-1, "past", "close"),
            (1, "next", "Y"),
        ):
            if (t + h, a) in index and (t + h, b) in index:
                observed = data[raw]
                value = qa * observed[index[t + h, a]] - qb * observed[index[t + h, b]]
                assert value == pytest.approx(d[key][k], abs=1e-12)
                contrasts[key] += 1
        m = d["winner"][k]
        if not m:
            assert not d["actual"][k]
            continue
        assert abs(m) == 1 and m * d["close"][k] > 0
        e, sign = (a, qa) if m > 0 else (b, qb)
        r = index[t + 1, e]
        assert data["src"][r] == e and data["delta"][r] == 1
        moves = data["s"][r] == -sign
        assert data["f"][r] == (-sign if moves else 0)
        assert d["actual"][k] == (m if moves else 0)
    assert set(contrasts) == {"y", "past", "close", "next"}


def check_scores(d, scores):
    average = (d["past"] + d["y"]) / 2
    for name, x in (
        ("average", average),
        ("incoming", d["y"]),
        ("kick", d["kick"]),
        ("combined", average + d["kick"]),
    ):
        for panel, row in scores[name].items():
            use = [
                (k, 1 if v > 0 else -1)
                for k, v in enumerate(x)
                if v
                and (
                    panel == "all"
                    or (d["gradient"][k] if v > 0 else -d["gradient"][k]) < -1e-8
                )
            ]
            assert row["n"] == len(use)
            for outcome, key in (("order", "winner"), ("motion", "actual")):
                trial = [s * d[key][k] for k, s in use]
                hit, miss = trial.count(1), trial.count(-1)
                actual = row[outcome]
                assert (hit, miss) == (actual["hit"], actual["miss"])
                for side, sign in (("log_e", 1), ("reverse", -1)):
                    if sign < 0 and panel != "all":
                        assert actual[side] is None
                        continue
                    logs = [
                        hit * log(1 + sign / 2**j) + miss * log(1 - sign / 2**j)
                        for j in range(1, 11)
                    ]
                    assert actual[side] == pytest.approx(log_average(logs), abs=1e-11)
            odd = [
                s * d["next"][k]
                for k, s in use
                if d["actual"][k] and (d["t"][k] + 1) % 2
            ]
            assert row["meters"] == len(odd)
            if odd:
                assert row["meter_z"] == pytest.approx(
                    fsum(odd) / sqrt(6 * len(odd)), abs=1e-12
                )
            else:
                assert row["meter_z"] is None


def check_odds(d, saved):
    for label, key in (("motion", "actual"), ("order", "winner")):
        row = saved[label]
        active = np.flatnonzero(d[key])
        # The signed contrast already orients the absolute margin for every hit.
        w = d["close"][active] / 3
        g = d["gradient"][active]
        y = d["next"][active]
        avg = (d["past"][active] + d["y"][active]) / 2
        for predictor, x in (("average", avg), ("combined", avg + d["kick"][active])):
            logs = []
            for j in range(8):
                alt = ((2**j - 1) * g + x) / 2**j
                logs.append(
                    fsum(
                        log1p(exp(-u)) - log1p(exp(-v))
                        for u, v in zip(w * g, w * alt, strict=True)
                    )
                )
            assert row[predictor]["ratios"] == pytest.approx(logs, abs=1e-10)
            assert row[predictor]["log_e"] == pytest.approx(
                log_average(logs), abs=1e-10
            )
        for panel, keep in (("all", w != 0), ("opposed", w * g < 0)):
            result = row[panel]
            total = fsum((w * (y - g))[keep])
            se = sqrt(fsum(6 * w[keep] ** 2))
            assert result["n"] == int(keep.sum())
            assert result["sum"] == pytest.approx(total, abs=1e-10)
            assert result["gradient"] == pytest.approx(fsum((w * g)[keep]), abs=1e-10)
            assert result["tilt"] == pytest.approx(fsum((w * y)[keep]), abs=1e-10)
            assert result["se"] == pytest.approx(se, abs=1e-10)
            assert result["z"] == pytest.approx(total / se, abs=1e-11)


@pytest.mark.parametrize("seed", SEEDS)
def test_outlets(seed, geometry):
    with np.load(HERE / f"{seed}-exit.npz", allow_pickle=False) as archive:
        d = dict(archive)
    pin = BOOK["histories"][seed]
    h = sha256()
    for j, key in enumerate(
        "t i q a b f J actual winner y past kick gradient next close".split()
    ):
        h.update(d[key].astype("<i4" if j < 9 else "<f8").tobytes())
    assert h.hexdigest() == pin["digest"]
    assert exit.score(d) == pin["scores"]
    check_charge(seed, d, geometry)
    check_sources(seed, d, geometry[0])
    check_scores(d, pin["scores"])
    check_odds(d, ODDS["histories"][seed])


def test_neutral_and_parity_control():
    # Synthetic controls include a tie, equality at the strict gradient
    # threshold, odd steering labels, and a positive rank without a move.
    d = dict(
        t=np.arange(2, 8),
        actual=np.array([1, 1, -1, 0, 1, 0]),
        winner=np.array([1, 1, -1, 1, 1, 0]),
        gradient=np.array([-1.0, -1, -1e-8, -1, -1, -1]),
        y=np.array([0.0, 1, 1, 1, 1, 1]),
        past=np.zeros(6),
        kick=np.zeros(6),
        next=np.array([200.0, 500, 1, 300, 4, -300]),
    )
    scores = exit.score(d)
    check_scores(d, scores)
    assert scores["kick"]["all"]["n"] == 0
    row = scores["incoming"]["all"]
    assert (
        row["n"] == 5
        and row["meters"] == 2
        and row["meter_z"] == pytest.approx(5 / sqrt(12))
    )
    assert scores["incoming"]["against"]["n"] == 4
    assert row["motion"]["hit"] == 2 and row["order"]["hit"] == 3


def test_odds_reader():
    assert odds.run() == ODDS
