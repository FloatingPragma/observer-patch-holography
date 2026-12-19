"""Independent local contact DAG and scalar work calibration on both deliveries."""

from graphlib import TopologicalSorter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.stats import norm

from ...chime import sphere
from ...unison_loom import balance
from .. import records
from ..cycles import prices
from . import read

HERE = Path(__file__).parent
PIN = "ec08e1b2ba8487c93e9ccdb7f35ffba6c23884cac568479af1152e1b52a91157"


def origins():
    out = {}
    seed = 910000
    while len(out) < 32:
        seed += 1
        draws = np.random.default_rng(seed).integers(7, size=80)
        if 0 < np.count_nonzero(draws == 0) == np.count_nonzero(draws == 6):
            out[f"shuttle/L1-{seed}/quiet"] = np.where(draws == 0, 0, 1 + (draws == 6))
    return out


def audit_contacts(info, tape, D):
    T = info["passes"]
    words = sphere._codes(info).reshape(80, T, 3).transpose(1, 0, 2).astype(int)
    low, high = D.argmax(0), D.argmin(0)
    address = np.full((80, 80), -1, int)
    address[low, high] = address[high, low] = np.arange(120)
    labels = address[np.arange(80)[:, None], tape["lab"]]
    assert np.all(labels >= 0)
    # Reconstruct signed transfer from higher endpoint, check at the other.
    delta = words // 3 % 3 - words // 27
    currents = np.zeros((T, 120), int)
    start, end = [], []
    for t, order in enumerate(labels):
        src = order[:, :-1].ravel().tolist()
        dst = order[:, 1:].ravel().tolist()
        graph = TopologicalSorter()
        for a, b in zip(src, dst, strict=True):
            graph.add(b, a)
        assert len(list(graph.static_order())) == 120
        minimal = set(src) - set(dst)
        maximal = set(dst) - set(src)
        assert minimal and maximal
        ids = np.arange(80)[:, None] > tape["lab"][t]
        currents[t, order[ids]] = -delta[t, ids]
        np.testing.assert_array_equal(currents[t, order[~ids]], delta[t, ~ids])
        moving = set(np.flatnonzero(currents[t]))
        start.append(moving.isdisjoint(minimal))
        end.append(moving.isdisjoint(maximal))
    cuts = [k for k in range(1, T) if end[k - 1] and start[k]]
    load = words[:, :, -1] // 3 % 3
    pairs = (load == 0).sum(1)
    np.testing.assert_array_equal(pairs, (load == 2).sum(1))
    assert np.all(np.diff(pairs) <= 0)
    options = []
    for i, j in combinations(cuts, 2):
        n = np.count_nonzero(currents[i:j])
        if n and pairs[i - 1] == pairs[j - 1] > 0:
            options.append((-n, i, j, pairs[i - 1]))
    return currents, cuts, sorted(options), load


def audit_prices(info, tape, D, f, i, j):
    # Scalar dual estimation of this interval's price. Every loop from the opening
    # and all independent absolute measurements can contribute to the fit.
    cycles = balance.loops(info, D)
    B = csr_matrix(2 * cycles / abs(cycles).sum(0))
    y = np.vstack([(tape["lo"][1:] + tape["hi"][1:]) / 2, tape["close"][-1]])
    z = tape["rate"] @ np.array([0, 0.4, 0, -0.6])
    selected = np.zeros_like(f)
    selected[i:j] = f[i:j]
    lag = np.roll(selected, -1, axis=0)
    assert not lag[-1].any()
    for price, w, fixed in (
        ("first", lag / 6, np.count_nonzero(selected) / 12),
        ("mid", (selected + lag) / 12, 0),
    ):

        def scalar(eta):
            weights = w - eta
            weights[:-1] += eta[1:]
            corner = -(B.T @ eta.T).T
            value = fixed + np.sum(weights * y) + np.sum(corner * z) + np.sum(eta * f)
            variance = 3 * np.sum(weights**2) + 39 / 25 * np.sum(corner**2)
            return value, variance

        opening = scalar(np.zeros_like(w))
        loop = scalar(np.cumsum(w[::-1], axis=0)[::-1])
        joint = scalar(prices.calibrate(B, w))
        assert joint[1] <= min(opening[1], loop[1]) + 1e-10
        difference = (opening[0] - loop[0], opening[1] + loop[1])
        yield (
            price,
            dict(opening=opening, loop=loop, joint=joint, difference=difference),
        )


def test_selection_and_work():
    folder = HERE / "sample"
    result = json.loads((HERE / "result.json").read_bytes())
    assert (
        sha256((folder / "manifest.json").read_bytes()).hexdigest()
        == PIN
        == result["manifest"]
    )
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == result["plan"]
    starts = origins()
    assert starts.keys() == result["cases"].keys()
    pooled = result["pooled"]
    threshold = pooled["individual_threshold"]
    np.testing.assert_allclose(norm.sf(threshold), 0.01 / 64)
    measurements = {}
    gradients = []
    decisions = {}
    transfers = population = 0
    for key, info, tape in records.cases(folder):
        np.testing.assert_array_equal(starts[key], info["initial_loads"])
        case = result["cases"][key]
        D = balance.design(info)[0]
        f, cuts, options, load = audit_contacts(info, tape, D)
        # Erase every meter after delivery, preserving only the appointments.
        # This selection control has no standing as a new history.
        erased = {k: np.zeros_like(v) for k, v in tape.items()}
        erased["lab"] = tape["lab"]
        blind = read.select(info, erased)
        assert (
            case["cuts"] == cuts == blind["cuts"]
            and case["options"] == len(options) == blind["options"]
            and case["writes"] == len(f)
        )
        row = case["selected"]
        if not options:
            assert row is None and blind["selected"] is None
            continue
        n, i, j, pairs = options[0]
        assert (row["i"], row["j"], row["moves"], row["pairs"]) == (i, j, -n, pairs)
        assert (blind["selected"]["i"], blind["selected"]["j"]) == (i, j)
        assert blind["selected"]["mid"]["opening"]["value"] == 0
        assert row["mid"]["opening"]["value"] != 0
        transfers -= n
        population += pairs
        # The interval covers every transfer, so gradient work telescopes.
        q = load[[i - 1, j - 1]] - np.array(info["initial_loads"])
        gradient = np.linalg.lstsq(D, q.T, rcond=None)[0]
        g = np.diff(np.sum(gradient**2, axis=0))[0] / 12
        np.testing.assert_allclose(row["gauss"], g, atol=1e-11)
        gradients.append(g)
        bounds = []
        for name, methods in audit_prices(info, tape, D, f, i, j):
            for meter, (value, var) in methods.items():
                col = row[name][meter]
                np.testing.assert_allclose(
                    [col["value"], col["se"]],
                    [value, np.sqrt(var)],
                    rtol=1e-9,
                    atol=1e-10,
                )
                measurements.setdefault((name, meter), []).append((value, var))
            value, var = methods["joint"]
            bounds.append(value - threshold * np.sqrt(var))
        decisions[key] = min(bounds)
    assert decisions.keys() == pooled["individual"].keys()
    for key, value in decisions.items():
        np.testing.assert_allclose(value, pooled["individual"][key], atol=1e-10)
    assert len(gradients) == pooled["eligible"]
    assert transfers == pooled["transfers"] and population == pooled["pairs"]
    np.testing.assert_allclose(np.mean(gradients), pooled["gauss"])
    for (name, meter), terms in measurements.items():
        value, var = np.sum(terms, axis=0)
        mean, se = value / len(terms), np.sqrt(var) / len(terms)
        col = pooled[name][meter]
        np.testing.assert_allclose([col["value"], col["se"]], [mean, se])
        if meter == "joint":
            np.testing.assert_allclose(pooled["lower"][name], mean - 5 * se)
    np.testing.assert_allclose(
        pooled["net"], min(pooled["lower"].values()) - np.mean(gradients)
    )
