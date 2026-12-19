"""Independent per-home route checks and causal certificates on both sets of records."""

from fractions import Fraction
import json
import numpy as np
import pytest

from ...unison.candidate import appointments
from ...unison_weave.continuity import endpoints
from ...unison_loom import reader
from ...chime import sphere
from . import cones, records as rec, exterior


def saved(name):
    return json.loads((rec.HERE / (name + ".json")).read_bytes())


def local(info):
    """Reconstruct paths by joining local receive/send rows. No visit order between homes."""
    peers = np.asarray(info["partners"])
    slots, _ = endpoints(info)
    words = sphere._codes(info).reshape(len(peers), -1).astype(int)
    links = {}
    ends = set()
    steps = []
    for i, row in enumerate(words):
        last = None
        for k in np.flatnonzero((row // 27 != 1) | (row // 9 % 3 != 1)):
            t, h = divmod(int(k), 3)
            a, b, c = row[k] // 27, row[k] // 9 % 3, row[k] // 3 % 3
            if a != 1 and b != 1:
                last = None
            elif a != c:
                z = (t + 1, int(slots[i, h]))
                peer = int(peers[i, h])
                if c == 1:
                    if last is not None:
                        links[last] = z
                    steps.append((z, (i, peer, int(a - 1))))
                    last = None
                else:
                    last = z
                    ends.add(z)
    hop = dict(steps)
    assert len(hop) == len(steps) and ends == set(hop)
    prev = {v: k for k, v in links.items()}
    assert len(prev) == len(links)
    trips = []
    for a, b in links.items():
        chain = []
        seen = {hop[a][1]}
        while a and b and hop[a][0] == hop[b][1] and hop[a][0] not in seen:
            assert hop[a] == (hop[b][1], hop[b][0], hop[b][2])
            chain = [list(a + hop[a])] + chain + [list(b + hop[b])]
            seen.add(hop[a][0])
            a, b = prev.get(a), links.get(b)
        if chain:
            trips.append(chain)
    return sorted(trips), hop


def first_order(info):
    """Earliest legal layers instead of peeling the last appointments."""
    peers, pairs, idx, *_ = appointments(info)
    layers = sphere._layers(pairs, peers, False)
    reach = [{i} for i in range(len(peers))]
    for _, a, b, _, _ in layers:
        for i, j in zip(a, b):
            reach[i] = reach[j] = reach[i] | reach[j]
    return layers, {(i, j) for j, origins in enumerate(reach) for i in origins}


def materialize(layers, P, o, T):
    """Exact feasible placement of distinct positive-duration contacts."""
    for t in (1, T):
        opening = (o + (t - 1) * P) * (1 + len(layers))
        cur = opening.copy()
        for _, a, b, _, _ in layers:
            cur[a] = cur[b] = np.maximum(cur[a], cur[b]) + 1
        assert np.all(cur < opening + (1 + len(layers)) * P)


def integral_certificate(mesh, table, result, relation):
    a, b = mesh.pair.T
    Q = np.zeros((len(table), mesh.n), dtype=int)
    change = (table[:, :, 2] - table[:, :, 0]) ** 2
    for e, (i, j) in enumerate(zip(a, b)):
        Q[:, i] += change[:, e]
        Q[:, j] += change[:, e]
    cumulative = np.vstack((np.zeros(mesh.n, dtype=int), Q.cumsum(0)))
    steps = result["cycle"]
    count = len(steps)
    weight = 0
    for k, (i, j, t, value) in enumerate(steps):
        assert j == steps[(k + 1) % count][0] and (i, j) in relation
        assert value == cumulative[t - 1, i] - cumulative[t, j]
        weight += int(value)
    assert Fraction(count, weight) == Fraction(result["rational"])
    z = np.rint(count * np.array(result["offset"])).astype(int)
    for i, j in relation:
        assert (
            count * (cumulative[:-1, i] - cumulative[1:, j]).max()
            <= z[j] - z[i] + weight
        )


def test_native_receipts():
    archive = saved("records")["cases"]
    schedules = saved("cones")["results"]
    envelopes = saved("exterior")["results"]
    assert len(archive) == len(schedules) == len(envelopes) == 12
    for key, info, tape, signs, diff in rec.receipts():
        result = archive[key]
        assert diff == result["hand_differences"]
        mesh = reader.layout(info)
        rows = rec.words(info, mesh)
        assert np.array_equal(
            rows[:, :, 2],
            (rows[:, :, 0] + rows[:, :, 1] + (tape["lo"] > tape["hi"])) // 2,
        )
        trips, hops = local(info)
        assert trips == sorted(t["moves"] for t in result["trips"])
        assert len(hops) == result["moves"]
        # Use the upper home's orientation and opposite ring traversal for the meter.
        mask = np.zeros_like(tape["close"])
        for trip in trips:
            for t, e, i, j, q in trip:
                mask[t - 1, e] = q if i > j else -q
        measurement = tape["close"] - 0.5 * (tape["lo"] + tape["hi"])
        total = (measurement * mask).sum()
        variance = 6 * (mask * mask).sum()
        for sites, ids, rev in mesh.rings:
            alpha = (mask[:, ids] * np.where(rev, -1, 1)).sum(axis=2) * 2 / ids.shape[1]
            total += np.sum(
                alpha
                * (0.4 * tape["rate"][:, sites, 1] - 0.6 * tape["rate"][:, sites, 3])
            )
            variance += 1.56 * (alpha**2).sum()
        assert total == pytest.approx(result["meters"]["all"]["gain"]["dot"])
        assert variance == pytest.approx(result["meters"]["all"]["gain"]["variance"])
        layers, relation = first_order(info)
        assert relation == set(zip(*cones.paths(mesh)))
        integral_certificate(mesh, rows, schedules[key]["transfer"], relation)
        for label in ("forward", "reverse"):
            witness = envelopes[key][label]
            bound = exterior.verify(mesh, info["passes"], witness)
            assert 0 < bound["width"] < 1.0e-6
            off, P = np.array(witness["witness"], dtype=np.int64).reshape(2, -1)
            materialize(layers, P, off, info["passes"])
        if key == "L2-111093":
            assert hops[1, 199] == (298, 133, -1)
            assert hops[166, 199] == (133, 298, -1)
            assert max(map(len, trips)) == 14
            assert envelopes[key]["compactness_limit"] == "165/3527"


def test_wrong_clock_fails():
    case = saved("exterior")["results"]["L2-111093"]["forward"]
    _, info, *_ = next(r for r in rec.receipts() if r[0] == "L2-111093")
    mesh = reader.layout(info)
    x = case["witness"]
    x[mesh.n] *= 2
    with pytest.raises(ArithmeticError, match="strict schedule"):
        exterior.verify(mesh, 166, case)


def test_cumulative_constraints():
    # Solve the potential problem by enumerating all simple cycles on three homes.
    a, b = np.nonzero(np.ones((3, 3)))
    for w in (np.arange(9), np.array([-2, 7, 0, 0, -2, 6, 5, 0, -2])):
        r, _, _ = cones.certificate(3, a, b, w)
        assert r == max(
            w[0],
            w[4],
            w[8],
            (w[1] + w[3]) / 2,
            (w[2] + w[6]) / 2,
            (w[5] + w[7]) / 2,
            (w[1] + w[5] + w[6]) / 3,
            (w[2] + w[7] + w[3]) / 3,
        )


def test_replies():
    """Unpack each delivery afresh. Check inputs, orders, turns, held replies and seals."""
    from ...unison import observer, versions
    from . import bounds

    receipts = saved("replies")["results"]
    cases = saved("records")["cases"]
    deciding = saved("bounds")
    assert deciding == bounds.audit()
    assert set(receipts) == {
        f"{key}-{n}"
        for key, value in saved("flight")["results"].items()
        for n in value["tests"]["home"]["excluded"]
    }
    for name, trial in receipts.items():
        key, idx = name.rsplit("-", 1)
        trip = cases[key]["trips"][int(idx)]
        route, n = trip["moves"], trip["depth"]
        addresses = [route[k] for k in (0, n - 1, n, -1)]
        assert trial["settings"] == [addresses[k][:2] for k in (0, 2)]
        proof = deciding["tests"][name]
        a, b = addresses[0][2], addresses[2][2]
        assert (a, b) == (proof["start"], proof["turn"])
        assert proof["window"] == addresses[-1][0] - addresses[0][0] + 1
        outcomes = {}
        for flags, row in sorted(trial["arms"].items()):
            folder = (
                rec.HERE / "settlements" / name / flags
                if flags != "00"
                else rec.HERE.parent / "clock_replica" / "records" / key
            )
            assert {
                f: rec.booking.digest(folder / f) for f in rec.booking.FILES
            } == row["files"]
            log = json.loads((folder / "home.json").read_bytes())
            with (
                np.load(folder / "pass.npz") as t,
                np.load(folder / "versions.npz") as v,
            ):
                tape, book = dict(t), dict(v)
            versions.audit(log, tape, book)
            assert [s["receiver"] for s in row["receipts"]] == [0, 319, a, b]
            for seal in row["receipts"]:
                info, y, h, got = observer.delivered(
                    log, tape, book, seal["receiver"], corner_bundle=True
                )
                assert got == seal and "seed" not in info
                assert info["passes"] == row["writes"]
                assert (
                    info["stop_flags"][:-1] == [3] * row["writes"]
                    and info["stop_flags"][-1] != 3
                )
                mesh = reader.layout(info)
                words = rec.words(info, mesh)
                # Read the other endpoint by edge number and reverse to station order.
                station = []
                for (k, e, i, j, q), home in zip(addresses, [a, b, b, a]):
                    assert sorted((i, j)) == mesh.pair[e].tolist()
                    v = words[k - 1, e]
                    station.append(
                        (v if home == min(i, j) else v[[1, 0, 3, 2]]).tolist()
                    )
                assert station == row["words"]
            outcomes[flags] = [station[1][1], station[-1][1]]
            # Independent audit of the Gaussian inputs. No private draws enter the reader.
            rng = np.random.default_rng(int(key.split("-")[1]))
            stock = np.array([0, 1, 1, 1, 1, 1, 2])[rng.integers(7, size=320)]
            assert (
                stock.tolist() == info["initial_loads"]
                and rng.permutation(320).tolist() == info["ballots"]
            )
            for k in range(1, info["passes"] + 1):
                lo, hi = rng.normal(size=(2, 480))
                diff = np.sqrt(6.0) * (lo - hi)
                for bit, (when, e) in zip(flags, trial["settings"]):
                    if bit == "1" and k == when:
                        diff[e] *= -1
                np.testing.assert_allclose(
                    y["lo"][k - 1] - y["hi"][k - 1], diff, rtol=0, atol=1e-10
                )
                rng.normal(size=(162, 4))
                rng.normal(size=480)
        tag = 1 + route[0][4]
        assert outcomes["00"] == [tag, tag] and outcomes["01"] == [tag, 1]
        assert outcomes["10"][0] == 1 and outcomes["10"] == outcomes["11"]
        assert (outcomes["10"][1] == tag) == (a == 76)


def test_actual_waits_and_flights():
    from . import flight

    records = saved("records")["cases"]
    limits = saved("flight")["results"]
    for key, info, tape, _, _ in rec.receipts():
        code = sphere._codes(info).reshape(320, -1).astype(int)
        trips = records[key]["trips"]
        for trip in trips:
            held = 0
            for (k, _, a, b, q), (later, _, u, v, _) in zip(
                trip["moves"], trip["moves"][1:]
            ):
                assert b == u
                start = 3 * (k - 1) + info["partners"][b].index(a)
                end = 3 * (later - 1) + info["partners"][b].index(v)
                # Check every intervening holding, including each missed chance to send to v.
                for p in range(start + 1, end):
                    c = code[b, p]
                    assert (c // 27, c // 9 % 3, c // 3 % 3, c % 3) == (
                        1 + q,
                        1,
                        1 + q,
                        1,
                    )
                    held += int(info["partners"][b][p % 3] == v)
            assert held == trip["extra"]
        actual = flight.read(info, trips)
        assert actual["speed"] == pytest.approx(limits[key]["speed"])
        for label, row in actual["tests"].items():
            assert row["excluded"] == limits[key]["tests"][label]["excluded"]
            assert row["double"] == limits[key]["tests"][label]["double"]
            assert row["maximum"] == pytest.approx(
                limits[key]["tests"][label]["maximum"]
            )


def test_shared_placements():
    """Use early visit layers, direct local records and path accumulation from each cycle source."""
    from . import placement

    saved_rows = saved("placement")["results"]
    assert len(saved_rows) == 24
    for name, folder, trial in placement.settlements():
        mesh, active, chord, arc, data = placement.inspect(folder, trial)
        item = saved_rows[name]
        for k, v in data.items():
            assert v == item[k]
        assert sum(item["histogram"].values()) == 320
        info, _, _, _ = rec.booking.receive(folder)
        layers, _ = first_order(info)
        order = np.asarray(appointments(info)[2])
        moves = np.zeros_like(active)
        _, hops = local(info)
        for t, e in hops:
            moves[t - 1, e] = True
        np.testing.assert_array_equal(active, moves)

        def sweep(cost, init, delay):
            y = np.broadcast_to(init, (len(cost), mesh.n)).copy()
            for edges, a, b, *_ in layers:
                y[:, a] = y[:, b] = (
                    np.maximum(y[:, a], y[:, b]) + cost[:, order[edges]] + delay
                )
            return y

        slack = (
            1
            - sweep(
                arc[None, :] * (0.02 / (0.12023 * 0.95)), np.zeros(mesh.n), 0.001
            ).max()
        )
        assert slack > 0.5 and slack == pytest.approx(item["common_slack"])
        for geom, distance in (("ball", chord), ("surface", arc)):
            for label, cost in (
                ("swaps", moves * distance),
                ("all", distance[None, :]),
            ):
                row = item[geom][label]
                z = np.array(row["epochs"])
                rate = row["minimum_speed"]
                assert (sweep(cost, z, 0) - z).max() <= rate + 1.0e-10
                cycle = row["cycle"]
                for k, (a, b, t, w) in enumerate(cycle):
                    assert b == cycle[(k + 1) % len(cycle)][0]
                    start = np.full(mesh.n, -np.inf)
                    start[a] = 0.0
                    assert sweep(cost[t - 1 : t], start, 0)[0, b] == pytest.approx(w)
                assert np.mean([w for a, b, t, w in cycle]) == pytest.approx(rate)


def test_one_draw():
    """The altered input can be localized to one opening in each decision."""
    from statistics import NormalDist
    from . import placement

    name = "L2-110093-239"
    source = saved("replies")["results"][name]["arms"]
    trial = saved("lower")["results"][name]
    assert trial["settings"] == [[28, 466], [31, 365]]
    tapes = {}
    for flags, row in sorted(trial["arms"].items()):
        folder = (
            rec.HERE / "lower" / name / flags
            if flags != "00"
            else rec.HERE.parent / "clock_replica" / "records" / "L2-110093"
        )
        assert row["files"]["home.json"] == source[flags]["files"]["home.json"]
        assert row["words"] == source[flags]["words"]
        mesh, active, chord, arc, data = placement.inspect(folder, row)
        assert sum(data["histogram"].values()) == 320
        assert (
            data["swaps"]
            == saved("placement")["results"].get(
                name + "-" + flags, saved("placement")["results"]["L2-110093"]
            )["swaps"]
        )
        info, y, h, seals = rec.booking.receive(folder)
        assert seals == row["receipts"][:2]
        assert row["writes"] == len(y["lo"])
        words = rec.words(info, mesh)
        local = []
        for t, e, i in [(28, 466, 238), (30, 365, 228), (31, 365, 228), (34, 466, 238)]:
            assert i == mesh.pair[e, 0]
            local.append(words[t - 1, e].tolist())
        assert local == row["words"]
        tapes[flags] = y
    # Reproduce the single change independently of the generator wrapper.
    normal = NormalDist()
    rng = np.random.default_rng(110093)
    rng.integers(7, size=320)
    rng.permutation(320)
    for t in range(1, 32):
        x = rng.normal(size=(2, 480))
        rng.normal(size=(162, 4))
        rng.normal(size=480)
        if t not in (28, 31):
            continue
        e = 466 if t == 28 else 365
        p = normal.cdf(x[0, e])
        replacement = normal.inv_cdf(p - 0.5 if p > 0.5 else p + 0.5)
        delta = np.sqrt(6) * (replacement - x[0, e])
        for old, new in (
            [("00", "10"), ("01", "11")] if t == 28 else [("00", "01"), ("10", "11")]
        ):
            a, b = tapes[old], tapes[new]
            for k in a:
                np.testing.assert_array_equal(a[k][: t - 1], b[k][: t - 1])
            np.testing.assert_array_equal(a["hi"][t - 1], b["hi"][t - 1])
            change = b["lo"][t - 1] - a["lo"][t - 1]
            assert np.flatnonzero(change).tolist() == [e]
            assert change[e] == pytest.approx(delta, abs=1.0e-12)


def test_held_opening_memory():
    """Post-selection check of the only changed hand sign in the two-input arm."""
    from .. import clock, two_turns

    rows = []
    for archive in ("settlements", "lower"):
        info, y, h, _ = rec.booking.receive(rec.HERE / archive / "L2-110093-239" / "11")
        mask = h[:52] != 0
        delta = (y["lo"] - y["hi"])[:52]
        d = clock.design(info, delta, mask.astype(int))
        origin, tags = rec.clock_trial.routes(info, reader.layout(info), d, mask)
        entry = (d["receiver"] == 228) & (d["write"] == 52)
        assert origin[entry].tolist() == [231] and d["age"][entry].tolist() == [45]
        assert tags[entry, 2].tolist() == [1]
        p = two_turns.nominal(d[entry], True).item()
        rows.append((y, h, p))
    (a, x, p), (b, y, q) = rows
    for channel in ("rate", "close"):
        np.testing.assert_array_equal(a[channel], b[channel])
    assert np.argwhere(x != y).tolist() == [[51, 228]]
    assert (x[51, 228], y[51, 228]) == (1, -1)
    assert (p, q) == pytest.approx((0.47237536, 0.05537463), abs=1.0e-6)
