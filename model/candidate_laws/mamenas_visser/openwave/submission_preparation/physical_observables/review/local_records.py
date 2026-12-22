"""Independent reductions of calorimeters, boundary channels and calibrated local words."""

import gzip
import itertools
import json
import math

import numpy as np
from scipy import sparse
from scipy.special import xlogy
from scipy.stats import beta


def read(p):
    raw = p.read_bytes()
    return json.loads(gzip.decompress(raw) if p.suffix == ".gz" else raw)


def entropy(raw):
    p = np.array(raw, dtype=float)
    p /= p.sum()
    return float(-xlogy(p, p).sum())


def info(table):
    t = np.asarray(table)
    return entropy(t.sum(0)) + entropy(t.sum(1)) - entropy(t.ravel())


def tagged(root):
    d = read(root / "instrument.json")
    raw = read(root / "records.json")
    n, nr = raw["cohort_trials"], raw["range_trials"]
    edges = np.array(d["edges"])
    graph = sparse.coo_matrix((np.ones(len(edges)), edges.T), shape=(d["nodes"],) * 2)
    dist = sparse.csgraph.shortest_path(graph, directed=False, unweighted=True)
    assert np.all(np.diag(dist) == 0)
    route = d["route"]
    assert np.array_equal(dist[0, route], np.arange(len(route)))
    ret = {}
    # Derive local density from a retained symmetric/antisymmetric branch for each
    # sharp input. The two distinct orders give the same one-port mixed diagonal.
    pure = np.eye(3)
    words = [(0, 1), (0, 2), (1, 1), (1, 2)]
    purities = []
    for i, j in words:
        for phase in [1, -1]:
            pair = np.outer(pure[i], pure[j]) + phase * np.outer(pure[j], pure[i])
            if not np.any(pair):
                continue
            rho = pair @ pair.T / np.sum(pair**2)
            u = float(np.trace(rho @ rho))
            assert u == (1 if i == j else 0.5)
        purities.append(u)
    ret["mobile_purity_by_input"] = purities
    w0 = np.array([4, 2, 2, 1]) / 9 - np.array([1, -1, -1, 1]) / 24
    w1 = np.array([4, 2, 2, 1]) / 9 + np.array([1, -1, -1, 1]) / 24
    for weight in (w0, w1):
        marginal = sum(w * (pure[i] + pure[j]) / 2 for w, (i, j) in zip(weight, words))
        assert abs(np.dot(marginal, marginal) - 7 / 18) < 1e-15
    for station in raw["stations"]:
        arms = [station["arms"][a] for a in ["low", "high"]]
        source = [a["first_sign"][1] for a in arms]
        far = [sum(x[2][2] for x in a["mobile_purity"]["source"]) for a in arms]
        lost = [sum(x[2][0] for x in a["mobile_purity"]["source"]) for a in arms]
        assert all(
            np.sum(x[2]) == x[1] for a in arms for x in a["mobile_purity"]["source"]
        )
        charges = [
            f * (y - x) * d["gibbs_price"] / n
            for f, (x, y) in zip([2, 4], [source, far])
        ]
        heat = {}
        for mode in arms[0]["terminal"]:
            vals = []
            for setting in ["12/0", "12/12"]:
                sink = []
                total = []
                for a in arms:
                    bins = np.array(a["terminal"][mode][setting])
                    assert bins.sum() == n
                    cube = bins[1:].reshape(2, 4, 4)
                    assert cube[:, 1:, 1:].sum() == 0
                    assert cube[:, 3, :].sum() + cube[:, :, 3].sum() == 0
                    sink.append(np.dot(cube.sum((0, 1)), np.arange(4)) * 12 / n)
                    host = np.dot(cube.sum((0, 2)), np.arange(4)) * 12 / n
                    total.append(host + sink[-1])
                dif = float(sink[1] - sink[0])
                vals.append(
                    dict(
                        sink=dif,
                        from_sink_host=2 * dif,
                        direct_host_totals=float(total[1] - total[0]),
                    )
                )
            heat[mode] = vals
        assert all(v["from_sink_host"] < 0 for v in heat["source"])
        assert all(abs(v["from_sink_host"]) < 0.00055 for v in heat["cross_only"])

        # A different tail method from the producer: simultaneous Clopper-Pearson
        # readout intervals for both directions, including separate one-link controls.
        def interval(k):
            tail = 0.01 / (2 * 65536)
            return [beta.ppf(tail, k, nr - k + 1), beta.isf(tail, k + 1, nr - k)]

        cal = [interval(k) for k in station["calibration"]]

        def span(counts):
            ratios = [
                math.log(x) / math.log(y)
                for k, c in zip(counts, cal)
                for x in interval(k)
                for y in c
            ]
            return [min(ratios), max(ratios)]

        lengths = {
            tuple(x["pair"]): span([x["forward"], x["reverse"]])
            for x in station["ranges"]
        }
        hub, *leaves = d["fork"]

        def length(a, b):
            return lengths[tuple(sorted((a, b)))]

        fork_low = sum(
            length(a, b)[0] ** 2 for a, b in itertools.combinations(leaves, 2)
        ) - 3 * sum(length(a, hub)[1] ** 2 for a in leaves)
        travel = {t: span(v[1:3]) for t, v in station["same_tagged_stops"].items()}
        ret[str(station["seed"])] = dict(
            source_minus=source,
            far_minus=far,
            timeouts=lost,
            source_and_far_nats=charges,
            heat=heat,
            pulse_distances=travel,
            fork_minimum=fork_low,
        )
    return ret


def boundary(root):
    d = read(root / "stationary.json")
    panels = {}
    length = 864 / 595
    for p in d["panels"]:
        r = p["r"]
        v = p["exterior"]["paired_core"]
        s = (v[0] + v[3]) / sum(v)
        area = 5 * math.sqrt(3) * length**2
        volume = 5 * (3 + math.sqrt(5)) * length**3 / 12
        counts = np.asarray(p["clock"]["words"])
        assert (counts.sum(axis=1) == p["clock"]["n"]).all()
        kind = np.arange(8)
        active = (kind % 2 == 1) & (kind != 7)
        ranges = np.array(p["clock"]["ticks"]) / counts[:, active].sum(axis=1)
        assert np.max(abs(ranges - length)) < 0.001
        panels[r] = dict(
            measured=math.log(2) + entropy([s, 1 - s]),
            exact=math.log(2) + entropy([r, 1 - r]),
            relay_agreements=sum(p["illuminated"]["decoded"][::3]),
            exterior_hist=p["exterior"]["observed"],
            largest_edge_departure=np.max(abs(ranges - length)),
        )
    t = read(root / "paired.json")
    relay = {p["r"]: [info(p["table"]), info(p["shuffled"])] for p in t["panels"]}
    a = read(root / "adaptive.json")
    exposed = [
        i for i, edge in enumerate(a["edges"]) if any(j in {0, 8, 10} for j in edge)
    ]
    ce = np.array(a["event_censuses"])
    assert (
        np.array_equal(ce[0][:, exposed], ce[1][:, exposed])
        and a["shell_sha256"][0] == a["shell_sha256"][1]
    )
    assert a["private_sha256"][0] != a["private_sha256"][1]
    # With r-dependent Hermitian difference proportional to ZiZj, tracing either
    # concealed port kills it. A paired sector readout has TV distance |r1-r0|.
    source = [np.array([r, 1 - r, 1 - r, r]).reshape(2, 2) / 2 for r in [0.625, 0.875]]
    assert np.array_equal(source[0].sum(0), source[1].sum(0))
    tv = np.abs(source[0] - source[1]).sum() / 2
    ph = read(root / "coherence.json")
    pure = {}
    for p in ph["panels"]:
        swaps = p["readings"][0]["swaps"]
        parity = np.array([1, -1, -1, 1])
        pure[p["c"]] = [
            np.dot(parity, swaps[key]) / sum(swaps[key])
            for key in ["counts", "shuffled"]
        ]
    flight = read(root / "flight.json")
    counts = {}
    for r in flight["runs"]:
        if r["c"] in [0.375, 0.625]:
            counts[f"{r['c']}:{r['launched']}"] = {
                str(y["receiver"]): sum(y["sweep_first"][1:5])
                for y in r["flight"]
                if y["stratum"] == "all"
            }
    return dict(
        panels=panels,
        estimated_entropy_contrast=panels[0.875]["measured"]
        - panels[0.625]["measured"],
        exact_entropy_contrast=panels[0.875]["exact"] - panels[0.625]["exact"],
        area=area,
        volume=volume,
        paired_information=relay,
        relay_information_contrast=relay[0.875][0] - relay[0.625][0],
        hidden_joint_optimal_success=(1 + tv) / 2,
        passive_optimal_success=0.5,
        paired_and_shuffled_purities=pure,
        detected_by_sweep4=counts,
        adaptive_coupled_changed=[
            a[k]
            for k in [
                "changed_shell_histories",
                "changed_interior_histories",
                "changed_control_histories",
            ]
        ],
    )


def clocks(root):
    r = read(root / "records.json.gz")
    # Reconstruct ordinary axes from six sign-resolved spin bins and the trace
    # angle. Relative clock prices use independently calibrated east and west hands.
    angles = {}
    for name, m in r["spin"].items():
        raw = np.asarray(m)
        rot = ((raw[:, :, 5] - raw[:, :, 3]) / raw[:, :, 3:].sum(axis=2)).T
        angles[name] = np.arccos(np.clip((np.trace(rot) - 1) / 2, -1, 1))
    fresh = read(root / "direct-counts.json")["jobs"]
    response = {}
    for order, sector, release in itertools.product(("AB", "BA"), ("0", "1"), (0, 1)):
        wA = np.array([1.0, angles[f"west-5-{sector}"] / angles[f"east-0-{sector}"]])
        if order == "BA":
            wA = wA[::-1]
        cost = np.array(
            [sum(wA[j] * bool(k & (1 << (j + 2))) for j in range(2)) for k in range(16)]
        )
        means = {
            src: np.dot(cost, b["words"]) / b["n"]
            for src in ("high", "low", *(f"p{k}" for k in range(4)))
            for b in [fresh[f"{order}-{sector}-{release}-{src}"]]
        }
        stratified = np.dot([1, -1, -1, 1], [means[f"p{k}"] for k in range(4)]) / 12
        response[f"{order}:{sector}:{release}"] = [
            stratified,
            means["high"] - means["low"],
        ]
    f = read(root / "fringe-counts.json")
    summary = {}
    for typ, bank in [("grouped", f["banks"]), ("literal", f["literal"])]:
        results = {"native": [], "slow": []}
        for key, tab in bank.items():
            order, s, src, released, law = key.split("-")
            all_counts = np.array(tab)
            assert np.all(
                all_counts.sum((1, 2))
                == f[("grouped" if typ == "grouped" else "literal") + "_starts"]
            )
            for word in range(4):
                t = all_counts[:, word, :]
                if (t.sum(axis=1) == 0).any():
                    continue
                q = t[:, 1] / t.sum(axis=1)
                z = 2 * q[0] - 1 + 1j * (2 * q[1] - 1)
                theta = f["gaps"][s]
                cases = np.exp(1j * np.arange(3) * theta)
                ph = np.abs(z - cases)
                count = word.bit_count()
                results[law].append([ph[count], min(np.delete(ph, count)), 1 - q[2]])
        summary[typ] = {
            law: dict(
                conditions=len(values),
                max_native_or_slow_residual=np.max(values, axis=0)[0],
                nearest_other=np.min(values, axis=0)[1],
                max_dark=np.max(values, axis=0)[2],
            )
            for law, values in results.items()
        }
    # Tomographic fixed observables. Each row expands a traceless Hermitian
    # basis element in the nine physical rank-one preparation projectors.
    basis = np.zeros((8, 9))
    basis[0, :3] = [1, -1, 0]
    basis[1, :3] = [1, 1, -2]
    for ix, (a, b) in enumerate([(0, 1), (0, 2), (1, 2)] * 2):
        basis[ix + 2, a] = -1
        basis[ix + 2, b] = -1
        basis[ix + 2, 3 + ix] = 2
    rootg = np.diag([2, 6] + [2] * 6)
    gaps = {}
    for k, h in r["tomography"].items():
        freq = np.array(h)[:, :, :, 1].sum(axis=2) / r["tomography_starts"]
        diff = rootg - basis @ freq.T @ basis.T
        inv = (
            1 / np.linalg.norm(np.linalg.inv(diff.T), ord=np.inf)
            if np.linalg.matrix_rank(diff) == 8
            else 0.0
        )
        gaps[k] = dict(
            empirical_min_singular=np.linalg.svd(diff, compute_uv=False)[-1],
            reciprocal_inverse_infinity=inv,
            conservative_nonconstant_observable_excluded=bool(inv > 0.00017),
        )
    return dict(
        angles=angles,
        raw_process_gaps=gaps,
        independently_reweighted_pure_and_unstratified_observed=response,
        pulse_minus_sham={
            f"{a}:{s}": response[f"{a}:{s}:1"][0] - response[f"{a}:{s}:0"][0]
            for a in ("AB", "BA")
            for s in ("0", "1")
        },
        phase_records=summary,
    )
