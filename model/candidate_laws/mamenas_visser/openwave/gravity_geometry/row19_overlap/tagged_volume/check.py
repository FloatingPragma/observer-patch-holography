"""Reconstruct material energy, transported Gibbs charge and range from the registered observer counts."""

import argparse
from itertools import combinations
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import experiment as e  # noqa: E402


FAMILY = 65536
ALPHA = 0.01


def require(test, why):
    if not test:
        raise ValueError(why)


def halfwidth(n, width=1):
    return width * math.sqrt(math.log(2 * FAMILY / ALPHA) / (2 * n))


def product_interval(a, b):
    xs = [x * y for x in a for y in b]
    return [min(xs), max(xs)]


def range_interval(k, n, cal):
    bounds = e.kl_bound(k, n, ALPHA / FAMILY)
    return [
        min(math.log(x) / math.log(y) for x in bounds for y in cal),
        max(math.log(x) / math.log(y) for x in bounds for y in cal),
    ]


def geometry(cfg, lab, mutate):
    require(len(lab["edges"]) == len(cfg["edges"]), "Incomplete adjacency ledger")
    require(
        all(
            0 < a <= 128 and 0 < b <= 128 and not (s or t)
            for a, b, s, t in lab["edges"]
        ),
        "Lost bidirectional station identity",
    )
    nb = e.adjacent(cfg["nodes"], cfg["edges"])
    path, fork = e.location(nb)
    require(path == cfg["route"] and fork == cfg["fork"], "Endpoint or route changed")
    cals = [e.kl_bound(k, e.RANGE_N, ALPHA / FAMILY) for k in lab["calibration"]]
    observed = {}
    opaque = {}
    needed = set(tuple(sorted((0, x))) for x in path[1:])
    needed.update(combinations(sorted(fork), 2))
    for item in lab["ranges"]:
        a, b = item["pair"]
        k = e.distances(nb, a)[b]
        require(item["sham"] == 0, "A local detector saw the private mark on a sham")
        boxes = [
            range_interval(item[key if not mutate else "slowed"], e.RANGE_N, cal)
            for key, cal in zip(("forward", "reverse"), cals)
        ]
        ranges = [min(i[0] for i in boxes), max(i[1] for i in boxes)]
        require(
            all(lower < k < upper for lower, upper in boxes),
            "The private pulse and adjacency ruler disagree",
        )
        slow = range_interval(item["slowed"], e.RANGE_N, cals[0])
        require(
            slow[0] < k + 1 < slow[1] and slow[0] > k,
            "Slowed receiver failed to shift the apparent range",
        )
        observed[(a, b)] = ranges
        opaque[(a, b)] = slow
    require(set(observed) == needed, "Incomplete ruler survey")
    hub, *leaves = fork

    def bnd(a, b):
        return observed[tuple(sorted((a, b)))]

    margin = sum(bnd(a, b)[0] ** 2 for a, b in combinations(leaves, 2)) - 3 * sum(
        bnd(hub, x)[1] ** 2 for x in leaves
    )
    require(margin > 0, "Euclidean hub and arm lengths permitted")
    far = tuple(sorted((0, path[-1])))
    staged = {}
    for stop, site in (("initial", 5), ("far", path[-1]), ("returned", 5)):
        loc, forward, reverse, sham1, sham2 = lab["same_tagged_stops"][stop]
        require(loc == site and sham1 == sham2 == 0, "Wrong terminal or unearned tag")
        b = [
            range_interval(k, e.RANGE_N, cal)
            for k, cal in zip([forward, reverse], cals)
        ]
        d = e.distances(nb, 0)[site]
        require(
            all(lower < d < upper for lower, upper in b), "Tagged ruler missed its stop"
        )
        staged[stop] = [min(y[0] for y in b), max(y[1] for y in b)]
    return dict(
        near_contact=bnd(0, 5),
        far=observed[far],
        dimmed_far=opaque[far],
        same_tagged_stops=staged,
        fork_squared_residual_lower=margin,
        fork_pair_intervals={f"{a}-{b}": bnd(a, b) for a, b in combinations(fork, 2)},
    )


def measured(counts, done, pool):
    expected = e.deposit_table(done, pool)
    require(
        len(counts) == len(expected) and sum(counts) == e.N,
        "Incomplete donor/sink signs and levels",
    )
    for obs, p in zip(counts, expected):
        require(
            (p > 1e-14 or obs == 0) and abs(obs / e.N - p) <= halfwidth(e.N),
            "Changed a donor/receiver event",
        )
    # The pre-contact donor excess equals the post-contact donor plus receiver when the receiver started cold.
    source = sum(((k % 16) // 4) * v for k, v in enumerate(counts[1:])) / e.N
    sink = sum((k % 4) * v for k, v in enumerate(counts[1:])) / e.N
    return sink, source


def analyse(cfg, raw, mutation=None):
    vec = cfg["host_vectors"]
    path = cfg["route"]
    angles = [
        e.angle(vec[a % 12], vec[b % 12], cfg["theta"])
        for a, b in zip(path[1:], path[2:])
    ]
    d = len(angles)
    registered = e.conditional("low", "unlabelled")[0][2]
    require(
        registered == e.conditional("high", "unlabelled")[0][2]
        and str(registered) == "7/18",
        "Unexpected unconditional stock",
    )
    require(
        raw["cohort_trials"] == e.N and raw["range_trials"] == e.RANGE_N,
        "Unexpected enrollment",
    )
    signature = {}
    for protocol in e.TYPES:
        signature[protocol] = []
        for a in e.ARMS:
            signature[protocol].append(
                [e.mean_work(a, protocol, angles, back) for back in (0, d)]
            )
    summary = dict(
        route=path,
        fork=cfg["fork"],
        word_weights=[list(map(str, e.source(s))) for s in e.ARMS],
        native_contact_classes={
            name: [[str(p), str(u)] for _, p, u in e.conditional(name, "public_sign")]
            for name in e.ARMS
        },
        exact_expected_trail_rungs=signature,
        stations=[],
    )
    for li, lab in enumerate(raw["stations"]):
        geom = geometry(cfg, lab, mutation == "ruler")
        accounts = {}
        tags = {}
        controls = {}
        activations = {}
        for arm in e.ARMS:
            a = lab["arms"][arm]
            pm = float(e.source(arm)[2])
            signminus = a["first_sign"][1] / e.N
            require(
                sum(a["first_sign"]) == e.N
                and abs(signminus - (1 - pm) / 2) < halfwidth(e.N),
                "Initial overlap sign displaced",
            )
            rawtag = a["mobile_purity"]
            expected_m = (1 - pm) / 4
            for protocol, records in rawtag.items():
                groups = e.conditional(arm, protocol)
                require(
                    [x[0] for x in records] == [i for i, _, _ in groups]
                    and sum(x[1] for x in records) == e.N,
                    "Wrong copy enrollment",
                )
                for (k, z, row), (wanted, p, u) in zip(records, groups):
                    require(
                        sum(row) == z and abs(z / e.N - float(p)) < halfwidth(e.N),
                        "Source cohort counts differ",
                    )
                    survive = (1 - 2**-e.TIMEOUT) ** d
                    require(
                        abs(row[2] / z - survive * float((1 - u) / 2)) < halfwidth(z),
                        "Lost local travelling purity",
                    )
            denom = sum(row[1] for row in rawtag["source"])
            m = sum(row[2][2] for row in rawtag["source"]) / denom
            require(
                abs(m - expected_m) < halfwidth(e.N) + 1 - survive,
                "Tag detached from source",
            )
            tags[arm] = [signminus, m]
            encounters = {}
            activation_count = 0
            for protocol in e.TYPES:
                enroll = a["first_offer"][protocol]
                require(
                    sum(x[1] for x in enroll) == e.N, "Unaccounted initial opportunity"
                )
                for (key, m, obs), (k, p, u) in zip(
                    enroll, e.conditional(arm, protocol), strict=True
                ):
                    require(
                        key == k
                        and sum(obs) == m
                        and abs(m / e.N - float(p)) < halfwidth(e.N),
                        "Initial crossing cohort changed",
                    )
                    require(
                        all(
                            (count == 0 or w > 0) and abs(count / m - w) < halfwidth(m)
                            for count, w in zip(
                                obs, e.first_offer(u, protocol), strict=True
                            )
                        ),
                        "Native AA/BB/AB/movement sign table changed",
                    )
                    if protocol == "source":
                        activation_count += sum(
                            v
                            for i, v in enumerate(obs)
                            if (i // 2) % 2 == 1
                            and not (i // 8 == 1 and (i // 4) % 2 == 1)
                        )
                measured_steps = {}
                for label, bank in a["terminal"][protocol].items():
                    stop, back = map(int, label.split("/"))
                    part = angles[:stop]
                    done, pool = e.path_account(arm, protocol, part, back)
                    if (
                        mutation == "feedback"
                        and arm == "high"
                        and protocol == "source"
                    ):
                        bank = a["terminal"]["cross_only"][label]
                    sink, source = measured(bank, done, pool)
                    predicted = (pool[1] + 2 * pool[2]) * done / 2
                    require(
                        abs(sink - predicted) <= halfwidth(e.N, 2),
                        "Changed measured bank mean",
                    )
                    require(
                        abs(source - predicted) <= halfwidth(e.N, 2),
                        "Changed residual source mean",
                    )
                    measured_steps[label] = (sink, source)
                require(len(measured_steps) == 2 * d + 1, "Missing a path segment")
                encounters[protocol] = measured_steps
            for stage, banks in a["tagged_pair_contacts"].items():
                for tagbank in banks:
                    s1, s2 = measured(tagbank, 1, [1 / 3] * 3)
                    require(
                        abs(s1 - 0.5) < halfwidth(e.N, 2)
                        and abs(s2 - 0.5) < halfwidth(e.N, 2),
                        "Tagged-body calorimeter drift",
                    )
            accounts[arm] = encounters
            activations[arm] = activation_count / e.N
        delta = [tags["high"][i] - tags["low"][i] for i in (0, 1)]
        price = cfg["gibbs_price_interval"]
        epoch = []
        for x, fac in zip(delta, (2, 4)):
            half = 2 * halfwidth(e.N) + 2 * d / 2**e.TIMEOUT
            epoch.append(
                dict(
                    observed_nats=fac * x * cfg["gibbs_price"],
                    interval=product_interval(
                        [fac * (x - half), fac * (x + half)], price
                    ),
                )
            )
        require(all(z["interval"][0] > 0 for z in epoch), "Unresolved conserved charge")
        for proto in e.TYPES:
            contrasts = []
            for back in (0, d):
                key = f"{d}/{back}"
                sink = accounts["high"][proto][key][0] - accounts["low"][proto][key][0]
                y = 2 * d * sink
                pe = (
                    signature[proto][1][int(bool(back))]
                    - signature[proto][0][int(bool(back))]
                )
                # Discarded endpoint of a refusal can cost at most two rungs on each enrolled host.
                h = 4 * d * halfwidth(e.N, 2) + 4 * d * (
                    1 - (1 - 2**-e.TIMEOUT) ** (d + back)
                )
                interval = [y - h, y + h]
                require(
                    interval[0] < pe < interval[1], "Scientific trail prediction missed"
                )
                if proto in ("source", "public_sign"):
                    require(interval[1] < 0, "Source-dependent paid heat unresolved")
                else:
                    require(
                        interval[0] < 0 < interval[1],
                        "Control retained a differential deposit",
                    )
                contrasts.append(
                    dict(
                        material_rungs=y,
                        simultaneous_interval=interval,
                        actual_sink_differential_rungs=y / 2,
                        host_clock_units=product_interval(
                            interval, cfg["calibrated_intervals"][li][1]
                        ),
                    )
                )
            controls[proto] = contrasts
        summary["stations"].append(
            dict(
                seed=lab["seed"],
                ruler=geom,
                initial_and_far_modular_nats=epoch,
                observed_first_host_activations=activations,
                heat_contrast=controls,
            )
        )
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    parser.add_argument("--mutate", choices=("feedback", "ruler"))
    args = parser.parse_args()
    data = analyse(
        json.loads((HERE / "instrument.json").read_bytes()),
        json.loads((HERE / "records.json").read_bytes()),
        args.mutate,
    )
    if args.emit:
        print(json.dumps(data, indent=2))
    else:
        s = data["stations"][-1]
        print(
            "Held local observations, initial and transported modular charge in nats:",
            s["initial_and_far_modular_nats"],
        )
        for key in ("source", "public_sign", "unlabelled"):
            print(
                key,
                "outward and returned material energy differences:",
                [
                    (
                        round(x["material_rungs"], 7),
                        [round(y, 7) for y in x["simultaneous_interval"]],
                    )
                    for x in s["heat_contrast"][key]
                ],
            )
        print(
            "Ruler pair",
            s["ruler"]["far"],
            "Euclidean fork residual lower bound",
            s["ruler"]["fork_squared_residual_lower"],
        )
