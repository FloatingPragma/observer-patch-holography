"""Produce an address-free account of finite symbol populations."""

import argparse
from decimal import Decimal, localcontext
from itertools import product
import json
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from replay import PIN, RELEASE, RUN, record, require, digest  # noqa: E402

LOAD = ["vacancy", "single", "double"]
COST = [-3, 0, 1]
FLUX = [-3, 0, 3]
CHANGE = [-4, -3, -1, 0, 1, 3, 4]
EPS = Decimal("1e-36")


def h(counts):
    c = [int(x) for x in np.ravel(counts)]
    require(min(c) >= 0 and sum(c) > 0, "Empty population or negative count")
    n = Decimal(sum(c))
    return sum(Decimal(x) * (n.ln() - Decimal(x).ln()) for x in c if x) / (
        n * Decimal(2).ln()
    )


def number(value):
    return float(round(value, 12)) or 0.0


def row(key, observer, reading, labels, counts):
    c = [int(x) for x in counts]
    require(len(set(labels)) == len(labels) == len(c), "Alphabet")
    bits = h(c)
    ceiling = h([1] * len(c))
    require(-EPS <= bits <= ceiling + EPS, "Entropy bound")
    return dict(
        id=key,
        observer=observer,
        reading=reading,
        n=sum(c),
        counts=c,
        labels=list(map(str, labels)),
        bits=number(bits),
        max_bits=number(ceiling),
        support=sum(bool(x) for x in c),
    )


def comparison(key, x, y, xlab, ylab, table):
    tab = np.asarray(table, dtype=np.int64)
    require(tab.shape == (len(xlab), len(ylab)), "Joint alphabet")
    hx = h(tab.sum(axis=1))
    hy = h(tab.sum(axis=0))
    joint = h(tab)
    gain = hx + hy - joint
    require(-EPS <= gain <= min(hx, hy) + EPS, "Mutual information bound")
    # Independent check of conditional entropy via the within-group distributions.
    mass = int(tab.sum())
    for matrix, conditional in [(tab, joint - hx), (tab.T, joint - hy)]:
        avg = sum(int(q.sum()) * h(q) for q in matrix if q.any()) / mass
        require(abs(conditional - avg) < EPS, "Conditional chain rule")
    # For a selected observation, give the remaining uncertainty and the
    # change from the prior over the hidden quantity. Their meanings differ.
    marginal = tab.sum(axis=1)
    evidence = []
    average = Decimal(0)
    for col in tab.T:
        size = int(col.sum())
        if not size:
            evidence.append(None)
            continue
        shift = sum(
            Decimal(int(count))
            * (Decimal(int(count) * mass) / Decimal(int(prior) * size)).ln()
            for count, prior in zip(col, marginal, strict=True)
            if count
        ) / (Decimal(size) * Decimal(2).ln())
        require(shift >= -EPS, "Negative posterior divergence")
        average += size * shift
        evidence.append(
            dict(n=size, remaining_bits=number(h(col)), shift_bits=number(shift))
        )
    require(abs(average / mass - gain) < EPS, "Posterior identity")
    return dict(
        id=key,
        given_y=evidence,
        n=mass,
        x=x,
        y=y,
        x_labels=list(map(str, xlab)),
        y_labels=list(map(str, ylab)),
        counts=tab.tolist(),
        x_bits=number(hx),
        y_bits=number(hy),
        joint_bits=number(joint),
        x_given_y_bits=number(joint - hy),
        y_given_x_bits=number(joint - hx),
        mutual_bits=number(gain),
    )


def report():
    files = {}

    def get(path):
        files[str(path.relative_to(HERE.parent))] = digest(path)
        v = json.loads(path.read_bytes())
        require(
            (v["run"], v["release"], v["manifest_sha256"]) == (RUN, RELEASE, PIN),
            "Acquisition",
        )
        return v

    native = get(HERE / "counts.json")
    main = get(HERE.parent / "observer-census.json")
    repeats = get(HERE.parent / "repeats.json")
    journal = get(HERE.parent / "journal.json")
    require(
        native["shot"] == main["shot"] == 0 and repeats["shots"] == [0, 1, 2],
        "Shot ordering",
    )
    prim = main["primary"]
    n = main["reporting"]
    load = np.array(native["load_to_settled"])
    total = load.sum(axis=1)
    after = load.sum(axis=0)
    inlet = np.array(native["inlet_load"])
    received = inlet.sum(axis=0)
    require(
        total.sum() == n
        and after[1] - total[1]
        == 2 * prim["strict"] + main["one_reporting_end"]["strict_slots"],
        "Settlement",
    )
    require(
        journal["journal_sha256"] == native["journal_sha256"]
        and received.tolist() == journal["initial_loads"]
        and received.sum() == journal["first_arrivals"]
        and inlet[3].tolist() == [0, 0, 1]
        and journal["through"] == 7904
        and not journal["closure_certified"],
        "Arrival coverage",
    )
    missing = total - received
    require(missing.sum() == journal["reporting_without_arrival"], "Missing receipts")
    readings = []
    comparisons = []

    def add(*args):
        readings.append(row(*args))

    def compare(*args):
        comparisons.append(comparison(*args))

    add("observer0", "Observer 0", "Prepared load at first arrival", LOAD, received)
    add("reporting", "Reporting owners", "Prepared load", LOAD, total)
    add("settled", "Reporting owners", "Settled load", LOAD, after)
    compare(
        "receipt",
        "Prepared load",
        "Arrival through version 7,904",
        LOAD,
        ["arrived", "missing"],
        np.column_stack([received, missing]),
    )
    compare(
        "inlet",
        "Recorded load",
        "Inlet at observer 0",
        LOAD,
        ["0", "1", "2", "home"],
        inlet.T,
    )
    compare("load_repair", "Prepared load", "Settled load", LOAD, LOAD, load)
    charges = []
    for prefix, expected in (("initial", total), ("settled", after)):
        t = np.array(native[prefix + "_load_charge"])[:, [q + 3 for q in COST]]
        require(
            np.array_equal(t.sum(axis=1), expected)
            and t[0, 1] == expected[0]
            and t[2, 0] == expected[2],
            "Charge support",
        )
        add(
            prefix + "_charge",
            "Reporting owners",
            prefix.capitalize() + " charge in e/3",
            COST,
            t.sum(axis=0),
        )
        compare(
            prefix + "_charge",
            prefix.capitalize() + " load",
            "Charge in e/3",
            LOAD,
            COST,
            t,
        )
        charges.append(t)
    data = np.array(native["enrolled_load_pair_outward_peer"])
    a = data.sum(axis=(0, 1))
    require(np.array_equal(a, np.fliplr(np.diag(a.sum(axis=1)))), "Peer copy")
    strict = data[0, 2] + data[2, 0]
    require(data[0, 2, 2].sum() == 0 and data[2, 0, 0].sum() == 0, "Supply orientation")
    s = np.stack([(a - strict).sum(axis=1), strict.sum(axis=1)])
    guard = [prim[k] for k in ("quiet", "strict", "abstained")]
    require(
        s.sum(axis=1).tolist() == guard[:2]
        and native["abstentions"] == guard[2]
        and native["boundary_slots"] == main["one_reporting_end"]["primary_slots"]
        and 2 * sum(guard) + native["boundary_slots"] == 3 * n,
        "Guard coverage",
    )
    add(
        "guard",
        "Reporting pairs",
        "Primary decision",
        ["quiet", "strict", "abstained"],
        guard,
    )
    add(
        "primary", "Lower offset", "Primary electric change in e/3", FLUX, a.sum(axis=1)
    )
    add(
        "peer",
        "Higher offset",
        "Reciprocal electric change in e/3",
        FLUX,
        a.sum(axis=0),
    )
    compare("peer_copy", "Lower offset change", "Higher offset change", FLUX, FLUX, a)
    compare(
        "guard_primary",
        "Enrolled decision",
        "Lower offset change",
        ["quiet", "strict"],
        FLUX,
        s,
    )
    compare(
        "pair_primary",
        "Ordered input loads",
        "Lower offset change",
        [f"{x},{y}" for x, y in product(range(3), repeat=2)],
        FLUX,
        data.sum(axis=3).reshape(9, 3),
    )
    energy = ["0", "1/2"]
    coarse = np.array([[0, 1], [1, 0], [0, 1]], dtype=np.int64)
    add(
        "primary_U",
        "Reporting pairs",
        "Zero-reference electric contrast",
        energy,
        a.sum(axis=1) @ coarse,
    )
    compare(
        "primary_U",
        "Lower offset change",
        "Zero-reference contrast",
        FLUX,
        energy,
        a.sum(axis=1)[:, None] * coarse,
    )
    compare(
        "guard_U",
        "Enrolled decision",
        "Zero-reference contrast",
        ["quiet", "strict"],
        energy,
        s @ coarse,
    )
    compare(
        "pair_U",
        "Ordered input loads",
        "Zero-reference contrast",
        [f"{x},{y}" for x, y in product(range(3), repeat=2)],
        energy,
        data.sum(axis=3).reshape(9, 3) @ coarse,
    )
    # Strict orientation is selected by the paired input readings.
    expected = [int(s[1, 1]), int(s[1, 0] + s[1, 2])]
    require(
        repeats["primary_zero_and_plus3_from_double"][0] == expected
        and expected[1] == prim["moving"],
        "Strict orientation",
    )
    booked = main["booked"]
    b = np.array(native["booked_transfer_outward_return_delta"])
    idx = [i + 4 for i in CHANGE]
    direct = b.sum(axis=(1, 2))
    require(
        direct.sum() == booked["total"]
        and direct.sum() - direct[4] == booked["moving"]
        and b[:, :, 4].sum() == direct.sum()
        and np.delete(b[:, 4, :], 4, axis=0).sum() == booked["outward_false_negative"],
        "Outward and return",
    )
    require(
        np.array_equal(
            direct,
            np.sum(list(main["signed_change_from_minus4_to_plus4"].values()), axis=0),
        ),
        "Booked archive",
    )
    out = b.sum(axis=2)[np.ix_(idx, idx)]
    require(out.sum() == direct.sum(), "Outward alphabet")
    compare("outward", "Idle transfer", "Outward reading", CHANGE, CHANGE, out)
    compare(
        "returned",
        "Idle transfer",
        "Returned minus primary",
        CHANGE,
        [0],
        direct[idx, None],
    )
    routes = sorted(repeats["booked"])
    pairs = list(product(COST, repeat=2))
    for shot, counts in enumerate(repeats["primary_zero_and_plus3_from_double"]):
        suffix = "" if not shot else f"_{shot}"
        require(sum(counts) == prim["strict"], "Strict cohort")
        add(
            "strict" + suffix,
            "Double end",
            f"Strict change in e/3, shot {shot}",
            [0, 3],
            counts,
        )
        route = np.zeros((len(routes), len(CHANGE)), dtype=np.int64)
        pair = np.zeros((len(pairs), len(CHANGE)), dtype=np.int64)
        for i, name in enumerate(routes):
            source = repeats["booked"][name]
            for (x, y), amount in zip(
                source["allowed_settled_charges"],
                source["counts_each_shot"][shot],
                strict=True,
            ):
                route[i, CHANGE.index(y - x)] += amount
                pair[pairs.index((x, y)), CHANGE.index(y - x)] += amount
            require(route[i].sum() == source["pairs"], "Booking class")
        require(
            route.sum() == booked["total"]
            and (shot or np.array_equal(route.sum(axis=0), direct[idx])),
            "Replayed draws",
        )
        add(
            "booked" + suffix,
            "Issuer",
            f"Idle transfer in e/3, shot {shot}",
            CHANGE,
            route.sum(axis=0),
        )
        compare(
            f"route_{shot}", "Booking class", "Idle transfer", routes, CHANGE, route
        )
        compare(
            f"charge_pair_{shot}",
            "Issuer and receiver charges",
            "Idle transfer",
            [f"{x},{y}" for x, y in pairs],
            CHANGE,
            pair,
        )
    # Controlled mismatching of endpoints keeps the frequencies in each copy.
    product_table = np.outer(a.sum(axis=1), a.sum(axis=0))
    control = comparison(
        "independent", "First", "Unpaired second", FLUX, FLUX, product_table
    )
    require(control["mutual_bits"] == 0 and control["y_given_x_bits"] > 0, "Re-pairing")
    # The control uses the Cartesian product, larger than exact JSON Number
    # integers. Recompute its integer weights from the measured marginals.
    control = {k: v for k, v in control.items() if k.endswith("_bits")}
    lookup = {x["id"]: x for x in comparisons}
    require(
        lookup["guard_U"]["mutual_bits"] == lookup["guard_primary"]["mutual_bits"]
        and lookup["primary_U"]["x_given_y_bits"] > 0
        and lookup["pair_primary"]["mutual_bits"] > lookup["pair_U"]["mutual_bits"],
        "Lost sign or lost guard information",
    )
    require(
        lookup["peer_copy"]["y_given_x_bits"] == 0
        and lookup["returned"]["mutual_bits"] == 0
        and lookup["outward"]["x_given_y_bits"] > 0
        and all(lookup[f"charge_pair_{i}"]["y_given_x_bits"] == 0 for i in range(3)),
        "Controls",
    )
    # Sharp letter multiplicities. A single with +1 charge leaves three colours unresolved.
    substrate = dict(
        letters=7,
        load_multiplicities=[1, 5, 1],
        charge_thirds=[0, 1, 1, 1, 0, -3, -3],
        max_letter_bits=number(h([1] * 7)),
        uniform_letter_load_bits=number(h([1, 5, 1])),
        load_only_unresolved_upper_bits=number(Decimal(int(total[1])) * h([1] * 5) / n),
        load_charge_unresolved_upper_bits=number(
            Decimal(int(charges[0][1, 2])) * h([1] * 3) / n
        ),
    )
    return dict(
        schema="oph.observer-census.information.v1",
        run=RUN,
        release=RELEASE,
        manifest_sha256=PIN,
        inputs_sha256=files,
        observer0=dict(
            home=journal["home"],
            through=journal["through"],
            closure_certified=False,
            reporting_without_arrival=journal["reporting_without_arrival"],
        ),
        rows=readings,
        comparisons=comparisons,
        substrate=substrate,
        controls=dict(unpaired_peer=control),
    )


def calculate():
    with localcontext() as ctx:
        ctx.prec = 48
        return report()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    data = calculate()
    record(HERE / "readings.json", data, cli.parse_args().verify)
    for r in data["rows"]:
        print(r["id"], r["n"], r["bits"])
    for c in data["comparisons"]:
        print(c["id"], c["mutual_bits"], c["x_given_y_bits"], c["y_given_x_bits"])
