"""All possible local offers, including a single surviving bridge."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json

import numpy as np

from .birth import (
    CHARGE,
    HERE,
    balance,
    check_blank,
    collider,
    matches,
    neighbourhood,
    regional_input,
    release,
    repair_terms,
    rest_tree,
    source,
    star_energy,
    stock_banks,
)
from .pulse import FILTERS, SCALE, PILOT, exponential, width, measured, records

QREF = Q(31, 256)
MASKS = tuple(product((0, 1), repeat=3))  # 1 means refused


def single_arm(home, peers, outer, first, word):
    """No other outlet for X. The incident pointer cannot be centred."""
    a = peers[first]
    sites, _ = regional_input(home, peers, outer, (first + 1) % 3, word)
    bonds = {(home, a): Q(-3)}
    for p in peers:
        for e in outer[p]:
            bonds[p, e] = (CHARGE[sites[p]] + bonds.get((home, p), 0)) / 2
    exits = repair_terms(6, 0, -3)
    assert len(exits) == 4 and all(x.amplitude**2 == Q(1, 4) for x in exits)
    assert sorted(x.flux for x in exits) == [-3, -3, 0, 0]
    # A constant translation of the first pointer by −3/2 commutes with
    # every electric write. Confirm this explicitly before reusing parity.
    centred = bonds | {(home, a): Q(-3, 2)}
    nearby = repair_terms(6, 0, Q(-3, 2))
    for x, y in zip(exits, nearby, strict=True):
        assert (x.left, x.right, x.collar, x.amplitude, x.flux + Q(3, 2)) == (
            y.left,
            y.right,
            y.collar,
            y.amplitude,
            y.flux,
        )
    readings = star_energy(sites, centred)
    readings[0] = (0, 1, Q(9, 2))
    return sites, bonds, readings


def sample(ch, stepper, home, peers, outer, mask, kernel):
    first = mask.index(0)
    tree = rest_tree(ch, home, peers)
    costs = set()
    first_work = set()
    bank = []
    for b, c in product(range(7), repeat=2):
        word = (0, b, c)
        right = word[first]
        fires = kernel["columns"][f"6,{right}"][0][0] != 6
        assert fires == (right == 0)
        if not fires:
            continue
        if sum(mask) == 2:
            sites, bonds, energy = single_arm(home, peers, outer, first, word)
        else:
            sites, bonds = source(
                home, peers, outer, mask.index(1) if sum(mask) else None, word
            )
            energy = star_energy(sites, bonds)
        w, o, f = energy[0]
        first_work.add(w + o + f / 18)
        costs.add(
            sum(
                w + o + p / 18
                for edge, (w, o, p) in zip(bonds, energy, strict=True)
                if peers[0] in edge
            )
        )
        field, charges = balance(home, peers, tree, sites, bonds)
        acting = home, peers[first]
        for exit_record in repair_terms(6, 0, bonds[acting]):
            currents = field | {acting: exit_record.flux}
            expected = charges | {
                home: CHARGE[exit_record.left],
                peers[first]: CHARGE[exit_record.right],
            }
            values = np.array(
                [
                    float(currents.get((a, b), -currents.get((b, a), 0)))
                    for a, b in zip(ch.seam_a, ch.seam_b, strict=True)
                ]
            )
            div = np.zeros(ch.owners)
            np.add.at(div, ch.seam_a, values)
            np.add.at(div, ch.seam_b, -values)
            assert np.array_equal(div, [expected.get(i, 0) for i in range(ch.owners)])
            bank.append(values)
    assert len(bank) == 4 * (7 if mask[0] else 49)
    assert costs == {Q(17) if mask[0] else Q(2) if sum(mask) == 2 else Q(27, 16)}
    assert first_work == {Q(5, 4) if sum(mask) == 2 else Q(9, 8)}
    return dict(
        first=first,
        first_work=str(first_work.pop()),
        accepts=len(bank) // 4,
        y_work=str(costs.pop()),
        pilot=check_blank(ch, stepper, bank, home),
    )


def weight(mask, q=QREF):
    return q ** sum(mask) * (1 - q) ** (3 - sum(mask))


def average(rows, r, t):
    accepted = [
        weight(m) * (1, r, t)[v["first"]] for m, v in zip(MASKS[:-1], rows, strict=True)
    ]
    den = sum(accepted)

    def mean(f):
        return (
            sum(a * f(m, v) for a, m, v in zip(accepted, MASKS[:-1], rows, strict=True))
            / den
        )

    p = mean(lambda m, v: m[0])
    count = mean(lambda m, v: sum(m))
    work = mean(lambda m, v: Q(v["y_work"]))
    first_work = mean(lambda m, v: Q(v["first_work"]))
    bridge = mean(lambda m, v: int(sum(m) == 2))
    assert bridge == 8 * first_work - 9
    q = QREF
    base = Q(27, 16) + q * q * Q(5, 16)
    assert work == base * (1 - p) + 17 * p
    if r == t:
        assert count == 2 * q + p * (1 - 2 * q * q / (1 + q))
    return dict(
        vacancy=[str(r), str(t)],
        acceptance=str(den),
        missing_y=str(p),
        y_work=str(work),
        first_work=str(first_work),
        bridge=str(bridge),
        lost=str(count),
        trace=[round(mean(lambda m, v: v["loss"][i]), 9) for i in range(3)],
    )


def infer(y_work, first_work, one, two):
    # The argument order for one is measured priority, then its two spares.
    q = QREF
    base = Q(27, 16) + q * q * Q(5, 16)
    p = (y_work - base) / (17 - base)
    z = 8 * first_work - 9
    y, b, c = one
    return (1 - p) * (q * (1 - q) * (b + c) + q * q * y) + p * y + z * (two - y)


def predict_two(arms, z):
    # All three outward dips sum to zero. Recover the 2x2 Gram
    # matrix by polarization of the three diagonal returns.
    a, b, c = [exponential(np.array(arm["electric"]) / SCALE, z) for arm in arms]

    def gram(i):
        cross = (c[i] - a[i] - b[i]) / 2
        return np.array([[a[i], cross], [cross, b[i]]])

    mat = gram(0)
    assert np.linalg.det(mat) > 0 and mat[0, 0] > 0
    s, sp, spp = width(z)
    m = np.linalg.solve(mat, gram(1))
    l1 = 2 * (1 / z + 1 / (1 - z)) + np.trace(m)
    l2 = 2 * (-1 / z**2 + 1 / (1 - z) ** 2) + np.trace(
        np.linalg.solve(mat, gram(2)) - m @ m
    )
    return PILOT * s * (l2 - l1 * spp / sp) / sp**2


def panel(build, stepper, r, kernel):
    home = r["home"]
    w, peers = release(r["level"], home)
    if r["full"]:
        w["enrolled"][:] = True
    outer = neighbourhood(w, home, peers)
    by_peer = {arm["peer"]: arm for arm in r["arms"]}
    trace = np.array(r["magnetic_trace"]) / SCALE
    rows = []
    forecast = [predict_two(r["arms"], z) for z in FILTERS]
    triple = None
    for mask in MASKS[:-1]:
        enrolled = w["enrolled"].copy()
        for i, j in enumerate(w["peers"][home]):
            enrolled[home, i] = enrolled[j, w["back"][home, i]] = not mask[
                peers.index(j)
            ]
        ch = build(w | dict(enrolled=enrolled), observer=home)
        assert ch.F == r["faces"] - sum(mask)
        if sum(mask) == 2:
            assert ch.bridge[ch.outward(home)[1]].all()
            _, counts = records(ch, stepper, [])
            if triple is None:
                triple = counts.tolist()
            np.testing.assert_array_equal(counts, triple)
            loss = [measured(trace, counts / SCALE, z, rank=2) for z in FILTERS]
            np.testing.assert_allclose(loss, forecast, rtol=0, atol=1e-7)
        elif sum(mask) == 1:
            loss = [
                item["observed"] for item in by_peer[peers[mask.index(1)]]["filters"]
            ]
        else:
            loss = [0.0, 0.0, 0.0]
        rows.append(
            dict(
                mask=mask,
                loss=np.round(loss, 9).tolist(),
                **sample(ch, stepper, home, peers, outer, mask, kernel),
            )
        )
    v0, v1, v2 = [Q(s[0], sum(s)) for s in stock_banks()]
    # Interchange the spare preparations fairly. No choice can use the mask.
    balanced = [average(rows, x, x) for x in ((v0 + v1) / 2, v1, (v2 + v1) / 2)]
    # Same accepted Y frequency and work, different mix of one/two closures.
    q = QREF
    unbalanced = average(rows, v1 + q / 28, v1 - Q(1, 28))
    assert all(
        unbalanced[key] == balanced[1][key]
        for key in ("acceptance", "missing_y", "y_work")
    )
    assert unbalanced["lost"] != balanced[1]["lost"]
    z0 = Q(balanced[1]["bridge"])
    fixed = []
    for h in (Q(-1, 28), Q(1, 28)):
        t = v1 - h * (1 - z0 / q) / (1 - z0)
        trial = average(rows, v1 + h, t)
        assert Q(trial["bridge"]) == z0
        assert trial["y_work"] != balanced[1]["y_work"]
        fixed.append(trial)
    for trial in [*balanced, unbalanced, *fixed]:
        bills = Q(trial["y_work"]), Q(trial["first_work"])
        assert infer(*bills, (1, 1, 1), 2) == Q(trial["lost"])
        predictions = [
            infer(
                *bills,
                [by_peer[p]["filters"][i]["predicted"] for p in peers],
                forecast[i],
            )
            for i in range(len(FILTERS))
        ]
        np.testing.assert_allclose(trial["trace"], predictions, atol=1e-7, rtol=0)
        trial["predicted"] = np.round(predictions, 9).tolist()
    return dict(
        home=home,
        fixed_bridge=fixed,
        full=r["full"],
        priorities=peers,
        rows=rows,
        balanced=balanced,
        unbalanced=unbalanced,
        triple_trace=triple,
        triple_prediction=np.round(forecast, 9).tolist(),
    )


def calculate():
    from .birth import read_kernel

    kernel = read_kernel()
    data = (HERE / "pulses.json").read_bytes()
    pulses = json.loads(data)
    build, stepper, digests = collider()
    assert digests == pulses["collider"]
    return dict(
        release=pulses["release"],
        manifests=pulses["manifests"],
        pulse_sha256=sha256(data).hexdigest(),
        kernel_sha256=kernel["digest"],
        refusal=str(QREF),
        isolated=str(QREF**3),
        panels=[panel(build, stepper, r, kernel) for r in pulses["records"]],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    data = json.loads(json.dumps(calculate()))
    if p.parse_args().verify:
        assert matches(HERE / "all.json", data)
        print(
            "Verified seven active masks, isolated probability and both held spare preparations."
        )
    else:
        print(json.dumps(data, indent=2))
