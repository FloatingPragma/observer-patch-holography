"""Counterfactual offer and a change of stocks under fixed offer odds."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import log

import numpy as np

from .....receipts import matches
from ...consensus_code.instrument import (
    CHARGE,
    balance,
    enroll,
    neighbourhood,
    openings,
    ordering,
    regional_input,
    release,
    repair_terms,
    rest_tree,
    star_energy,
)
from ...consensus_code.measure import measure_code, read_kernel
from ...consensus_code.optics import collider
from ...consensus_code.stock_transfer import costs, prior
from ...optical_horizon.survey import open_all
from .pulse import HERE


def source(home, peers, outer, close, word):
    if close is not None:
        return regional_input(home, peers, outer, close, word)
    # Same centred birth flux on the first acting edge. Split the remaining
    # flux equally at the double and again at each of the three neighbours.
    sites, _ = regional_input(home, peers, outer, 2, word)
    edges = {(home, a): Q(-3, 2 if i == 0 else 4) for i, a in enumerate(peers)}
    for a in peers:
        for b in outer[a]:
            edges[a, b] = (CHARGE[sites[a]] + edges[home, a]) / 2
    return sites, edges


def single(ch, home, peers, paths, sites, bonds):
    material = star_energy(sites, bonds)
    w, odd, flux = map(sum, zip(*material, strict=True))
    field, charges = balance(home, peers, paths, sites, bonds)
    centre = next(iter(bonds))
    # All untouched exterior stocks are neutral upper singles except the
    # compensators, chosen in a single colour and of unit load.
    labels = {p: (1 if q == 1 else 4) for p, q in charges.items()} | sites
    outside = sum(f * f for edge, f in field.items() if edge not in bonds) / 18
    ports = list(zip(ch.seam_a, ch.seam_b, strict=True))
    outside += Q(
        sum(
            int(labels.get(a, 4) != labels.get(b, 4))
            for a, b in ports
            if a not in (home, *peers) and b not in (home, *peers)
        ),
        2,
    )
    pos = {e: i for i, e in enumerate(ports)}
    bank = []
    for t in repair_terms(sites[home], 0, bonds[centre]):
        electric = np.zeros(ch.S)
        for (a, b), f in (field | {centre: t.flux}).items():
            electric[pos[min(a, b), max(a, b)]] = f if a < b else -f
        target = np.zeros(ch.owners)
        for a, q in charges.items():
            target[a] = q
        target[home], target[centre[1]] = CHARGE[t.left], CHARGE[t.right]
        charge = np.zeros_like(target)
        np.add.at(charge, ch.seam_a, electric)
        np.add.at(charge, ch.seam_b, -electric)
        np.testing.assert_array_equal(charge, target)
        bank.append(electric)
    assert len(bank) == 4
    return (w, odd, flux / 18, outside), bank


def check_blank(ch, stepper, copies, home):
    """One loop on all service branches, checked against the empty pilot."""
    target = int(ch.face[3 * home])
    e = np.column_stack([np.zeros(ch.S), *copies])
    e1 = e + ch.C[:, target].toarray()
    b = np.zeros((ch.F, e.shape[1]))
    b1 = b.copy()
    step = stepper(ch)
    readings = []
    for _ in range(4):
        step.step(e, b)
        step.step(e1, b1)
        diff = b1 - b
        assert np.max(np.abs(diff - diff[:, 0, None])) < 1e-12
        readings.append(round(float(diff[target, 0]), 10))
    return dict(face=target, copies=len(copies), returns=readings)


def tabulate(build, stepper, home, peers, wiring, close):
    w = open_all(wiring, home) if close is None else enroll(wiring, home, peers[close])
    ch = build(w, observer=home)
    paths = rest_tree(ch, home, peers)
    outer = neighbourhood(w, home, peers)
    bank = {}
    copies = []
    # With every offer accepted, the first contact is the same as if
    # only the last were missing. Its spectator terms are different.
    for word in openings(2 if close is None else close):
        sites, bonds = source(home, peers, outer, close, word)
        entry, fields = single(ch, home, peers, paths, sites, bonds)
        bank[word] = entry
        copies.extend(fields)
    return bank, check_blank(ch, stepper, copies, home)


def weighted(bank, counts):
    weights = [counts[b] for _, b, _ in bank]
    total = sum(weights)
    mean = [
        sum(n * f for n, f in zip(weights, column, strict=True)) / total
        for column in zip(*bank.values(), strict=True)
    ]
    return Q(total, 7 * sum(counts)), mean


def stock_banks():
    # Change only B, making its spare contact work stationary when Y
    # serves. With Y closed, B must be vacant on accepted trials.
    a, b = [
        sum(n * costs(i)[1] for i, n in enumerate(p))
        for p in [prior(1, 0), prior(0, 1)]
    ]
    assert (a, b) == (Q(101, 4), Q(97, 4))
    delta = prior(97, -101)
    for sign in [-1, 0, 1]:
        amounts = [202 + sign * v for v in delta]
        charge = Counter()
        for i, n in enumerate(amounts):
            charge[CHARGE[i]] += n
        assert charge == {k: 202 * v for k, v in Counter(CHARGE).items()}
        yield amounts


def pair(home, level, full, build, stepper, kernel, arm):
    w, _ = release(level, home)
    if full:
        w["enrolled"][:] = True
    peers = ordering(w, home, 0)
    assert arm["peer"] == peers[0]
    report = measure_code(peers, neighbourhood(w, home, peers), kernel)
    events = []
    books = []
    for choice in (None, 0, 2):
        bank, check = tabulate(build, stepper, home, peers, w, choice)
        n = len(bank)
        assert n == report["records"][2 if choice is None else choice]["full_words"]
        books.append(bank)
        rate, values = weighted(bank, [1] * 7)
        events.append(
            dict(
                missing=None if choice is None else peers[choice],
                accepts=n,
                rejects=49 - n,
                rate=str(rate),
                blank=check,
                work_terms=list(map(str, values)),
                incident=str(sum(values[:3])),
                whole=str(sum(values)),
            )
        )
    opened, priority, spare = [Q(e["incident"]) for e in events]
    assert priority - opened == Q(5959, 672) and priority - spare == Q(965, 84)
    gap = Q(events[1]["whole"]) - Q(events[0]["whole"])
    shifts = []
    for counts in stock_banks():
        (a, wo), (b, wc) = [weighted(row, counts) for row in books[:2]]
        assert all(
            sum(v[:2]) == sum(map(Q, e["work_terms"][:2]))
            and list(map(str, v[2:])) == e["work_terms"][2:]
            for v, e in zip((wo, wc), events[:2], strict=True)
        )
        assert a == 1 and b == Q(counts[0], sum(counts))
        p = b / (a + b)
        shifts.append(
            dict(
                counts=counts,
                accepted_fraction=str((a + b) / 2),
                priority_closed_at_birth=str(p),
                incident=str(opened + p * (priority - opened)),
                whole=str(Q(events[0]["whole"]) + p * gap),
                loss_from_open=[float(p) * x["observed"] for x in arm["filters"]],
            )
        )
    return dict(
        home=home,
        full=full,
        priorities=peers,
        decoder=report["receivers"],
        events=events,
        incident_gap=str(priority - opened),
        whole_gap=str(gap),
        unchanged_charge_banks=shifts,
    )


def result():
    payload = (HERE / "pulses.json").read_bytes()
    pulses = json.loads(payload)
    build, stepper, digests = collider()
    assert pulses["collider"] == digests
    kernel = read_kernel()
    rows = [
        pair(r["home"], r["level"], r["full"], build, stepper, kernel, r["arms"][0])
        for r in pulses["records"]
    ]
    return dict(
        release=pulses["release"],
        manifests=pulses["manifests"],
        pulse_sha256=sha256(payload).hexdigest(),
        kernel_sha256=kernel["digest"],
        uniform_offer_slope=log(7),
        native_offer_slope=log(7 * 225 / 31),
        rows=rows,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    data = json.loads(json.dumps(result()))
    if parser.parse_args().verify:
        assert matches(HERE / "births.json", data)
        print("Verified both stock readers, all heralds and charged blank controls.")
    else:
        print(json.dumps(data, indent=2))
