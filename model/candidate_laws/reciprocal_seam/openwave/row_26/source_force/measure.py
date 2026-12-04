"""Weigh a same-charge birth source and read matter-wave impulse on its exterior ring."""

import argparse
from collections import Counter, deque
from fractions import Fraction as Q
from pathlib import Path
import json
from math import log, sqrt

import numpy as np
from scipy.linalg import expm

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ..rim_capacity.acquire import (
    ARCHIVE,
    BIRTHS,
    GUARD,
    PRIVATE,
    OUTSIDE,
    MANIFESTS,
    SHARED,
    KAPPA,
    agreement_book,
    coarse_rule,
    enrolled_graph,
    mounted_rows,
    load,
    require,
)
from ...row_29.finite_pulse import edge
from . import causal, ring_light
from ..agreed_records.replay import read_kernel

HERE = Path(__file__).resolve().parent
PILOTS = ((0, 4), (4, 0))  # (tag, medium). Each tag has the charge of its own medium.


def ring_at(tap, owners, peers):
    ends = sorted(set(peers(tap).values()) - set(owners))
    require(len(ends) == 2, "Exterior mouth does not have two outside exits")
    queue = deque([(ends[0],)])
    visited = {ends[0]}
    while queue:
        route = queue.popleft()
        if route[-1] == ends[1]:
            return (tap, *route)
        if len(route) >= 8:
            continue
        for b in sorted(peers(route[-1]).values()):
            if b not in visited and b not in owners and b != tap:
                visited.add(b)
                queue.append((*route, b))
    raise ValueError("No short external circuit")


def source_book(archive):
    books = []
    for radius in (3000, 7904):
        row = mounted_rows(archive, radius)
        peers = enrolled_graph(row)
        owners, words, _, _ = agreement_book(row, coarse_rule())
        ring = ring_at(OUTSIDE[0], owners, peers)
        bonds = sorted({edge(a, b) for a in owners for b in peers(a).values()})
        require(
            len(ring) == 6
            and {(a, b) for a, b in bonds if a in ring or b in ring}
            == {edge(GUARD, OUTSIDE[0])},
            "Circuit is not a single-contact exterior",
        )
        books.append((owners, words, ring, bonds))
    require(books[0] == books[1], "Mounted cuts disagree")
    return books[0]


def source_energy(owners, words, bonds, guard, medium, *, move=False):
    sites = sorted(set(owners) | {q for b in bonds for q in b})
    opening = [0, 6, 0, guard, 6, 4]
    word = tuple(load(q) for q in opening)
    require(
        words[word][0] == (0, 0) and owners[3] == GUARD and owners[-1] == PRIVATE,
        "The matched source no longer gives two like-facing births",
    )
    src = dict(zip(owners, opening, strict=True))
    src[OUTSIDE[0]] = medium
    wave = {(tuple(src.get(a, 4) for a in sites), (0,) * len(bonds), ()): Q(1)}

    def mapped(key, a, b, kind):
        stocks, field, collars = key
        i, j = sites.index(a), sites.index(b)
        k = bonds.index(edge(a, b))
        sgn = 1 if a < b else -1
        terms = (
            repair_terms(stocks[i], stocks[j], sgn * field[k])
            if kind == "primary"
            else (swap_term(stocks[i], stocks[j], sgn * field[k]),)
        )
        for term in terms:
            out = list(stocks)
            out[i], out[j] = term.left, term.right
            f = list(field)
            f[k] = sgn * term.flux
            marks = collars if term.collar is None else (*collars, term.collar)
            yield (tuple(out), tuple(f), marks), Q(term.amplitude)

    for a, b in SHARED:
        nxt = Counter()
        for key, amp in wave.items():
            for out, c in mapped(key, a, b, "primary"):
                nxt[out] += c * amp
        wave = nxt
    require(sum(x * x for x in wave.values()) == 1, "Birth amplitudes unnormalized")
    if move:

        def transport(records):
            delivered = Counter()
            for key, amp in records.items():
                for out, c in mapped(key, GUARD, OUTSIDE[0], "exchange"):
                    delivered[out] += c * amp
            return dict(delivered)

        outward = transport(wave)
        require(
            transport(outward) == dict(wave),
            "Round trip failed to restore the complete coherent source",
        )
        wave = outward
    totals = []
    currents = Counter()
    for (stocks, flux, coins), amp in wave.items():
        require(
            stocks[sites.index(GUARD)] == (medium if move else guard),
            "Lost guard custody",
        )
        currents[tuple(flux[bonds.index(edge(a, b))] for a, b in BIRTHS)] += amp**2
    for a, b in bonds:
        square = swap = Q(0)
        for key, amp in wave.items():
            stocks = key[0]
            square += (
                amp**2
                * (load(stocks[sites.index(a)]) - load(stocks[sites.index(b)])) ** 2
            )
            for out, c in mapped(key, a, b, "exchange"):
                swap += amp * c * wave.get(out, 0)
        totals.append(KAPPA * square + (1 - swap) / 2)
    return totals, currents


def contact_price(g, s):
    t = swap_term(g, s, 0)
    return Q(KAPPA) * (load(g) - load(s)) ** 2 + Q(
        (t.left, t.right, t.flux) != (g, s, 0), 2
    )


def ring_generator(tag, medium, guard, opened):
    # All three labels carry zero electric charge, including the guard in
    # both source arms. Ring, guard and windings retain their input pointers.
    require(
        all(CHARGE_THIRDS[s] == 0 for s in (tag, medium, guard)), "Charged detector"
    )
    initial = (tag, *(medium for _ in range(5)), guard)
    links = [(i, (i + 1) % 6) for i in range(6)] + ([(0, 6)] if opened else [])
    states = {initial}
    queue = deque([initial])
    while queue:
        state = queue.popleft()
        for a, b in links:
            out = list(state)
            out[a], out[b] = out[b], out[a]
            out = tuple(out)
            if out not in states:
                states.add(out)
                queue.append(out)
    states = sorted(states)
    rows = {s: i for i, s in enumerate(states)}
    H = np.zeros((len(states), len(states)))
    for col, s in enumerate(states):
        for a, b in links:
            out = list(s)
            out[a], out[b] = out[b], out[a]
            out = tuple(out)
            H[col, col] += KAPPA * (load(s[a]) - load(s[b])) ** 2 + 0.5
            H[rows[out], col] -= 0.5
    ids = []
    for j in range(6):
        stock = [medium] * 6
        stock[j] = tag
        ids.append(rows[(*stock, guard)])
    return H, ids, states


def pulse_jet(tag, medium, guard, opened, launch=(Q(1), Q(1))):
    # Keep all electrical pointers. Use a finite commutator readout at the
    # start of release. Ring witness measures its signed exchange quadrature
    # between a tag at mouth 0 and one at neighbour 1, in the matched
    # one-tag ring sector, with the identity on the source. All other
    # source-only bonds commute with this ring observable.
    edges = [(i, (i + 1) % 6) for i in range(6)] + ([(0, 6)] if opened else [])
    initial = []
    for j in (0, 1):
        s = [medium] * 6 + [guard]
        s[j] = tag
        initial.append((tuple(s), (0,) * len(edges)))

    def H(vec):
        result = Counter()
        for (s, flux), amp in vec.items():
            for k, (a, b) in enumerate(edges):
                result[s, flux] += amp * (
                    KAPPA * (load(s[a]) - load(s[b])) ** 2 + Q(1, 2)
                )
                t = swap_term(s[a], s[b], flux[k])
                z = list(s)
                z[a], z[b] = t.left, t.right
                f = list(flux)
                f[k] = t.flux
                result[tuple(z), tuple(f)] -= amp / 2
        return {k: v for k, v in result.items() if v}

    # Initial packet has amplitudes 1/sqrt(2) on these two sites.
    # The measured phase quadrature is 2 Im(conj(psi_0)*psi_1) with
    # all other ring stocks ordinary. Sum over all unobserved source records.
    # At zero exposure only the original guard contributes to this derivative.
    vec = dict(zip(initial, launch, strict=True))
    hv = H(vec)
    a, b = launch
    norm = a * a + b * b
    slope = 2 * (b * hv.get(initial[0], 0) - a * hv.get(initial[1], 0)) / norm
    # An independent verification also uses two opposite analysis phases.
    # On this initial manifold the coherent exchange between the two
    # neutral tag positions preserves charge pointers exactly.
    require(CHARGE_THIRDS[tag] == CHARGE_THIRDS[medium], "Uncalibrated moving charge")
    price = contact_price(guard, tag) - contact_price(guard, medium) if opened else 0
    require(
        slope == (2 * a * b * price + a * a - b * b) / norm,
        "Full charge-resolving phase jet disagrees with the ordinary touch",
    )
    return slope


def finite_clock_read(tag, medium, guard, opened):
    h, ids, _ = ring_generator(tag, medium, guard, opened)
    launch = np.zeros(len(h))
    launch[ids[:2]] = 1 / np.sqrt(2)
    records = []
    # Both chiral analyzer outputs are positive probabilities. No
    # renormalization is made on returns to the one-tag sector.
    for t in (1 / 64, 1 / 32, 1 / 16):
        wave = expm(-1j * t * h) @ launch
        a, b = wave[ids[0]], wave[ids[1]]
        plus, minus = abs(a - 1j * b) ** 2 / 2, abs(a + 1j * b) ** 2 / 2
        require(
            plus + minus <= 1 + 1e-12
            and abs(plus - minus - 2 * (a.conjugate() * b).imag) < 1e-12,
            "Invalid signed receiving quadratures",
        )
        # The free ring analyzer reads the six phase windings, assigning
        # absolute probability to each one-tag outcome before any cut.
        probs = abs(np.fft.fft(wave[ids]) / np.sqrt(6)) ** 2
        require(
            abs(sum(probs) - sum(abs(wave[ids]) ** 2)) < 2e-12,
            "Lost Fourier probability",
        )
        records.append(
            dict(
                exposure=t,
                plus=round(float(plus), 10),
                minus=round(float(minus), 10),
                signed=round(float(plus - minus), 10),
                winding_probabilities=[round(float(v), 10) for v in probs],
            )
        )
    return records


def phase_complements():
    checks = []
    for guard in (4, 0):
        for opened in (False, True):
            h, first, states = ring_generator(0, 4, guard, opened)
            hc, second, other = ring_generator(4, 0, 4 - guard, opened)
            remap = [other.index(tuple(4 - s for s in row)) for row in states]
            require(
                np.array_equal(h, hc[np.ix_(remap, remap)])
                and [remap[k] for k in first] == second,
                "Complement does not preserve motion or analyzer",
            )
            checks.append(dict(guard=guard, contact_open=opened, dimension=len(h)))
    return checks


def count_quadratures(trials):
    n = 1 << 20
    rng = np.random.default_rng(202612042619)
    counts = []
    signed = []
    for trial in trials:
        given = []
        for source in trial["source"]:
            p = source["finite_open"][-1]
            sample = rng.multinomial(
                n, [p["plus"], p["minus"], 1 - p["plus"] - p["minus"]]
            )
            counts.append(sample.tolist())
            given.append((int(sample[0]) - int(sample[1])) / n)
        signed.append(given[1] - given[0])
    common = sum(signed) / 2
    # Hoeffding for four bounded signed analyzer outputs in [-1,1].
    halfwidth = 2 * sqrt(2 * log(8 / 0.01) / n)
    require(
        abs(common) < halfwidth and max(signed) > 1 and min(signed) < -1,
        "Sampled readout fails its sensitivity check",
    )
    return dict(
        shots_per_arm=n,
        order="First tag ordinary/held, second tag ordinary/held; plus, minus, other",
        counts=counts,
        source_changes=signed,
        common_change=common,
        simultaneous_99_percent_interval=[common - halfwidth, common + halfwidth],
    )


def translation_check():
    # One neutral vacancy, six ring locations and one source location.
    # Allow every possible source phase on the one-dimensional complement
    # of the six translated one-tag positions. No exterior support added.
    h, ring, _ = ring_generator(0, 4, 4, True)
    (guard,) = sorted(set(range(len(h))) - set(ring))
    mouth = ring[0]
    translated = ring[1]
    require(
        h[guard, mouth] == -0.5 and h[guard, translated] == 0,
        "Different guard coupling",
    )
    launch = np.eye(len(h))[:, [mouth, translated]]
    received = expm(-1j * h / 16) @ launch
    hits = abs(received[guard, :]) ** 2
    require(hits[0] > hits[1] > 0, "Boundary impulse control is uninformative")
    return dict(
        source_from_mouth="-1/2",
        source_from_translated_mouth="0",
        commutator_absolute_value_for_every_unit_source_phase="1/2",
        finite_source_hit_probabilities=[round(float(x), 12) for x in hits],
        exposure="1/16",
    )


def experiment(archive):
    owners, words, ring, bonds = source_book(archive)
    rows = []
    for tag, medium in PILOTS:
        readings = []
        fields = []
        for guard in (4, 0):
            costs, curr = source_energy(owners, words, bonds, guard, medium)
            fields.append(curr)
            slopes = [pulse_jet(tag, medium, guard, op) for op in (False, True)]
            readings.append(
                dict(
                    guard=guard,
                    material_energy=str(sum(costs)),
                    bond_energies=[str(z) for z in costs],
                    parked_phase_slope=str(slopes[0]),
                    open_phase_slope=str(slopes[1]),
                    finite_parked=finite_clock_read(tag, medium, guard, False),
                    finite_open=finite_clock_read(tag, medium, guard, True),
                )
            )
        require(fields[0] == fields[1], "Source writes have different current laws")
        delta = Q(readings[1]["material_energy"]) - Q(readings[0]["material_energy"])
        ds = Q(readings[1]["open_phase_slope"]) - Q(readings[0]["open_phase_slope"])
        # Independently calibrate the ordinary six-stock free dispersion
        # from the finite native generator on a detached ring. Both tags
        # must give the same energies and group velocities at each momentum.
        h, ids, _ = ring_generator(tag, medium, 4, False)
        block = h[np.ix_(ids, ids)]
        modes = []
        for k in range(6):
            p = 2 * np.pi * k / 6
            v = np.exp(1j * p * np.arange(6)) / np.sqrt(6)
            energy = 2 * KAPPA + 1 - np.cos(p)
            require(
                np.linalg.norm(block @ v - energy * v) < 1e-12,
                "Wrong native ring dispersion",
            )
            modes.append(round(float(energy), 10))
        rows.append(
            dict(
                tag=tag,
                medium=medium,
                charge_in_thirds=[CHARGE_THIRDS[tag], CHARGE_THIRDS[medium]],
                calibrated_free_energies=modes,
                source=readings,
                source_energy_change=str(delta),
                contact_quadrature_change=str(ds),
                parked_change="0",
                after_ordinary_contact_subtraction="0",
            )
        )
    require(
        [Q(r["contact_quadrature_change"]) for r in rows] == [-17, 17],
        "Unexpected material impulse",
    )
    require(
        all(Q(r["source_energy_change"]) > 0 for r in rows),
        "Higher source arm lost its excess energy",
    )
    for row in rows:
        lo, hi = row["source"]
        require(
            lo["finite_parked"] == hi["finite_parked"], "Parked ring depends on guard"
        )
        observed = hi["finite_open"][-1]["signed"] - lo["finite_open"][-1]["signed"]
        require(
            observed * float(Q(row["contact_quadrature_change"])) > 0,
            "Finite read reversed impulse",
        )
        row["finite_held_contrast_at_one_sixteenth"] = round(observed, 10)
    # Both exterior preparations place the same half-empty/half-single
    # reduced stock at the only source contact, with zero electric current.
    mounted = [
        sum(Q(v["source"][arm]["material_energy"]) for v in rows) / 2 for arm in (0, 1)
    ]
    work = []
    for guard in (4, 0):
        before, curr = source_energy(owners, words, bonds, guard, 4)
        after, rest = source_energy(owners, words, bonds, guard, 4, move=True)
        require(rest == curr, "Moving neutral matter changed a birth head")
        extra = 2 * contact_price(guard, 4)
        work.append(sum(after) - sum(before) + extra)
    require(work == [0, Q(1, 2)], "Unexpected outward rearrangement work")
    control = [
        pulse_jet(tag, medium, 4, False, launch=(Q(3, 5), Q(4, 5)))
        for tag, medium in PILOTS
    ]
    require(control == [-Q(7, 25)] * 2, "Common directed-response control failed")
    energy_change = mounted[1] - mounted[0]
    require(
        energy_change == Q(33, 2),
        "Mounted energy differs between complement experiments",
    )
    return dict(
        manifests=MANIFESTS,
        native_primary_kernel_sha256=read_kernel()["digest"],
        outward_work_uniform_upper_medium=[str(v) for v in work],
        return_work_uniform_upper_medium=[str(-v) for v in work],
        translation_check=translation_check(),
        complementary_generators=phase_complements(),
        finite_shot_control=count_quadratures(rows),
        common_response_control=[str(v) for v in control],
        fixed_volume_identifiability=[
            dict(
                log_length_gain_slope=a,
                active_material_contrast=str((1 - a) * energy_change),
            )
            for a in (0, 1, 2)
        ],
        source_owners=owners,
        exterior_ring=ring,
        contact=edge(GUARD, ring[0]),
        source_bonds=bonds,
        source_current_probabilities={
            str(k): str(v) for k, v in sorted(fields[0].items())
        },
        detector="Signed material exchange phase between the exterior mouth and the next station, on a standing adjacent-site packet. The vacancy transport current on this bond is proportional to this quadrature. Phase slope is in native exchange-exposure units.",
        mounted_source_energies=[str(x) for x in mounted],
        common_mounted_source_energy_change=str(mounted[1] - mounted[0]),
        trials=rows,
        shared_causal_history=causal.read(archive, owners),
        optical=ring_light.read(archive, ring, fields[0]),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    out = json.dumps(experiment(args.archive), indent=2) + "\n"
    if args.verify:
        require(
            out == (HERE / "readings.json").read_text(),
            "Changed source and impulse evidence",
        )
        print(
            "Verified same-charge sources, independent free-wave calibration, opposite material responses and fixed optical modes."
        )
    else:
        print(out, end="")
