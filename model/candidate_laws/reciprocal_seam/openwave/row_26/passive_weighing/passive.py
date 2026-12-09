"""Recover full source energy from nine passive charge-arrival effects on the booked tree."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import factorial
from pathlib import Path

import numpy as np
import sympy as sp

from ..tagged_mass_response import measure


HERE = Path(__file__).resolve().parent
SOURCE = HERE / "source.json"
OUTPUT = HERE / "passive.json"
CAMERA = "b2d6d94ff0977a06fd3d8d98edcb7b556595cbf7df7ab94b8fb0419928173de4"
# Appointment choices selected on the chamber model, independently of any
# held preparation. The source receives no intervention after its release.
ACTIONS = (38, 439, 460, 467, 472, 486, 488, 507, 512)
SCALE = 2**80
DEGREE = 40


def camera_neighbours(path, owners):
    """Return original camera rows and verified active contacts at the requested owners."""
    raw = Path(path).read_bytes()
    if sha256(raw).hexdigest() != CAMERA:
        raise ValueError("The camera differs from the original Level 202 face release")
    camera = json.loads(raw)
    if (camera["release"], camera["run"]) != (measure.RELEASE, measure.RUN):
        raise ValueError("The camera has the wrong preparation")
    rows = {r[0]: r for r in camera["nodes"]}
    graph = {}
    for owner in owners:
        row = rows[owner]
        graph[owner] = []
        for port, (v, back, word) in enumerate(zip(row[4], row[5], row[6], strict=True)):
            if v is None:
                raise ValueError("An enrolled owner's contact list is incomplete")
            if word >> 4 == 3:
                continue
            other = rows[v]
            if (other[4][back], other[5][back], other[8][back]) != (owner, port, -row[8][port]):
                raise ValueError("Camera records disagree on a reciprocal incidence")
            if other[6][back] >> 4 == 3:
                raise ValueError("The camera endpoints disagree on enrollment")
            graph[owner].append(v)
    return rows, graph


def crosscheck_camera(path, data):
    """Rebuild the four native words and all 42 dressed chamber columns from the camera."""
    _, _, stocks = measure.stage.form(0)
    sites = data["sites"]
    owners = set(sites) | {u for u, stock in stocks.items() if stock}
    rows, graph = camera_neighbours(path, owners)
    variants = measure.prepare(rows, graph)
    words = [variants["park" if u == measure.PARTNER else str(u)] for u in data["neutral_basis"]]
    all_bonds = measure.generator(graph)
    material = [measure.propagate(all_bonds, {w: Q(1)}, 0) for w in words]
    if [[2*c.get(w, 0) for c in material] for w in words] != data["full_material_twice"]:
        raise ValueError("The original five-stock energy differs from the full camera generator")

    booked = measure.generator({
        u: [v for v in neighbours if u in sites and v in sites] for u, neighbours in graph.items()
    })
    pair_index = {tuple(pair): n for n, pair in enumerate(data["pairs"])}
    by_index = {}
    pending = list(words)
    while pending:
        w = pending.pop()
        positions, _ = w
        i = pair_index[sites.index(positions[4]), sites.index(positions[3])]
        if i in by_index:
            if by_index[i] != w:
                raise ValueError("One charge-position record has two distinct electric dressings")
            continue
        by_index[i] = w
        load, odd, _, moved = booked(w)
        destinations = sorted(pair_index[sites.index(q[0][4]), sites.index(q[0][3])] for q in moved)
        if (2*(load+odd) != data["chamber_twice_diagonal"][i] or
                destinations != sorted(data["chamber_exchanges"][i])):
            raise ValueError("A dressed chamber column disagrees with the extracted Collider source")
        pending.extend(moved)
    if len(by_index) != 42 or [by_index[i] for i in data["opening_indices"]] != words:
        raise ValueError("The chamber has different complete outcomes or opening words")


def ceiling(q):
    return -(-q.numerator // q.denominator)


def round_div(values, divisor):
    return (values + divisor//2) // divisor


def basic_step(twice):
    """Enclose exp(-i(H-27I)/16) in spectral norm, with integer dyadic centres."""
    size = twice.shape[0]
    eye = np.eye(size, dtype=object)
    centered = twice-54*eye
    norm_bound = max(sum(abs(x) for x in row) for row in centered)
    if norm_bound > 54 or not np.array_equal(twice, twice.T):
        raise ValueError("The symmetric six-contact spectrum exceeds its declared bound")
    divisor = factorial(DEGREE)*32**DEGREE
    power = eye
    parts = [np.zeros_like(eye), np.zeros_like(eye)]
    for k in range(DEGREE+1):
        coeff = divisor//(factorial(k)*32**k)
        parts[k%2] += (-coeff if k%4 in (1, 2) else coeff)*power
        if k != DEGREE:
            power = power @ centered
    # Unitary Taylor remainder on the real spectrum. Quantizing the real and
    # imaginary parts of each entry adds at most 2n grid units in operator norm.
    error = ceiling(SCALE*Q(norm_bound,32)**(DEGREE+1)/factorial(DEGREE+1)) + 2*size
    return (*[round_div(a*SCALE, divisor) for a in parts], error)


def compose(left, right):
    """Multiply dyadic propagators and enclose the two propagated norm errors."""
    a, b, e = left
    c, d, f = right
    real = round_div(a@c-b@d, SCALE)
    imag = round_div(a@d+b@c, SCALE)
    bound = e + f + (e*f+SCALE-1)//SCALE + 2*a.shape[0]
    return real, imag, bound


def arrival_effects(twice, ports, opening):
    steps = [basic_step(twice)]
    while (1 << len(steps)) <= 16*max(ACTIONS):
        steps.append(compose(steps[-1], steps[-1]))
    effects = [[] for _ in ports]
    errors = []
    selections = [np.ix_(selected, opening) for selected in ports]
    for action in ACTIONS:
        factors = [step for bit, step in enumerate(steps) if (16*action) & (1 << bit)]
        current = factors[0]
        for step in factors[1:]:
            current = compose(current, step)
        # Both observers sample the same release. Form each effect from its
        # own six terminal rows, before comparing the two independent masks.
        for series, selection in zip(effects, selections, strict=True):
            real, imag = [part[selection] for part in current[:2]]
            er = sp.Matrix((real.T@real + imag.T@imag).tolist())/SCALE**2
            ei = sp.Matrix((real.T@imag - imag.T@real).tolist())/SCALE**2
            series.append(er + sp.I*ei)
        delta = Q(current[2], SCALE)
        errors.append(delta*(2+delta))
    return effects, errors


def coordinates(matrix):
    """Ten independent real coordinates of a Hermitian effect commuting with 1 <-> 3."""
    return sp.Matrix([sp.re(matrix[a,b]) for a,b in
                      ((0,0),(0,1),(0,2),(1,1),(1,2),(1,3),(2,2))] +
                     [sp.im(matrix[a,b]) for a,b in ((0,1),(0,2),(1,2))])


def infinity_norm(matrix):
    return max(sum(abs(v) for v in row) for row in matrix.tolist())


def calibration(camera_path=None):
    data = json.loads(SOURCE.read_bytes())
    if (data["release"], data["run"], data["manifest_sha256"], data["camera_sha256"]) != (
            measure.RELEASE, measure.RUN, measure.MANIFEST, CAMERA):
        raise ValueError("The source identifies a different release, run, manifest or camera")
    if camera_path is not None:
        crosscheck_camera(camera_path, data)
    pairs = [tuple(x) for x in data["pairs"]]
    opening = data["opening_indices"]
    accepted = data["side_indices"][0]
    sites, basis, receivers = data["sites"], data["neutral_basis"], data["side_receivers"]
    if (len(sites) != 7 or len(set(sites)) != 7 or
            pairs != [(a,b) for a in range(7) for b in range(7) if a != b] or
            [pairs[i] for i in opening] != [(sites.index(measure.ROOT), sites.index(u)) for u in basis] or
            basis != [measure.PARTNER, sites[5], measure.BIRTH, sites[6]] or receivers != sites[2:4] or
            any(ports != [i for i,(a,_) in enumerate(pairs) if sites[a] == receiver]
                for receiver, ports in zip(receivers, data["side_indices"], strict=True))):
        raise ValueError("The opening words or passive receiver effects disagree with their owner labels")
    twice = np.diag(np.array(data["chamber_twice_diagonal"], dtype=object))
    for j, neighbours in enumerate(data["chamber_exchanges"]):
        twice[neighbours, j] = -1
    material = sp.Matrix(data["full_material_twice"])/2
    # The neutral-side leaf permutation extends to both moving tags and leaves
    # the receiver fixed. Verify the full generator, the source and the actual
    # arrival projection before using the ten-dimensional upper bound.
    sides = [data["sites"].index(data["neutral_basis"][j]) for j in (1, 3)]
    swap = dict(zip(sides, reversed(sides), strict=True))
    reflected = [pairs.index((swap.get(a, a), swap.get(b, b))) for a,b in pairs]
    source_swap = [0,3,2,1]
    if (not np.array_equal(twice[np.ix_(reflected,reflected)], twice) or
            sorted(reflected[i] for i in accepted) != sorted(accepted) or
            [reflected[i] for i in opening] != [opening[j] for j in source_swap] or
            material.extract(source_swap,source_swap) != material):
        raise ValueError("Source, apparatus and detector must have the observed leaf symmetry")
    # A second reflection exchanges the listening stations and fixes the
    # entire opening code pointwise. It predicts the other observer's complete
    # charge-arrival probability from the first one's at any common action.
    swap = {2:3, 3:2}
    listeners = [pairs.index((swap.get(a, a), swap.get(b, b))) for a,b in pairs]
    if (not np.array_equal(twice[np.ix_(listeners,listeners)], twice) or
            sorted(listeners[i] for i in accepted) != sorted(data["side_indices"][1]) or
            [listeners[i] for i in opening] != opening):
        raise ValueError("The second receiver does not have the same released charge response")
    # The detector's edge connects each arrival to exactly one distinct exterior word.
    # For B = P H (I-P), this verifies BB* = I/4. The Hermitian matrix i[H,P]
    # has norm ||B||, so every state's arrival probability changes by at most
    # |delta action|/2, uniformly over the entire 42-word chamber and all actions.
    outside = sorted(set(range(len(pairs)))-set(accepted))
    crossed = twice[np.ix_(accepted, outside)]
    if not np.array_equal(crossed@crossed.T, np.eye(len(accepted), dtype=object)):
        raise ArithmeticError("The arrival reader has a different sensitivity to the exchange clock")
    (effects, paired), errors = arrival_effects(twice, data["side_indices"], opening)
    if effects != paired:
        raise ArithmeticError("The two separately projected receiver effects violate the leaf symmetry")
    menu = [sp.eye(4), *effects]
    for m in menu:
        if m.H != m or m.extract(source_swap,source_swap) != m:
            raise ArithmeticError("The finite chamber effects do not preserve the checked symmetry")
    response = sp.Matrix.hstack(*(coordinates(m) for m in menu))
    inverse = response.inv()
    # Real and imaginary entries differ from the true matrix by at most
    # the spectral-norm tail. A Neumann bound proves exact nonsingularity.
    contraction = Q(infinity_norm(inverse))*sum(errors)
    if contraction >= 1:
        raise ArithmeticError("The finite apertures cannot certify full response rank")
    ideal = inverse*coordinates(material)
    weights = [Q(round(Q(w)*10**12), 10**12) for w in ideal]
    residual = material - sum((w*m for w,m in zip(weights,menu,strict=True)), sp.zeros(4))
    # Avoid irrational square roots: |a+ib| <= |a|+|b|. Hermiticity then
    # bounds the spectral norm by the maximum absolute row sum.
    component_bound = residual.applyfunc(lambda z: abs(sp.re(z)) + abs(sp.im(z)))
    energy_error = Q(infinity_norm(component_bound)) + sum(
        abs(w)*e for w,e in zip(weights[1:],errors,strict=True))
    drift = Q(infinity_norm(inverse))*energy_error/(1-contraction)
    if min(map(abs, weights[1:])) <= drift or energy_error >= Q(1,10**8):
        raise ArithmeticError("The stated source-energy accuracy or nine-action necessity failed")
    # Counts use binary64 matrices. Bound this final projection separately
    # from the exact rational matrices used in the inverse and rank proofs.
    numeric = np.array([np.array(m, dtype=complex) for m in effects])
    exported_errors = []
    for m, array, tail in zip(effects, numeric, errors, strict=True):
        rounding = sp.Matrix(4,4, lambda i,j:
                             abs(Q(float(array[i,j].real))-sp.re(m[i,j])) +
                             abs(Q(float(array[i,j].imag))-sp.im(m[i,j])))
        exported_errors.append(tail + Q(infinity_norm(rounding)))
    # Exact equality above gives each exported matrix the same rounding bound.
    return dict(effects=numeric, paired_effects=np.array([np.array(m, dtype=complex) for m in paired]),
                material=np.array(material,dtype=float), basis=data["neutral_basis"],
                receiver=receivers[0], paired_receiver=receivers[1], actions=ACTIONS, weights=weights,
                effect_error=max(exported_errors), rational_effect_error=max(errors),
                energy_error=energy_error, rank=len(menu), rate_bound=Q(1,2),
                rank_contraction=contraction, coefficient_error=drift)


def receipt(result):
    def upper(value, scale):
        return str(Q(ceiling(value*scale), scale))
    return dict(release=measure.RELEASE, run=measure.RUN, manifest_sha256=measure.MANIFEST,
                camera_sha256=CAMERA, source_sha256=sha256(SOURCE.read_bytes()).hexdigest(),
                receiver=result["receiver"], second_receiver_by_exact_symmetry=result["paired_receiver"],
                neutral_basis=result["basis"],
                booked_actions=list(result["actions"]), identity_and_arrival_weights=list(map(str,result["weights"])),
                complete_source_energy=result["material"].tolist(), real_observable_rank=result["rank"],
                unobserved_real_directions=16-result["rank"],
                arrival_rate_bound_per_action=str(result["rate_bound"]),
                certificate=dict(effect_norm_error_upper=upper(result["effect_error"],10**24),
                                 rational_effect_norm_error_upper=upper(result["rational_effect_error"],10**24),
                                 energy_norm_error_upper=upper(result["energy_error"],10**18),
                                 inverse_contraction_upper=upper(result["rank_contraction"],10**18),
                                 exact_weight_deviation_upper=upper(result["coefficient_error"],10**15)))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--camera", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = receipt(calibration(args.camera))
    if args.verify:
        if result != json.loads(OUTPUT.read_bytes()):
            raise SystemExit("The passive weighing differs from the declared result")
    else:
        OUTPUT.write_bytes((json.dumps(result, indent=2, allow_nan=False)+"\n").encode())
