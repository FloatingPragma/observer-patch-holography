"""Vacancy-referenced Ramsey readings of a released Level 202 circuit."""

from fractions import Fraction as Q
from itertools import permutations
import json
from math import atan2, log, sqrt

import numpy as np
from camera import (
    SOURCE,
    T,
    PAIR,
    load_chart,
    prepare_arms,
    first_front,
    signed_incidence,
    launch,
    field,
    need,
    H,
    ACTION,
    hashlib,
    APERTURE_SHA256,
)
from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_29.finite_pulse import (
    sides,
    edge,
)

METER = 75
N = 2**22
SEED = 1557806168


def winding(word, index):
    """Bring the indexed probe to slot zero and the vacancy to slot one."""
    order = list(range(6))
    stages = []
    for target, label in enumerate([index, 5]):
        j = order.index(label)
        while j > target:
            stages.append((j, j - 1))
            order[j], order[j - 1] = order[j - 1], order[j]
            j -= 1
    loop = [(i, (i + 1) % 6) for i in range(6)] + [(i, i + 1) for i in range(4, 0, -1)]
    state = list(word)
    flux = [0] * 6
    for i, j in stages + loop + stages[::-1]:
        moved = swap_term(state[i], state[j])
        if j == (i + 1) % 6:
            flux[i] += moved.flux
        else:
            need(i == j + 1, "Nonlocal staging")
            flux[j] -= moved.flux
        state[i], state[j] = moved.left, moved.right
    need(tuple(state) == word and len(set(flux)) == 1, "Meter did not close")
    return int(flux[0])


def launch_and_read():
    chart, edges, faces, source = load_chart()
    raw = (field.MOUNT / chart["run"] / "manifest.json").read_bytes()
    need(
        hashlib.sha256(raw).hexdigest() == chart["manifest_sha256"]
        and json.loads(raw)["release"] == field.RELEASE,
        "Manifest",
    )
    (birth,) = [g for g in chart["gateways"] if tuple(g[:2]) == SOURCE]
    arms, info = prepare_arms(edges, faces, birth, source)
    rim = faces[METER]
    need(
        PAIR[0] in rim
        and not set(rim).intersection(
            info["positive_route"] + list(info["compensators"])
        ),
        "Independent detector",
    )
    ids = sorted(first_front(faces, source))
    inc = signed_incidence(faces)
    contacts = [e for e in edges if any(i in ids for i, _ in inc.get(e, []))]
    C = np.zeros((len(contacts), len(ids)), dtype=int)
    for j, e in enumerate(contacts):
        for i, s in inc[e]:
            C[j, ids.index(i)] = s
    # Add the balanced meter to the parked arm. Outgoing minus incoming = load.
    word = (1, 2, 3, 4, 5, 0)
    initial = np.array([[int(f.read(*e)) for e in contacts] for f in arms])
    running = 0
    addition = np.zeros(len(contacts), dtype=int)
    for (u, v), stock in zip(sides(rim), word, strict=True):
        running += CHARGE_THIRDS[stock]
        addition[contacts.index(edge(u, v))] = running * (1 if u < v else -1)
    need(running == 0, "Charge balance")
    J = initial[1] - initial[0]
    need(
        np.array_equal(J, 3 * C[:, ids.index(source)])
        and np.array_equal(initial[0] - initial[2], J),
        "Source",
    )
    digest, bank = launch(
        field.COLLIDER,
        contacts,
        [faces[i] for i in ids],
        initial[0] + addition,
        dict(park=J * 0, forward=J, reverse=-J),
        T,
    )
    # Compare with unmodified native camera fields at all six contacts.
    B = Q()
    for t in range(T + 1):
        if t:
            for f in arms:
                f.step()
        turn = Q()
        for u, v in sides(rim):
            i = contacts.index(edge(u, v))
            observed = Q(int(bank["forward"][t, i] - bank["park"][t, i]), 9**t) * (
                1 if u < v else -1
            )
            d = arms[1].read(u, v) - arms[0].read(u, v)
            need(
                observed == d == arms[0].read(u, v) - arms[2].read(u, v),
                "Native arm mismatch",
            )
            need(
                bank["forward"][t, i] + bank["reverse"][t, i] == 2 * bank["park"][t, i],
                "Receiver reversal",
            )
            turn += d
        if t == 1:
            need(B == 0, "Early signal")
        if t == T:
            break
        B -= turn / 3
    k, V = np.linalg.eigh(C.T @ C)
    nu = np.sqrt(k - k * k / 36)
    launch_coord = (nu - 1j * H * k / 2) / np.sqrt(2 * ACTION * nu)
    z = (
        3
        * V[ids.index(source)]
        * launch_coord
        * np.exp(-2j * T * np.arcsin(np.sqrt(k) / 6))
    )
    unit = V[ids.index(METER)] * launch_coord
    need(abs(2 * np.vdot(z, unit).imag + float(B) / ACTION) < 1e-12, "Two phase scales")
    setup = dict(
        run=chart["run"],
        release=field.RELEASE,
        manifest_sha256=chart["manifest_sha256"],
        camera_sha256=APERTURE_SHA256,
        engine_sha256=digest,
        source=source,
        receiver=METER,
        stations=rim,
        comparison=T,
        magnetic_contrast=str(B),
    )
    return setup, B, z, unit, word


def main():
    setup, B, z, unit, word = launch_and_read()
    rng = np.random.default_rng(SEED)
    visibility = np.exp(-2 * np.vdot(z, z).real)
    radius = sqrt(2 * log(2 * 36 / 0.01) / N)

    def observe(s):
        need(abs(s) < 1 + 1e-12, "Unphysical sign")
        n = int(rng.binomial(N, np.clip((1 + s) / 2, 0, 1)))
        m = 2 * n / N - 1
        need(abs(m - s) <= radius, "Pointer bound")
        return dict(plus=n, mean=m, predicted=float(s))

    def probe(n):
        beta = n * unit
        r, phi = 2 * np.vdot(z, beta).real, 2 * np.vdot(z, beta).imag
        gain = np.exp(-np.vdot(beta, beta).real / 2)
        phase = -n * B / ACTION
        need(abs(float(phase) - phi) < 1e-12 and abs(phase) < 1, "Phase wrap")
        odd = gain * (np.cos(phi) - visibility * np.cosh(r)) / (1 - visibility)
        marked = gain * np.cos(phi)
        settings = dict(
            park=gain,
            cos=marked,
            sin=gain * np.sin(phi),
            reverse=-gain * np.sin(phi),
            dark=odd,
            marked=marked,
        )
        readings = {k: observe(s) for k, s in settings.items()}
        x, y = readings["cos"]["mean"], readings["sin"]["mean"]
        need(x > radius, "Phase branch")
        corners = [
            atan2(y + i * radius, x + j * radius) for i in (-1, 1) for j in (-1, 1)
        ]
        need(min(corners) <= phi <= max(corners), "Signed phase")
        return dict(
            loop_shift=n,
            phase=str(phase),
            phase_interval=[min(corners), max(corners)],
            readings=readings,
        )

    data = {
        key: probe(winding(word, i))
        for i, key in enumerate(["red", "green", "blue", "upper"])
    }
    triples = {
        sum(winding((*p, 4, 5, 0), i) for i in range(3))
        for p in permutations((1, 2, 3))
    }
    need(len(triples) == 1, "Which colour copy survived")
    data["determinant"] = probe(triples.pop())
    ref = data["determinant"]
    b = Q(ref["phase"])
    u = Q(data["upper"]["phase"])
    need(b and not u and ref["phase_interval"][0] > 0, "Neutral selection")
    prediction = -b - u
    data["lower"] = probe(winding(word, 4))
    lower = data["lower"]
    need(
        Q(lower["phase"]) == prediction and lower["phase_interval"][1] < 0, "Held lower"
    )
    need(
        all(3 * Q(data[key]["phase"]) == b for key in ("red", "green", "blue")),
        "Colour variation",
    )
    for case in (lower, ref):
        readings = case["readings"]
        need(
            readings["dark"]["mean"] + 2 * radius < readings["marked"]["mean"],
            "Dark control",
        )
    need(
        abs(lower["readings"]["dark"]["mean"] - ref["readings"]["dark"]["mean"])
        < 2 * radius,
        "Parity",
    )
    swapped = (*word[:3], word[4], word[3], word[5])
    check_shift = winding(swapped, 3)
    need(
        check_shift == lower["loop_shift"] != 0 and winding(swapped, 4) == 0,
        "Swapped receiver slots",
    )
    print(
        json.dumps(
            dict(
                **setup,
                seed=SEED,
                per_setting=N,
                radius=radius,
                held_prediction=str(prediction),
                visibility=visibility,
                swapped_upper_slot_phase=str(-check_shift * B / ACTION),
                meters=data
            ),
            indent=2,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
