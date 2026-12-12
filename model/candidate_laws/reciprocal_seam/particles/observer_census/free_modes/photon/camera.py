"""Joint sign and single remote electric reading on the scored charge circuit."""

import hashlib
import json
import numpy as np
from echo import HERE, ACTION, H, bank, field, launch, need
from model.candidate_laws.reciprocal_seam.openwave.row_29.camera_pulse import (
    SOURCE,
    load_chart,
    first_front,
    prepare_arms,
    signed_incidence,
    APERTURE_SHA256,
)

PAIR = (1557806168, 1557806192)
T = 13
W = 2.5
SEED = 1557806150


def main():
    camera, edges, faces, source = load_chart()
    run = camera["run"]
    raw = (field.MOUNT / run / "manifest.json").read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    need(
        digest == camera["manifest_sha256"]
        and json.loads(raw)["release"] == field.RELEASE,
        "Release",
    )
    (birth,) = [g for g in camera["gateways"] if tuple(g[:2]) == SOURCE]
    arms, info = prepare_arms(edges, faces, birth, source)
    need(
        not set(PAIR).intersection(info["positive_route"] + list(info["compensators"])),
        "Receiver shares a station",
    )
    connected = sorted(first_front(faces, source))
    need(len(connected) == 103, "Aperture")
    inc = signed_incidence(faces)
    contacts = [e for e in edges if any(i in connected for i, _ in inc.get(e, []))]
    C = np.zeros((len(contacts), len(connected)))
    for j, e in enumerate(contacts):
        for i, s in inc[e]:
            C[j, connected.index(i)] = s
    j = contacts.index(PAIR)
    initial = np.array([[int(f.read(*e)) for e in contacts] for f in arms])
    J = initial[1] - initial[0]
    need(np.array_equal(J, 3 * C[:, connected.index(source)]), "Loop current")
    kernel, replay = launch(
        field.COLLIDER,
        contacts,
        [faces[i] for i in connected],
        initial[0],
        dict(parked=J * 0, forward=J, reverse=-J),
        T,
    )
    k, V = np.linalg.eigh(C.T @ C)
    need(min(k) > 0 and max(k) < 36, "Radiative chart")
    F = C @ V
    nu = np.sqrt(k - k * k / 36)
    theta = 2 * np.arcsin(np.sqrt(k) / 6)
    z = (
        3
        * V[connected.index(source)]
        * (nu - 1j * H * k / 2)
        / np.sqrt(2 * ACTION * nu)
    )
    m = float(np.vdot(z, z).real)
    # Two independent calculations of the launch norm.
    need(
        abs(m - 9 * np.sum(V[connected.index(source)] ** 2 * k / nu) / (2 * ACTION))
        < 1e-12,
        "Norm",
    )
    for t in range(T + 1):
        if t:
            for f in arms:
                f.step()
        for f, key in zip(arms, replay, strict=True):
            need(
                f.read(*PAIR) == -f.read(*PAIR[::-1])
                and f.read(*PAIR) * 9**t == replay[key][t, j],
                "Reciprocal comparison",
            )
        diff = replay["forward"][t] - replay["parked"][t]
        need(np.array_equal(diff, replay["parked"][t] - replay["reverse"][t]), "Sign")
        d = z * np.exp(-1j * t * theta)
        need(
            np.max(
                abs(F @ (np.sqrt(2 * ACTION / nu) * d.real) - diff.astype(float) / 9**t)
            )
            < 1e-11,
            "Classical arm",
        )
    meter = F[j] * np.sqrt(ACTION / (2 * nu))
    sigma = np.linalg.norm(meter)
    a, b = (2 * meter @ d / sigma).real, (2 * meter @ d / sigma).imag
    need(abs(diff[j] / 9**T / sigma - a) < 1e-11, "Meter")
    trials = bank(4 * m, a, b, seed=SEED, w=W)
    upper = trials["M_upper"] / 4
    trials["single_lower"] = upper / np.sinh(upper)
    p = (1 - np.exp(-2 * m)) / 2
    result = dict(
        run=run,
        release=field.RELEASE,
        manifest_sha256=digest,
        aperture_sha256=APERTURE_SHA256,
        engine_sha256=kernel,
        source=info,
        launch_face=source,
        receiver=PAIR,
        comparison=T,
        readings=[str(f.read(*PAIR)) for f in arms],
        vacuum_sigma=sigma,
        cosine_frequency=W,
        real=a,
        imag=b,
        arm_mean=m,
        definite_route_one=m * np.exp(-m),
        dark=p,
        conditional_one=m / np.sinh(m),
        joint_one=m * np.exp(-m),
        trials=trials,
    )
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
