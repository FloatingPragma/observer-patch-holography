"""Read both cold stores and their joint exchange sign on a single enrolled link."""

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from . import measure as link
from . import transported_discharge


def discharge_meter():
    """Reversible supplied contact to a sharp two-level weight on the pair."""
    empty = np.eye(9)[0]
    minus = (np.eye(9)[1] - np.eye(9)[3]) / np.sqrt(2)
    lower = np.kron(minus, [1, 0])
    raised = np.kron(empty, [0, 1])
    delta = lower - raised
    gate = np.eye(18) - np.outer(delta, delta)
    energies = np.diag([a + b + c for a, b, c in np.ndindex(3, 3, 2)])
    np.testing.assert_allclose(gate.T @ gate, np.eye(18), atol=1e-14)
    np.testing.assert_allclose(gate @ energies, energies @ gate)
    np.testing.assert_allclose(gate @ lower, raised, atol=1e-14)
    plus = np.kron((np.eye(9)[1] + np.eye(9)[3]) / np.sqrt(2), [1, 0])
    np.testing.assert_allclose(gate @ plus, plus, atol=1e-14)
    return gate


def law(pair, near, far, joint, mode):
    # Axes are the two donors, near cold store, far cold store, copied label.
    wave = np.einsum("abk,c,d->abcdk", pair, link.I3[0], link.I3[0])
    result = np.zeros((2, 2, 2, 2, 2, 2))
    meter = discharge_meter()
    for i, s in enumerate(link.SIGNS):
        for j, t in enumerate(link.SIGNS):
            tapped = link.booking(wave, (0, 2), s, near[s])
            tapped = link.booking(tapped, (1, 3), t, far[t])
            if mode == "receiver_levels_copied":
                tags = np.eye(9).reshape(3, 3, 9)
                tapped = np.einsum("abcdk,cdf->abcdkf", tapped, tags).reshape(
                    3, 3, 3, 3, -1
                )
            for k, v in enumerate(link.SIGNS):
                read = link.booking(tapped, (2, 3), v, joint[v])
                if mode == "joint_parked":
                    read = tapped if k == 0 else 0 * tapped
                elif mode == "taps_parked":
                    read = (
                        link.booking(wave, (2, 3), v, joint[v])
                        if i == j == 0
                        else 0 * wave
                    )
                # In the parked arm the joint selector and the discharge are both idle.
                appended = np.einsum("abcdk,e->abcdek", read, [1, 0])
                if mode != "joint_parked":
                    appended = np.einsum(
                        "uv,abvk->abuk", meter, appended.reshape(3, 3, 18, -1)
                    ).reshape(appended.shape)
                for a, b, c, d, w in np.ndindex(3, 3, 3, 3, 2):
                    line = appended[a, b, c, d, w]
                    weight = float(np.vdot(line, line).real)
                    if weight > 1e-25:
                        assert a + b + c + d + w == 1
                        result[i, j, k, a + b, c + d, w] += weight
    np.testing.assert_allclose(result.sum(), 1)
    return result


def acquire():
    source, settings, frames, _, _ = link.route.booking_records()
    dial, gap, gateway, near, prep = link.clock_and_bookings(source, settings)
    _, _, admission = link.enrolled_link(prep)
    # Physical clock frame at both ends. Undoing the reference observer's
    # display convention is essential for counting the sum of the two rungs.
    entrance = np.outer(link.I3[0], link.I3[1])
    pair = link.booking(entrance, (0, 1), -1, prep[-1]) / np.sqrt(admission)
    coherent = pair[..., None]
    copied = coherent * np.eye(3)[None, :, :]
    for side in (0, 1):
        a = np.moveaxis(coherent, side, 0).reshape(3, -1)
        b = np.moveaxis(copied, side, 0).reshape(3, -1)
        np.testing.assert_allclose(a @ a.conj().T, b @ b.conj().T, atol=2e-13)
    far_edge, joint_edge = (4, 11), (3, 4)
    assert far_edge in settings and joint_edge in settings
    far = link.register_in_clock(far_edge, 0, dial)
    joint = link.register_in_clock(joint_edge, 0, dial)
    arms = {}
    for case, root in (
        ("coherent", coherent),
        ("copied", copied),
        ("joint_parked", coherent),
        ("taps_parked", coherent),
        ("receiver_levels_copied", coherent),
    ):
        p = law(root, near, far, joint, case)
        draws = []
        for seed in (22601, 22613):
            rng = np.random.default_rng([seed, len(arms)])
            total = 2**21
            ready = int(rng.binomial(total, admission))
            bank = counts(rng, p, ready)
            error = radius(ready)
            captured = (bank[:, :, :, :, 1, :].sum() + bank[..., 1].sum()) / ready
            weight = bank[..., 1].sum() / ready
            draws.append(
                dict(
                    seed=seed,
                    refused=total - ready,
                    counts=bank.tolist(),
                    weight_interval=[weight - error, weight + error],
                    capture_interval=[captured - error, captured + error],
                    conditional_probability_radius=radius(ready),
                )
            )
            np.testing.assert_allclose(bank.sum() / ready, 1)
            assert np.max(abs(bank / ready - p)) <= radius(ready)
        arms[case] = dict(
            law=p.round(13).tolist(),
            stations=draws,
            captured_rung=float(p[:, :, :, :, 1, :].sum() + p[..., 1].sum()),
            raised_weight=float(p[..., 1].sum()),
        )
    assert (
        abs(arms["coherent"]["captured_rung"] - arms["copied"]["captured_rung"]) < 1e-12
    )
    for a, b in zip(
        arms["coherent"]["stations"], arms["copied"]["stations"], strict=True
    ):
        assert a["weight_interval"][0] > b["weight_interval"][1]
        for bank in (a, b):
            assert bank["capture_interval"][0] < 0.5 < bank["capture_interval"][1]
    for case, expected in (
        ("coherent", 3 / 8),
        ("copied", 1 / 4),
        ("joint_parked", 0),
        ("taps_parked", 0),
        ("receiver_levels_copied", 1 / 4),
    ):
        np.testing.assert_allclose(arms[case]["raised_weight"], expected, atol=2e-13)
    return dict(
        source_link_sha256=digest(link.RECEIPT),
        source_owner=source["owner"],
        center_owner=source["center"],
        transported=transported_discharge.acquire(
            source, settings, frames, dial, gateway, near, coherent, copied, law, gap
        ),
        sweep=source["sweep"],
        contact_settings=[
            [2, 11, 0],
            [2, 3, settings[2, 3]],
            [*far_edge, 0],
            [*joint_edge, 0],
        ],
        gap_radians=round(gap, 12),
        starts_per_station=2**21,
        axes=[
            "near_sign",
            "far_sign",
            "joint_sign",
            "remaining_donor_rungs",
            "residual_cold_store_rungs",
            "weight_rungs",
        ],
        sign_order=["plus", "minus"],
        arms=arms,
    )
