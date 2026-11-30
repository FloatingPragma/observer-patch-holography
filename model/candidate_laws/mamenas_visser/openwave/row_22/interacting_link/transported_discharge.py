"""Continue the same upper-rung event before the endpoint tags are read."""

from itertools import product

import numpy as np

from ...observer_atlas.smart_batch.records import counts, radius
from . import measure as link


def verify_herald(pair, gateway, meter):
    """Verify the center/reference/cold-port output, including relative phases."""
    expected = np.einsum("mlk,n->mnlk", pair, link.I3[0]).reshape(27, -1)
    for incoming, s, t in product(range(3), link.SIGNS, link.SIGNS):
        initial = np.einsum("m,nlk,w->mnlwk", link.I3[incoming], pair, link.I3[0])
        after = link.booking(initial, (0, 1), s, gateway[s])
        upper = link.booking(after, (1, 3), t, meter[t])[:, :, :, 2, :].reshape(27, -1)
        # Park only the original gateway, leaving the cold-receiver booking active.
        parked = link.booking(initial, (1, 3), t, meter[t])[:, :, :, 2, :]
        np.testing.assert_allclose(parked, 0, atol=2e-13)
        factor = s * t * meter[t][2, 2] * meter[t][0, 0] / 4 if incoming == 2 else 0
        np.testing.assert_allclose(upper, factor * expected, atol=2e-13)


def arrival(source, settings, frames, dial):
    sources, ref, _ = link.route.face_sources(settings, frames, source["sectors"])
    wave, failures = sources["formed"]
    weight = link.face.weight(wave)
    p_face = ref * weight
    first = wave.reshape(3, 3, 3, -1) / np.sqrt(weight)
    moves = link.route.verify_contacts(source["contacts"])
    upper = []
    for word in link.route.SIGNS:
        carried = frames[0]
        for s, move in zip(word, moves, strict=True):
            carried = move[s][0] @ carried
        incoming = link.face.turn(first, (0,), dial.conj().T @ carried)
        upper.append(link.face.weight(incoming[2]))
    return (
        np.array([sum(p for _, p in failures), p_face * (1 - 1 / 16), p_face / 32]),
        p_face / 512,
        upper,
    )


def sign_registers():
    # The supplied resonant switch returns its pointer to zero after each tap.
    registers = {}
    for word in product((0, 1), repeat=3):
        for mode in ("recover", "dump"):
            stock = link.reset.READY
            for minus in word:
                if minus:
                    written = link.reset.shuttle(stock, 0)
                    assert written[2] == 1
                    stock = link.reset.shuttle(written, int(mode == "dump"))
                assert stock[2] == 0
            registers[word, mode] = link.reset.CAPACITY - stock[0]
            assert registers[word, mode] == (sum(word) if mode == "dump" else 0)
    return registers


def switch_net(arms, gap):
    results = []
    for i, seed in enumerate((22651, 22669)):
        rng = np.random.default_rng(seed)
        weight = link.reset.clock(rng, gap)
        switch = link.reset.clock(rng, link.reset.GAP)
        coherent, copied = (arms[arm]["stations"][i] for arm in ("coherent", "copied"))

        def difference(name):
            a, b = coherent[name], copied[name]
            return np.array([a[0] - b[1], a[1] - b[0]])

        gain = difference("weight_rung_interval") * weight["interval"]
        cost = difference("drawn_switch_rungs_interval") * switch["interval"]
        assert min(gain) > 0 and min(cost) > 0
        net = gain - cost[::-1]
        assert 0 < net[0] < (gap - link.reset.GAP) / 8 < net[1]
        results.append(
            dict(
                seed=seed,
                weight_clock=weight,
                switch_clock=switch,
                recover_excess=gain.tolist(),
                dump_excess=net.tolist(),
            )
        )
    return results


def acquire(source, settings, frames, dial, gateway, meter, coherent, copied, law, gap):
    # center 1 couples across its reciprocal gateway to the cold home port 2.
    # home 11 taps port 4. The two cold collectors meet on home seam 2-4.
    assert (4, 11) in settings and (2, 4) in settings
    far = link.register_in_clock((4, 11), 0, dial)
    joint = link.register_in_clock((2, 4), 0, dial)
    before, per_word, upper = arrival(source, settings, frames, dial)
    prefix = [
        [*word, s, t]
        for word in link.route.SIGNS
        for s, t in product(link.SIGNS, repeat=2)
    ]
    base = np.repeat(per_word * np.asarray(upper) / 16, 4)
    registers = sign_registers()
    arms = {}
    for i, (arm, pair) in enumerate(
        (("coherent", coherent), ("copied", copied), ("gateway_parked", coherent))
    ):
        verify_herald(pair, gateway, meter)
        p = law(pair, gateway, far, joint, "coherent")
        bins = np.argwhere(p > 1e-14)
        emission = base if arm != "gateway_parked" else np.zeros_like(base)
        prior = np.r_[before, 16 * per_word - emission.sum(), emission]
        switch = [registers[tuple(row[:3]), "dump"] for row in bins]
        weights = np.array([p[tuple(row)] for row in bins])
        np.testing.assert_allclose(weights.sum(), 1, atol=1e-13)
        labs = []
        for seed in (22637, 22639):
            rng = np.random.default_rng([seed, i])
            starts = 2**42
            bank = counts(rng, prior, starts)
            completed = np.array([counts(rng, weights, int(n)) for n in bank[4:]])
            assert int(bank[:4].sum()) + int(completed.sum()) == starts
            pooled = completed.sum(axis=0)
            accepted = int(pooled.sum())
            lab = dict(
                seed=seed,
                stopped=bank[:4].tolist(),
                prefix_by_output=completed.tolist(),
            )
            if accepted:
                delivered = float(pooled @ bins[:, -1] / accepted)
                switches = float(pooled @ switch / accepted)
                capture = float(pooled @ (bins[:, -1] + bins[:, -2]) / accepted)
                err = radius(accepted)
                assert abs(delivered - (3 / 8 if arm == "coherent" else 1 / 4)) < err
                assert abs(capture - 1 / 2) < err
                lab.update(
                    upper_accepted=accepted,
                    weight_rung_interval=[delivered - err, delivered + err],
                    capture_interval=[capture - err, capture + err],
                    drawn_switch_rungs_interval=[
                        switches - 3 * err,
                        switches + 3 * err,
                    ],
                )
            labs.append(lab)
        arms[arm] = (
            dict(
                herald_per_start=round(float(emission.sum()), 14),
                bins=bins.tolist(),
                weight_per_herald=float(weights @ bins[:, -1]),
                dumped_switch_rungs_per_herald=float(weights @ switch),
                recovered_switch_net_draw_per_herald=0,
                stations=labs,
            )
            if arm != "gateway_parked"
            else dict(herald_per_start=0, bins=bins.tolist(), stations=labs)
        )
    a, b = arms["coherent"], arms["copied"]
    np.testing.assert_allclose(
        a["dumped_switch_rungs_per_herald"] - b["dumped_switch_rungs_per_herald"], 1 / 8
    )
    return dict(
        starts_per_arm_and_station=2**42,
        prefix_order_route_gateway_meter=prefix,
        stopped_order=[
            "reference_or_face",
            "route_stay",
            "link_refused",
            "lower_cold_rung",
        ],
        taps=["center 1 to source 2", "source 11 to source 4"],
        joint="source 2 to source 4",
        negative_sign_rung_radians=link.reset.GAP,
        weight_less_switch_supply_in_clock_units=switch_net(arms, gap),
        arms=arms,
    )
