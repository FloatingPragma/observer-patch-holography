"""Recover three patch contrasts and a timed bit from local detections.
Run as a module. The independent Collider replay also checks every sharp probability.
"""

from hashlib import sha256
from itertools import product
from pathlib import Path
import json
import subprocess
import argparse

import numpy as np
from scipy.linalg import expm
from ...dynamics import Sector

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
NAMES = "GABCDEHJKLF"
SEED = 202612161804
COPIES = 2**25
RISK = 0.001
MARGIN = np.sqrt(np.log(2 * 384 / RISK) / (2 * COPIES)) + 1e-10
SIGNALS = "ABCK"
RECEIVE = "GDJ"
HELD = "EHLF"


def read(p):
    return json.loads(p.read_bytes())


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def ids(labels):
    return [NAMES.index(k) for k in labels]


def sources():
    faces = LAW / "openwave/row_27/eleven_faces.json"
    rail = faces.with_name("rail_match.json")
    tag = LAW / "openwave/row_04/rail_tag.json"
    s, t, r = map(read, (faces, rail, tag))
    assert r["inputs"] == dict(eleven_faces=digest(faces), rail_match=digest(rail))
    u = read(HERE / "trits.json")
    assert t["rail_sha256"] == u["signals_sha256"]
    assert u["manifest_sha256"] == s["runs"]["level202-r3000"]
    return s, t, u, r


def geometry(edges, trits):
    path = np.zeros((11, 10))
    for k, (i, j, *_) in enumerate(edges):
        path[j] = path[i]
        path[j, k] = 1
    values = []
    for panel, sign in [("P", 1), ("Q", -1)]:
        u = np.array(trits["outward"][panel])
        m = u[:, :, 1:].sum(axis=2)
        z = sign * (u[:, :, 1] - u[:, :, 2]) / m
        alphabet = np.array([-1, -1 / np.sqrt(5), 1 / np.sqrt(5), 1])
        eps = np.sqrt(2 * np.log(480 / 0.0005) / m)
        lookup = abs(z[:, :, None] - alphabet) < eps[:, :, None]
        assert (lookup.sum(axis=2) == 1).all()
        x = -path @ alphabet[lookup.argmax(axis=2)] / 2
        values.append(x @ x.T)
    np.testing.assert_allclose(*values, atol=1e-12, rtol=0)
    g = values[0]
    v = np.eye(11)[ids(SIGNALS)]
    delta = v[1:] - v[0]
    gram = delta @ g @ delta.T
    assert np.linalg.eigvalsh(gram)[0] > 0.01
    return gram


def replay(s, t, r):
    homes = [s["homes"][k] for k in NAMES]
    e = [(homes[i], homes[j]) for i, j, *_ in sorted(t["edges"], key=lambda z: z[-1])]
    sector = Sector(e, {a: int(a == homes[0]) for a in homes}, [0] * len(e))
    assert sector.exterior[sector.owners.index(homes[0])] == 1
    assert [
        [NAMES[homes.index(e[k][0])] + NAMES[homes.index(e[k][1])] for k in row]
        for row in sector.layers
    ] == r["schedule"]
    loc = [
        next(j for j, w in enumerate(sector.words) if w[sector.owners.index(a)])
        for a in homes
    ]
    U = np.eye(11, dtype=complex)
    traj = []
    for step in range(31):
        if step == 2:
            at_G = U[loc[0], loc[7]]
            reply = np.eye(11)[:, loc[0]] * at_G
        if 2 <= step <= 11:
            if step < 11:
                assert reply[loc[7]] == 0
            else:
                echo = abs(reply[loc[7]]) ** 2
        traj.append(abs(U[np.ix_(loc, loc)].T) ** 2)
        layer = expm(-1j * sector._generator(sector.layers[step % 5]))
        if 2 <= step < 11:
            reply = layer @ reply
        U = layer @ U
    assert echo > 0.03
    return np.stack(traj, axis=1), echo


def counts(rng, transfer, weights):
    probs = weights @ transfer
    return rng.multinomial(COPIES, np.column_stack([probs, 1 - probs.sum(axis=1)]))


def analyse(rng, law):
    fit = law[ids(SIGNALS), 25][:, ids(RECEIVE)]
    target = law[ids(SIGNALS), 30][:, ids(HELD)]
    training = counts(rng, fit, np.eye(4))
    steps = np.array(list(product([-1, 1], repeat=3))) / 16
    truth = np.column_stack([0.25 - steps.sum(axis=1), 0.25 + steps])
    raw = counts(rng, fit, truth)
    reserved = counts(rng, target, truth)
    sham = counts(rng, fit, np.full_like(truth, 0.25))
    assert all((k.sum(axis=1) == COPIES).all() for k in [training, raw, reserved, sham])
    # A separate calibration fixes the order. Decode without using the sign key.
    bank = training[:, :3] / COPIES
    responses = bank[1:] - bank[0]
    inv = np.linalg.inv(responses)
    x = (raw[:, :3] / COPIES - bank[0]) @ inv
    radius = 2 * MARGIN * abs(inv).sum(axis=0)
    assert max(radius) < 1 / 16 and (abs(x - truth[:, 1:]) < radius).all()
    y = np.column_stack([1 - x.sum(axis=1), x])
    assert y.min() > 0
    forecast = y @ target
    errors = abs(forecast - reserved[:, :4] / COPIES)
    fence = MARGIN + 2 * MARGIN * abs(inv @ (target[1:] - target[0])).sum(axis=0)
    assert (errors < fence).all()

    # Every affine map with only two independent readouts has centered rank <=2.
    # Subtract the Frobenius perturbation budget from the third singular value.
    def sigma(k):
        data = k[:, :3] / COPIES
        return np.linalg.svd(data - data.mean(axis=0), compute_uv=False)[2]

    tol = np.sqrt(24) * MARGIN
    assert sigma(raw) > 2 * tol and sigma(sham) < tol
    assert (abs(training[:, :3] / COPIES - fit) < MARGIN).all()
    assert (abs(raw[:, :3] / COPIES - truth @ fit) < MARGIN).all()
    assert (abs(reserved[:, :4] / COPIES - truth @ target) < MARGIN).all()
    return dict(
        preparation=SIGNALS,
        ports=RECEIVE,
        held=HELD,
        marks=[25, 30],
        training=training,
        received=raw,
        withheld=reserved,
        sham=sham,
        decoded=y,
        signs=(x > 0.25).astype(int),
        max_error=abs(y - truth).max(),
        component_bounds=radius,
        predicted=forecast,
        max_forecast_error=errors.max(),
        forecast_bounds=fence,
        sigma3=sigma(raw),
        rank2_lower=sigma(raw) - tol,
        sham_sigma3=sigma(sham),
        noise_norm=tol,
    )


def exterior(rng, law, t, transfer):
    """Hold out two exterior panels at 30. Give each only signed bins."""
    truth = np.array(list(product([-1, 1], repeat=3))) / 16
    mix = np.column_stack([0.25 - truth.sum(axis=1), 0.25 + truth])
    target = law[ids(SIGNALS), 30]
    actual = mix @ target
    inv = np.linalg.inv(
        np.diff(transfer["training"][[0, 1, 0, 2, 0, 3], :3] / COPIES, axis=0)[::2]
    )
    fence = MARGIN + 2 * MARGIN * abs(inv @ (target[1:] - target[0])).sum(axis=0)
    predicted = transfer["decoded"] @ target
    result = {}
    for p in "PQ":
        signed = np.array(t["panels"][p]["held"])[:, 2]
        assert len(set(signed)) == 11
        order = np.argsort(signed)
        counts = rng.multinomial(
            COPIES, (actual / actual.sum(axis=1)[:, None])[:, order]
        )
        y = counts[:, np.argsort(order)] / COPIES
        assert (abs(y - actual) < MARGIN).all() and (abs(y - predicted) < fence).all()
        sigma = np.linalg.svd(y - y.mean(axis=0), compute_uv=False)[2]
        floor = sigma - np.sqrt(88) * MARGIN
        assert floor > 0
        result[p] = dict(
            sorted_bins=signed[order],
            counts=counts,
            miss=abs(y - predicted).max(),
            max_allowance=fence.max(),
            rank_two_lower=floor,
        )
    return result


def timing(rng, law, echo, schedule):
    # Closed G reply to J at 11, outward detection at G at 2, period 5.
    # Removing one local period puts G's launch immediately before the first GA slot.
    # Test the deduced deadline independently with G's fresh bit after setup.
    reached = {"G"}
    for h in range(1, 12):
        reached |= {
            other
            for link in schedule[(h - 1) % 5]
            for a, other in (link, link[::-1])
            if a in reached
        }
        if "J" in reached:
            break
    assert h == 6
    assert law[0, :h, 7].max() == 0
    echo_hits = rng.binomial(COPIES, echo)
    assert abs(echo_hits / COPIES - echo) < MARGIN
    rows = []
    for k in [h - 1, h, 11]:
        p = law[0, k, 7]
        # Fresh equiprobable bits, with independent guesses on all quiet copies.
        distribution = np.array([p / 2, p / 2, (1 - p) / 2, (1 - p) / 2])
        seen = rng.multinomial(COPIES, distribution)
        correct = sum(seen[:3]) / COPIES
        assert abs(correct - (1 + p) / 2) < MARGIN
        rows.append(
            dict(
                stop=k,
                hit0_hit1_quietCorrect_quietWrong=seen,
                hit_rate=p,
                accuracy=correct,
            )
        )
    # Full booked swaps along GA and then AJ saturate this bound on the
    # same schedule only as a supplied relay. They are separate from release.
    wire = []
    for tag in [0, 2, 3]:
        guide = dict.fromkeys(NAMES, 0)
        guide["G"] = tag
        route = []
        for k in range(h):
            for link in schedule[k % 5]:
                if (link, k + 1) in [("GA", 2), ("AJ", 6)]:
                    a, b = link
                    guide[a], guide[b] = guide[b], guide[a]
            route.append(guide["J"])
        assert route == [0] * (h - 1) + [tag]
        wire.append(route)
    return dict(
        relay_zero_two_three=wire,
        sender="G",
        receiver="J",
        outbound_stop=2,
        echo_stop=11,
        echo_success=echo,
        echo_hits=echo_hits,
        first_allowed=h,
        probes=rows,
    )


def run(kernel=None):
    s, t, u, r = sources()
    gram = geometry(t["edges"], u)
    law, echo = replay(s, t, r)
    if kernel:
        observed = np.array(
            json.loads(
                subprocess.check_output(
                    ["node", str(HERE / "collider.mjs"), str(kernel)]
                )
            )
        )
        np.testing.assert_allclose(observed, law, rtol=0, atol=1e-12)
        law = observed
    # Freeze rates before drawing. The rounding contributes less than 1e-10.
    law = np.round(law, 12)
    rng = np.random.default_rng(SEED)
    transfer = analyse(rng, law)
    return dict(
        release=s["release"],
        run="level202-r3000",
        seed=s["seed"],
        shot=s["shot"],
        manifest=s["runs"]["level202-r3000"],
        trits_sha256=digest(HERE / "trits.json"),
        noise_seed=SEED,
        copies=COPIES,
        risk=RISK,
        radius=MARGIN,
        gram=gram,
        volume=np.sqrt(np.linalg.det(gram)) / 6,
        transfer=transfer,
        exterior=exterior(rng, law, t, transfer),
        message=timing(rng, law, echo, r["schedule"]),
    )


def dumps(data):
    def fmt(x):
        if isinstance(x, dict):
            return {k: fmt(v) for k, v in x.items()}
        if isinstance(x, np.ndarray):
            return fmt(x.tolist())
        if isinstance(x, list):
            return list(map(fmt, x))
        if isinstance(x, float):
            return round(float(x), 10)
        return x

    return json.dumps(fmt(data), indent=2) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--kernel", type=Path)
    print(dumps(run(parser.parse_args().kernel)), end="")
