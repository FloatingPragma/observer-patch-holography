"""Colour transmissions and the price of one active exchange on the nine-holder guide."""

import json
from math import pi

import numpy as np

from ...charts import booked_generators
from . import seven_registration as reg

HOMES = "GDHI"
IDS = [reg.KEYS[6], reg.KEYS[3], 1549354375, 1549354418]
COLOUR = booked_generators()[:, :3, :3]
ONE = np.eye(3)
SWAP = np.eye(9).reshape((3,) * 4).swapaxes(0, 1).reshape(9, 9)
ODD = (np.eye(9) - SWAP) / 2
MIXED = ONE / 3
# All launches precede DG. H sends to I on the same schedule.
PATHS = {"GD": "D", "GH": "DH", "GI": "DHI", "DH": "DH", "DI": "DHI", "HI": "DHI"}


def ports():
    data = json.loads(reg.OUT.read_bytes())
    reg.verify(data)
    g = data["records"][-1]
    assert g["offset"] == IDS[0]
    return {
        HOMES[IDS.index(slot["neighbour"])]: slot["opposite"] for slot in g["slots"]
    }


def invariant(p):
    if not 0 <= p <= 1:
        raise ValueError("Odd fraction must be in [0,1]")
    return (1 - p) * (np.eye(9) - ODD) / 6 + p * ODD / 3


def turns(index, angle):
    def rotation(projector):
        x = projector - projector.conj()
        return ONE + 1j * np.sin(angle) * x - 2 * np.sin(angle / 2) ** 2 * (x @ x)

    return {"G": ONE, **{h: rotation(COLOUR[n]) for h, n in index.items()}}


def medium(gh, a):
    """Discard the replaced sender. Keep both GH marginals where appropriate."""
    if a == "G":
        return np.kron(ONE, np.einsum("iaib->ab", gh.reshape((3,) * 4)))
    return np.kron(np.einsum("aibi->ab", gh.reshape((3,) * 4)), ONE)


def channel(gh, a, b, inputs):
    """Propagate the local rays. D,I,G,H indexing. Other sites stay outside or are mixed."""
    if a == "D":
        rho = np.kron(np.kron(inputs, MIXED), gh)
    else:
        new = np.kron(inputs, ONE) if a == "G" else np.kron(ONE, inputs)
        rho = np.kron(np.eye(9) / 9, new @ medium(gh, a))
    rho = rho.reshape((-1,) + (3,) * 8)
    for tip in PATHS[a + b]:
        j = 1 + "DIGH".index(tip)
        # (I + iS) rho (I - iS) / 2
        rho = (rho + 1j * rho.swapaxes(3, j)) / 2
        rho = rho - 1j * rho.swapaxes(7, 4 + j)
    t = 1 + "DIGH".index(b)
    blocks = rho.swapaxes(1, t).swapaxes(5, 4 + t).reshape(-1, 3, 27, 3, 27)
    return np.einsum("biaja->bij", blocks)


def frequencies(gh, a, b, rotation):
    def rays(home):
        r = rotation[home]
        return r @ COLOUR @ r.conj().T

    outputs = channel(gh, a, b, rays(a))
    assert np.allclose(outputs.trace(axis1=1, axis2=2), 1)
    receiver = rays(b)
    plus, minus = [
        float(np.einsum("aji,aij->a", filters, outputs).mean().real)
        for filters in (receiver, receiver.conj())
    ]
    return np.array([plus, minus, 1 - plus - minus])


def full_gain(hits):
    plus, minus, _ = hits
    return (9 * plus + 6 * minus - 5) / 4


def price_fraction(answers):
    """Cancel four unknown endpoint factors on the three-outcome contrasts."""
    a = answers["DH"] * answers["GI"]
    b = answers["DI"] * answers["GH"]
    if a <= 0 or a + b <= 0 or b < -1e-13 * a:
        raise ValueError("Outside the calibrated domain")
    return 2 * a / (3 * (a + b))


def local_reading(gh):
    # On unmarked copies D was independently mixed. Read GH just before their contact.
    at_contact = (gh + medium(gh, "G") / 3) / 2
    both = np.mean(
        [
            np.trace(np.kron(ray, ray) @ at_contact).real
            for ray in [*COLOUR, *(ONE - COLOUR - COLOUR.conj())]
        ]
    )
    return float(1 - 6 * both)


def survey(gh, index):
    settings = [turns(index, t) for t in (0, pi / 2, pi)]
    records, gains = {}, {}
    for ab in PATHS:
        hits = [frequencies(gh, *ab, r) for r in settings]
        raw, quarter, half = (h[0] - h[1] for h in hits)
        mixed = (4 * quarter - half) / 5
        d2 = None if abs(raw) < 1e-12 else (9 - 15 * mixed / raw) / 4
        gains[ab] = full_gain(hits[0])
        records[ab] = {
            "unturned_plus_minus_zero": hits[0].tolist(),
            "unturned_sign": raw,
            "mixed_sign": mixed,
            "squared_distance": d2,
            "full_gain": gains[ab],
        }
    return {
        "local_active_odd": local_reading(gh),
        "from_remote_comparisons": price_fraction(gains),
        "paths": records,
    }


def report():
    index = ports()
    rows = {}
    for name, p in [
        ("0", 0),
        ("1/6", 1 / 6),
        ("1/3", 1 / 3),
        ("1/2", 1 / 2),
        ("2/3", 2 / 3),
        ("1", 1),
    ]:
        rows[name] = survey(invariant(p), index)
    control = np.diag([1, -1, 1])
    return {
        "manifest_sha256": reg.DIGEST,
        "stations": dict(zip(HOMES, IDS, strict=True)),
        "tip_ports": index,
        "reading": "Expected terminal frequencies on fresh copies. Null distance denotes zero visibility.",
        "invariant_initial_odd": rows,
        "same_price_twisted_pair": survey(np.outer(control, control) / 3, index),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
