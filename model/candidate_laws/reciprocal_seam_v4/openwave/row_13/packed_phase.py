"""Signed v4 endpoint comparison for a coherent displacement of the packed nine."""

import argparse
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np

from . import escape, open_tail
from . import verify_packed_phase as proof
from ...research.common_source import motion

OUT = Path(__file__).with_suffix(".json")
TOL = 1e-10
SETTINGS = {"plus": 1, "minus": -1, "plus_i": 1j, "minus_i": -1j}


def close(a, b):
    np.testing.assert_allclose(a, b, atol=TOL, rtol=0, equal_nan=False)


def backwards(layers, stop, readers):
    """Retained physical factors in reverse time, including idle link phases."""
    sites, links, trace = set(readers), set(), []
    for t in reversed(range(stop)):
        layer = layers[t % 4]
        active = {k for k in layer if k in links or sites.intersection((k, k + 1))}
        trace.append((active, links.difference(layer)))
        for k in active:
            sites.update((k, k + 1))
        links.update(active)
    return sum(1 << k for k in links), trace


def schedule():
    spec = proof.inputs()
    guide = motion.route(12, False)
    guide["companion"] = motion.route(13, False)["holders"][0]
    guide["manifest"] = open_tail.f.cuts.s.wiring(False)["manifest"]
    proof.same(guide, spec["guide"])
    layers = guide["layers"]
    masks = [[backwards(layers, n, ends)[0] for ends in ((0,), (11,), (0, 11))]
             for n in range(14)]
    proof.same(masks, spec["bonds_L_R_J"])
    proof.same([len(set(range(j, j + 9)) & set(range(6))) for j in range(4)],
               spec["left_counts"])
    return layers


def prepare(side):
    panel, _ = open_tail.f.panel(side)
    data, _ = open_tail.extension(panel, side)
    words, stride, codes, cuts = data
    signs, det = escape.projection()
    close(signs, panel.signs)
    close(det, panel.det)
    close(det @ det, 1)
    for k in (0, 1, 3, 4):
        close(signs[k] @ det, -det)
    tail = (4, 5, 5) if side == "N" else (5, 4, 4)
    body = [a for b in tail for a in (1, 1, b)]
    proof.require(words.shape == (55440, 12) and np.all(np.sort(words) == sorted(body + [0]*3)),
                  "inventory")
    charges = np.array([0, 1, 1, 1, 0, -3])[words]
    np.testing.assert_array_equal(cuts, charges.cumsum(1) - 3 * (side == "P"))
    proof.require(not cuts[:, -1].any(), "exterior")
    for k in range(11):
        mate = codes.searchsorted(codes + (words[:, k+1] - words[:, k])
                                  * (stride[k] - stride[k+1]))
        np.testing.assert_array_equal(mate[mate], np.arange(len(words)))
        delta = charges[:, k+1] - charges[:, k]
        np.testing.assert_array_equal(cuts[mate, k], cuts[:, k] + delta)
        np.testing.assert_array_equal(delta + delta[mate], 0)
    x = np.zeros((len(words), 5, 8), complex)
    for j in range(4):
        word = [0]*j + body + [0]*(3-j)
        row = codes.searchsorted(word @ stride)
        np.testing.assert_array_equal(words[row], word)
        x[row, :, j] = det
    for j, phase in enumerate(SETTINGS.values(), 4):
        x[:, :, j] = (x[:, :, 0] + phase * x[:, :, 1]) / np.sqrt(2)
    flat = x.reshape(-1, 8)
    close(flat[:, :4].conj().T @ flat[:, :4], np.eye(4))
    close(np.linalg.norm(flat, axis=0), 1)
    return data, signs, x


def masks(words):
    left, right = words[:, 0] != 0, words[:, -1] != 0
    return (~left & ~right, ~left & right, left & ~right, left & right,
            left, right, left & right)


def inspect(x, detectors):
    """Direct arm probabilities and compressed two-column effects."""
    result = {key: [] for key in (*SETTINGS, "mixture", "delta", "effects")}
    for mask in detectors:
        y = x[mask].reshape(-1, 8)
        pair = y[:, :2]
        h = pair.conj().T @ pair
        h01 = h[0, 1]
        mixture = h.trace().real / 2
        result["effects"].append([h[0, 0].real, h[1, 1].real, h01.real, h01.imag])
        result["mixture"].append(mixture)
        arms = np.linalg.norm(y[:, 4:], axis=0)**2
        for (name, phase), value in zip(SETTINGS.items(), arms, strict=True):
            close(value, mixture + (phase * h01).real)
            result[name].append(value)
        close(arms[0] - arms[1], 2 * h01.real)
        close(arms[2] - arms[3], -2 * h01.imag)
        result["delta"].append(arms[0] - arms[1])
    for key in (*SETTINGS, "mixture"):
        p00, p01, p10, p11, left, right, joint = result[key]
        close([p00+p01+p10+p11, p10+p11, p01+p11, p11], [1, left, right, joint])
    return result


def compare(actual, record):
    for name, value in actual.items():
        close(value, np.asarray(record[name]) / proof.UNIT)


def native(side, layers, reference):
    data, signs, launch = prepare(side)
    words, _, _, cuts = data
    detectors = masks(words)
    proof.require(motion.RATE == np.pi / 4, "exchange coefficient")
    phase = np.exp(-1j * (cuts[:, :-1]**2).sum(1) / 108)[:, None, None]
    for law in ("registered", "unpriced", "paused", "omit_incoming"):
        rate = 0 if law == "paused" else motion.RATE
        turns = [(np.eye(5) + s + np.exp(-2j*rate) * (np.eye(5) - s)) / 2 for s in signs]
        # Only the price argument is zeroed. Word permutations and physical
        # prefix cuts for their translated outputs are unchanged.
        priced = (*data[:3], np.zeros_like(cuts)) if law == "unpriced" else data
        with patch.object(motion, "RATE", rate):
            gates = [motion.gate(k, priced, turns) for k in range(11)]
        x = launch.copy()
        for count in range(1, 14):
            if law in ("registered", "paused"):
                x *= phase
            for k in layers[(count - 1) % 4]:
                gates[k](x)
            close(np.linalg.norm(x.reshape(-1, 8), axis=0), 1)
            if law == "paused":
                close(x, launch * phase**count)
            if law == "registered" and count == 9:
                y = x[detectors[-1]].reshape(-1, 8)[:, :4]
                hit = np.linalg.norm(y @ np.array([1, -1, 1j, -1j]) / 2)**2
                close(hit, np.linalg.norm(y)**2 / 4)
                close(hit, reference["parent_joint_9"] / proof.UNIT)
            if law == "registered" and count == 12:
                compare(inspect(x, detectors), reference[law]["at_12"])
        actual = inspect(x, detectors)
        compare(actual, reference[law])
        print(side, law, "L R J contrasts", np.array(actual["delta"][-3:]))


def replay():
    layers = schedule()
    receipt = proof.compute()
    for side in "NP":
        native(side, layers, receipt["predictions"][side])
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    if parser.parse_args().write:
        if OUT.exists():
            raise FileExistsError(OUT)
        receipt = replay()
        with OUT.open("x", encoding="utf-8") as file:
            json.dump(receipt, file, indent=2)
            file.write("\n")
    else:
        proof.same(proof.read(OUT), replay())


if __name__ == "__main__":
    main()
