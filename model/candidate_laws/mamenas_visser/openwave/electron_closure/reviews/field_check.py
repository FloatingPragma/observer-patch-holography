"""Independent total-projection and count tests for the charged two-vector experiment."""

import argparse
from gzip import decompress
from hashlib import sha256
import json
from math import cos, isclose, pi, sin, sqrt
from pathlib import Path


def close(a, b, eps=2e-10):
    if abs(a - b) > eps:
        raise ValueError(f"{a} differs from {b} beyond {eps}")


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def cross(a, b):
    return tuple(
        a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]
        for i in range(3)
    )


def step(scalar, vector, axis, angle, *, differential=True, resolve=False):
    # In the m-axis zero space, the CG singlet and triplet are (1,-1,1)/√3 and (1,0,-1)/√2.
    # The m=±1 components are one-dimensional. Each surviving map is a mean of two phases.
    delta = sqrt(3 / 8) * angle if differential else 0
    total = angle / 2 if differential else angle
    t = dot(vector, axis)
    c, mix = cos(delta), -1j * sqrt(2 / 3) * sin(delta)
    new_s = (1 + 2 * c) * scalar / 3 + mix * t
    new_t = mix * scalar + c * t
    transverse = tuple(x - t * y for x, y in zip(vector, axis, strict=True))
    normal = cross(axis, transverse)
    out = tuple(
        new_t * u + cos(delta / 2) * (cos(total) * a + sin(total) * b)
        for u, a, b in zip(axis, transverse, normal, strict=True)
    )
    # A resolved detector leaves only the always-triplet history coherent with the idle arm.
    return (0j if resolve else new_s), out


def path(axis, word, *, differential=True, resolve=False):
    x, y = (1, 0, 0), (0, 1, 0)
    normal = cross(axis, x)
    psi = tuple((a + 1j * b) / sqrt(2) for a, b in zip(x, normal, strict=True))
    s, v = 0j, psi
    for use_y, angle, n in word:
        for _ in range(n):
            s, v = step(
                s,
                v,
                y if use_y else x,
                angle / n,
                differential=differential,
                resolve=resolve,
            )
    signal = dot([a.conjugate() for a in psi], v)
    return signal, abs(s) ** 2 + sum(abs(a) ** 2 for a in v)


def signed_dial(bank, place):
    outcomes = bank["outcomes"]
    accepted = sum(outcomes.values()) - outcomes["preparation refusal"]
    total = sum(
        int(label.split("/")[place]) * n
        for label, n in outcomes.items()
        if label != "preparation refusal"
    )
    return total / accepted, total / sum(bank["source"])


def check(folder):
    results = json.loads((folder / "results.json").read_bytes())
    counts = decompress((folder / "records.json.gz").read_bytes())
    assert sha256(counts).hexdigest() == results["raw_uncompressed_sha256"]
    banks = json.loads(counts)
    assert len(banks) == 80
    for bank in banks.values():
        assert sum(bank["source"]) == 2**20
        assert sum(bank["outcomes"].values()) == sum(bank["source"][-2:])
    axis = results["source_axis"]
    direct = [(False, 2 * pi, 128)]
    comm = [(False, pi, 128), (True, pi, 128), (False, -pi, 128), (True, -pi, 128)]
    for name, word, receipt in (
        ("direct", direct, results["direct_turn_real_imag_survival"]["left"]),
        ("commutator", comm, results["fringe_real_imag_signal_survival"]["left-128"]),
    ):
        signal, probability = path(axis, word)
        close(signal, complex(*receipt[:2]))
        close(probability, receipt[2])
        full, unit = path(axis, word, differential=False)
        close(full, 1)
        close(unit, 1)
        print(name, "addressed", round(signal.real, 9), "whole", round(full.real, 9))
    resolved = path(axis, direct, resolve=True)[0].real
    close(
        resolved,
        (cos(sqrt(3 / 8) * 2 * pi / 128) ** 128 - cos(sqrt(3 / 8) * pi / 128) ** 128)
        / 2,
    )
    print("Resolved intermediate band labels", round(resolved, 9))
    for lab in results["seeds"]:
        for code, expected in (
            ("direct/left/X", -0.988026929537),
            ("fringe/left-128/X", -0.987348873481),
            ("direct/spatial/X", 1),
            ("fringe/spatial/X", 1),
        ):
            b = banks[f"{lab}/{code}"]
            fringe = (b["outcomes"]["bright"] - b["outcomes"]["dark"]) / sum(
                b["source"][-2:]
            )
            close(fringe, expected, 0.011)
            print(lab, code, round(fringe, 6))
        for sensor, place, strength in (("endpoints", -2, 1), ("receiver", -1, 0.5)):
            for treatment, attenuation in (
                ("open", 1),
                ("weak", sqrt(1 - 0.6**2)),
                ("sharp", 0),
            ):
                left, right = [
                    signed_dial(banks[f"{lab}/hand/{hand}/{treatment}/{sensor}"], place)
                    for hand in ("left", "right")
                ]
                observed, original = [(right[i] - left[i]) / 2 for i in range(2)]
                close(observed, 0.816495015251 * strength * attenuation, 0.011)
                print(
                    lab,
                    sensor,
                    treatment,
                    round(observed, 6),
                    "all starts",
                    round(original, 6),
                )
        for phase in ("zero", "half", "quarter", "opposite-quarter"):
            d = banks[f"{lab}/phase/{phase}"]["outcomes"]
            p = [
                sum(
                    n
                    for k, n in d.items()
                    if k != "preparation refusal" and k.split(",")[i] == "1"
                )
                / (sum(d.values()) - d["preparation refusal"])
                for i in range(3)
            ]
            expected_aa = 0.85411585756 if phase in ("zero", "half") else 0.687450227337
            close(p[0], expected_aa, 0.011)
            close(p[1], expected_aa, 0.011)
            close(p[2], 0.500602401957, 0.011)

    # The complete retained instrument needs equal local purities for the exchanged inputs.
    def plus(spectrum):
        return (1 + sum(v * v for v in spectrum)) / 2

    assert isclose(plus([1, 0, 0]) - plus([1 / 3] * 3), 1 / 3)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", type=Path, nargs="?")
    args = parser.parse_args()
    if args.study is None:
        here = Path(__file__).resolve().parent
        choices = (
            here.parents[1] / "row_06/field_readout_closure",
            here.parent
            / "model/candidate_laws/mamenas_visser/openwave/row_06/field_readout_closure",
        )
        args.study = next(p for p in choices if (p / "records.json.gz").is_file())
    check(args.study)
