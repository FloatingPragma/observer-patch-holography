"""Independent observer-count audit of the conserved-unit and dark-shell experiments."""

import argparse
import gzip
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path


INPUTS = {
    "row_01/conserved_transport/counts.json.gz": "eda7352531a0b384d657b28b863c9837342dce42802c3fd40b6dc9116e1d81b7",
    "row_06/dark_shell/counts.json.gz": "cf2c116cd7281cd7b0ee6e17283bb2f5a77f30e9ece2e7161f9668b509579ffb",
    "row_06/dark_shell/results.json": "acd8ad48f6ecbb4525ae2dab02cdd29d3b4b2db527c8ff9b7d18aedbdef8ef18",
}


def obtain(root, path):
    data = (root / path).read_bytes()
    if hashlib.sha256(data).hexdigest() != INPUTS[path]:
        raise ValueError(f"Unexpected archived input {path}")
    return json.loads(gzip.decompress(data) if path.endswith(".gz") else data)


def station_heralds(records):
    for lab in records["labs"]:
        bank = next(
            s
            for s in lab["sources"]
            if (s["source"], s["basis"], s["approach"])
            == ("gateway_all", "cartesian", "retained")
        )
        for name in ("fixed", "moving"):
            rows = bank[name]
            assert sum(row[-1] for row in rows) == records["shots"]
            heralds = [r for r in rows if r[0] % 2 == 0 and r[1] == r[2]]
            accepted = sum(r[-1] for r in heralds)
            nonunit = sum(r[-1] for r in heralds if r[5] + r[6] != 2)
            stopped_half = sum(r[-1] for r in heralds if (r[5], r[6]) == (1, 1))
            transit_half = sum(r[-1] for r in heralds if (r[3], r[4]) == (1, 1))
            assert nonunit == stopped_half == 0
            assert (name == "fixed" and transit_half == 0) or (
                name == "moving" and 0.49 < transit_half / accepted < 0.51
            )
            print(
                f"charge {lab['seed']} {name}: accepted {accepted}, nonunit {nonunit}, "
                f"instantaneous halves {stopped_half}, integrated halves {transit_half}"
            )


def offset_challenge(theta):
    # Trace of the six-level antisymmetrizer in each selected output product.
    # A maximally mixed source is chosen so all 36 incident basis pairs enter.
    c, s = math.cos(theta), math.sin(theta)
    right = ((c, s, 0), (-s, c, 0), (0, 0, 1))
    weights = [0.0] * 3
    for i in range(6):
        for j in range(6):
            if i % 3 != j % 3:
                continue
            overlap = right[j % 3][i % 3] if i // 3 == j // 3 else 0.0
            weights[i // 3 + j // 3] += (1 - overlap**2) / 72
    return sum(weights), (weights[0] + weights[2]) / sum(weights)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def shell_coefficients(records, seed, axes, radial_arm, meridional_arm):
    # Equator-adjacent antipodes only. Each signed projection is normalized by
    # its own known geometric factor before taking an unweighted panel mean.
    # 2 labs x 2 source arms x 10 sites x 2 slots x 2 hands = 160 means.
    # For an accepted measurement X in [-1,1], Hoeffding gives this radius
    # conditional on its observed number of admissions. Union bound is 1%.
    projected = []
    for slot, arm in enumerate((radial_arm, meridional_arm)):
        amplitudes, radii = [], []
        for site, r in enumerate(axes):
            c = dot(axes[0], r)
            if abs(c) > 0.99:
                continue
            assert math.isclose(abs(c), 1 / math.sqrt(5), abs_tol=2e-13)
            geometry = (c, math.sqrt(1 - c**2))[slot]
            signed, error = 0.0, 0.0
            for hand in (1, -1):
                groups, h = records[f"{seed}/{arm}/{hand}/{site}/{slot}/local"]
                n = sum(h)
                assert len(h) == 3 and n == groups[-1] and sum(groups) == 2**24
                signed += hand * (h[0] - h[2]) / (2 * n)
                error += math.sqrt(2 * math.log(2 * 160 / 0.01) / n) / 2
            amplitudes.append(signed / geometry)
            radii.append(error / abs(geometry))
        assert len(amplitudes) == 10
        projected.append((sum(amplitudes) / 10, sum(radii) / 10))
    (radial, er), (meridional, et) = projected
    # Uniform z and the normalized point-dipole pattern 3(z.r)r-z have
    # coefficients U+2D and U-D in these two independent projections.
    uniform, dipole = (radial + 2 * meridional) / 3, (radial - meridional) / 3
    du, dd = (er + 2 * et) / 3, (er + et) / 3
    print(
        f"field {seed} {radial_arm}/{meridional_arm}: R {radial:+.6f}, T {meridional:+.6f}, "
        f"U {uniform:+.6f} +/- {du:.6f}, D {dipole:+.6f} +/- {dd:.6f}"
    )
    if meridional_arm == "free":
        assert (
            abs(uniform - 1 / 12) <= du
            and abs(dipole) <= dd
            and abs(dipole - 1 / 24) > dd
        )
    else:
        assert abs(uniform) <= du and abs(dipole - 1 / 24) <= dd and abs(dipole) > dd


def angular(records, seed, hand):
    m = hand % 5
    key = f"{seed}/sequential/{hand}"
    # 5 first bins, each followed by 30x4 first negatives and 5 final bins.
    correct = m * 125 + 120 + m
    rates = []
    for mode in ("material", "which_site"):
        groups, counts = records[f"{key}/{mode}"]
        assert len(counts) == 625 and sum(counts) == groups[-1] and sum(groups) == 2**24
        rates.append(counts[correct] / groups[-1])
        if mode == "material":
            admitted = groups[-1]
    assert rates[0] == 1 and 0.094 < rates[1] < 0.097
    for mode, parity in (("material", 0), ("half_reference", 1)):
        groups, counts = records[f"{seed}/angle/{hand}/{mode}"]
        assert sum(counts[parity::2]) == sum(counts) == groups[-1]
    print(
        f"angular {seed} {hand:+}: same shell {admitted}/{admitted}, "
        f"which-address {rates[1]:.6f}"
    )
    return admitted


def whole_turns(axes):
    # Twofold x and y rotations act both on the labeled sites and on each
    # oriented Cartesian component. This yields the full induced action on
    # individual factors; tensoring them preserves the group identities.
    def material_action(signs):
        action = {}
        for i, axis in enumerate(axes):
            turned = tuple(s * x for s, x in zip(signs, axis))
            targets = [j for j, b in enumerate(axes) if math.dist(b, turned) < 1e-12]
            assert len(targets) == 1
            for component, sign in enumerate(signs):
                action[(i, component)] = ((targets[0], component), sign)
        return action

    x = material_action((1, -1, -1))
    y = material_action((-1, 1, -1))
    for word in ((x, x), (y, y), (x, y, x, y)):
        for start in x:
            point, sign = start, 1
            for turn in word:
                point, local = turn[point]
                sign *= local
            assert (point, sign) == (start, 1)
    print(
        "physical half turns: x², y² and xyxy each give +I on all 36 site-component basis vectors"
    )


def charge_on_shell(geometry):
    # In the common orientation the axial and orthogonal circular stocks may
    # be represented by two orbital basis slots, without changing Pi_1.
    # Compute the OW-01 contact relative to twelve matching axial hosts.
    host = [0] * 12

    def load(word):
        return sum(orbital // 3 for orbital in word)

    for port in range(12):
        shell = host.copy()
        shell[port] = 1
        assert load(shell) - load(host) == 0
        shell[port] = 4
        assert load(shell) - load(host) == 1

    # Place the same excitation in the marked triplet as an alternative input.
    # Conditional on a positive crossed SWAP the native W is I. Endpoint sector
    # records then erase the two distinct occupancy addresses. The unnormalized
    # probability weights remain diagonal and add to the full passage rate.
    coherent = [Fraction(i == 0) for i in range(12)]
    marked = coherent.copy()
    previous = None
    for sweep in range(1, 14):
        for a, b in geometry["edges"]:
            coherent[a] = coherent[b] = (coherent[a] + coherent[b]) / 2
            marked[a] = marked[b] = (marked[a] + marked[b]) / 4
        unmarked = sum(c * c for c in coherent)
        survival = sum(marked)
        if sweep == 12:
            assert Fraction(1, 12) < unmarked < Fraction(84, 1000)
            assert Fraction(2, 10**17) < survival < Fraction(22, 10**18)
            print(
                f"360-contact passage: first triplet {float(unmarked):.12g}, "
                f"marked circular deposit {float(survival):.12g}"
            )
            previous = survival
        if sweep == 13:
            print(
                f"one further forward sweep given 360 positive signs on marked input: "
                f"{float(survival / previous):.10f}"
            )
    print("host-subtracted OW-01 unit on original first-triplet dark shell: 0")


def main(root):
    charge, shell, geometry = [obtain(root, name) for name in INPUTS]
    station_heralds(charge)
    for theta, exposure, false in ((0, 1 / 12, 0), (math.pi / 6, 7 / 72, 1 / 7)):
        total, chance = offset_challenge(theta)
        assert math.isclose(total, exposure, abs_tol=1e-15)
        assert math.isclose(chance, false, abs_tol=1e-15)
        print(
            f"frame error {theta:.6f}: accepted {total:.9f}, nonunit fraction {chance:.9f}"
        )
    positive = 0
    for seed in geometry["seeds"]:
        for radial, meridional in (
            ("free", "free"),
            ("dipole", "dipole"),
            ("free", "dipole"),
        ):
            shell_coefficients(shell, seed, geometry["axes"], radial, meridional)
        for hand in (1, -1):
            positive += angular(shell, seed, hand)
    assert positive == 5_590_969
    whole_turns(geometry["axes"])
    charge_on_shell(geometry)
    # Same C5 character for distinct continuum windings, and an ordinary full turn.
    for step in range(6):
        for j in (1, 6, -4):
            argument = 2 * math.pi * j * step / 5
            reference = 2 * math.pi * step / 5
            assert (
                abs(
                    complex(math.cos(argument), math.sin(argument))
                    - complex(math.cos(reference), math.sin(reference))
                )
                < 2e-14
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "openwave", nargs="?", type=Path, default=Path(__file__).resolve().parents[2]
    )
    main(parser.parse_args().openwave)
