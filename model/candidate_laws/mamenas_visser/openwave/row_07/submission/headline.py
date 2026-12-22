"""Standard-library two-face permutation and terminal count check."""

import gzip
import hashlib
import json
from itertools import product
from math import prod
from pathlib import Path

HERE = Path(__file__).resolve().parent


def returned_amplitudes(signs):
    """Eight paths from (A,B,vacancy), in units of the projector factor 1/8."""
    found = [[0, 0], [0, 0]]
    for exchange_bits in product((0, 1), repeat=3):
        slots = ["A", "B", "v"]
        amplitude = 1
        for k, ((left, right), apply) in enumerate(
            zip(((0, 2), (0, 1), (1, 2)), exchange_bits, strict=True)
        ):
            if apply:
                slots[left], slots[right] = slots[right], slots[left]
                amplitude *= signs[k]
            if k == 0:
                visited = slots[0] == "v"
        if slots[-1] == "v":
            found[int(visited)][int(slots[0] == "B")] += amplitude
    return found


def check():
    data = json.loads((HERE / "inputs.json").read_bytes())
    raw = gzip.decompress((HERE / "counts.json.gz").read_bytes())
    assert hashlib.sha256(raw).hexdigest() == data["raw_uncompressed_sha256"]
    banks = json.loads(raw)
    signs = [prod(s) for s in data["single_lane_record_order"]]
    # On a returned vacancy each parked lane map is (I+s2*F)/8 and the
    # phase-selected crossed map is product(s)*F/8. Independent sign summation
    # leaves F/8 for a single lane's positive Fourier coefficient.
    for word in product((-1, 1), repeat=3):
        assert returned_amplitudes(word) == [[1, word[1]], [0, prod(word)]]
    assert sum(prod(s) ** 2 for s in product((-1, 1), repeat=3)) == 8
    assert sum(s[1] for s in product((-1, 1), repeat=3)) == 0
    phase = (1, -1j, -1, 1j)
    result = {}
    for arm, rule in (("native", 1), ("record", 0), ("joint_phase", -1)):
        labs = data["results"][arm]["labs"]
        values = []
        for idx, (a, b) in enumerate(data["internal_parity_order"]):
            # Swap both constituents of two normalized Bell dimers.
            v = {(0, 1): 1, (1, 0): a}
            w = {(0, 1): 1, (1, 0): b}
            expected = rule * (sum(v[k] * w[k] for k in v) ** 2) / 4
            assert data["results"][arm]["predicted_XY"][idx] == [expected, 0]
            readings = []
            for lab in labs:
                settings = banks[f"{arm}/{lab['seed']}/{idx}"]
                z = 0j
                for n, (p, q) in enumerate(data["phase_quarters"]):
                    sums = lab["optical_and_internal_heralds"][n]
                    assert sum(sums["four_heralds"]) == data["shots_per_setting"]
                    assert sum(sums["two_internal_signs"]) == sums["four_heralds"][-1]
                    total = sums["two_internal_signs"][idx]
                    bank = settings[n]
                    assert (
                        sum(c for row in bank for item in row for u in item for c in u)
                        == total
                    )
                    z += (
                        4
                        * phase[(p + q) % 4]
                        * sum(
                            signs[i] * signs[j] * bank[i][j][2][2]
                            for i, j in product(range(8), repeat=2)
                        )
                        / total
                    )
                advertised = lab["coefficient_XY"][idx]
                assert (
                    max(abs(z.real - advertised[0]), abs(z.imag - advertised[1])) < 1e-8
                )
                radius = lab["simultaneous_99_radius"][idx]
                assert 0 < radius < 0.033
                assert max(abs(z.real - expected), abs(z.imag)) < radius
                readings.append(round(z.real, 8))
            values.append([a, b, expected, readings])
        result[arm] = values
    print(json.dumps(result))


if __name__ == "__main__":
    check()
