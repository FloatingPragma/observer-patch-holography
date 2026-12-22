"""Independent finite checks for the Mamenas–Visser charge and angular dossiers."""

from fractions import Fraction as Q
import gzip
import hashlib
from itertools import permutations, product
import json
import math
from pathlib import Path
import re

OW = Path(__file__).resolve().parents[2]
RER = OW.parents[3]
QUTRITS = tuple(product(range(3), repeat=4))


def digest(data):
    return hashlib.sha256(data).hexdigest()


def files(row):
    packet = OW / f"row_{row}/submission"
    names = sorted(
        p
        for p in packet.rglob("*")
        if p.is_file()
        and not any(
            x.startswith(".") or x == "__pycache__" for x in p.relative_to(packet).parts
        )
    )
    for manifest, base in (("MANIFEST.sha256", packet), ("SOURCE_FILES.sha256", RER)):
        entries = dict(
            line.split("  ", 1)[::-1]
            for line in (packet / manifest).read_text().splitlines()
        )
        assert all(
            digest((base / path).read_bytes()) == expected_hash
            for path, expected_hash in entries.items()
        )
        if base == packet:
            assert set(entries) == {
                p.relative_to(packet).as_posix() for p in names if p.name != manifest
            }
    expected = {
        f"{letter}{i}"
        for letter, count in zip("ABCDEF", (7, 6, 7, 6, 6, 4))
        for i in range(1, count + 1)
    }
    actual = re.findall(
        r"^\*\*([A-F][1-7])\.", (packet / "CHECKLIST.md").read_text(), re.M
    )
    assert len(actual) == 36 and set(actual) == expected
    assert len((packet / "CELL.md").read_text().split()) <= 65
    body = "".join(
        f"{digest(p.read_bytes())}  {p.relative_to(packet).as_posix()}\n" for p in names
    )
    print(row, digest(body.encode()))
    return packet


def tv(left, right):
    return (
        sum(abs(left.get(k, 0) - right.get(k, 0)) for k in left.keys() | right.keys())
        / 2
    )


def charge(packet, change=False):
    meta = json.loads((packet / "inputs.json").read_bytes())
    bank = json.loads(gzip.decompress((packet / "words.json.gz").read_bytes()))
    for lab in meta["labs"]:
        for setting, expected in lab["results"].items():
            groups = [
                bank[f"{lab['seed']}/{setting}/{stock}"]
                for stock in ("positive", "conjugate")
            ]
            if change and setting == "0/0":
                groups[0][0][1] += 1e-5
                groups[0][1][1] -= 1e-5
            measures = []
            for rows in groups:
                word, linear, circular = {}, {}, {}
                assert sum(a[-2] + a[-1] for a in rows) == meta["shots_per_arm"]
                for code, probability, lin, circ, region, complement, yes, no in rows:
                    key = (code, region, complement)
                    assert key not in word
                    word[key] = probability
                    for output, p in ((linear, lin), (circular, circ)):
                        output[key + (1,)] = p
                        output[key + (0,)] = probability - p
                assert abs(sum(word.values()) - 1) < 5e-10
                measures.append((word, linear, circular))
            values = [tv(a, b) for a, b in zip(*measures)]
            for k, v in zip(("record", "with_linear", "with_circular"), values):
                assert abs(v - expected["TV"][k]) < 2e-10
            circles = [panel[2] for panel in measures]
            event = {
                k
                for k in circles[0].keys() | circles[1].keys()
                if circles[0].get(k, 0) - circles[1].get(k, 0) > 1e-10
            }
            counts = [
                sum(
                    row[6 + bit]
                    for row in block
                    for bit in range(2)
                    if (row[0], row[4], row[5], 1 - bit) in event
                )
                for block in groups
            ]
            expected_event = sum(
                circles[0].get(k, 0) - circles[1].get(k, 0) for k in event
            )
            assert (
                abs((counts[0] - counts[1]) / meta["shots_per_arm"] - expected_event)
                < 0.00410
            )
            if setting == "0/0":
                assert (
                    values[0] < 1e-10 and values[1] < 1e-10 and 0.31 < values[2] < 0.33
                )
                assert all(a[4:6] == [0, 0] for rows in groups for a in rows)
            if setting == "0/1":
                assert all(a[4] + a[5] == 2 for rows in groups for a in rows)
            if setting in ("1/0", "-1/0"):
                assert 0.01 < values[0] < 0.013


def acted(v, e, symmetric):
    """Apply the symmetric projector, or its traceless part, in Cartesian coordinates."""
    out = []
    for x in QUTRITS:
        a, b = x[e : e + 2]
        swapped = x[:e] + (b, a) + x[e + 2 :]
        value = (v[QUTRITS.index(x)] + v[QUTRITS.index(swapped)]) / 2
        if not symmetric and a == b:
            value -= (
                sum(v[QUTRITS.index(x[:e] + (t, t) + x[e + 2 :])] for t in range(3)) / 3
            )
        out.append(value)
    return out


def kernel():
    """Exact nullspace of all three neighboring spin-two effects by sparse elimination."""
    pivots = {}
    for e in range(3):
        for i in range(81):
            row = {
                n: z
                for n, z in enumerate(acted([Q(j == i) for j in range(81)], e, False))
                if z
            }
            while row:
                p = min(row)
                if p not in pivots:
                    pivots[p] = {j: z / row[p] for j, z in row.items()}
                    break
                scale = row[p]
                for j, z in pivots[p].items():
                    value = row.get(j, 0) - scale * z
                    if value:
                        row[j] = value
                    else:
                        row.pop(j, None)
    assert len(pivots) == 77
    basis = []
    for free in sorted(set(range(81)) - pivots.keys()):
        v = [Q(j == free) for j in range(81)]
        for p in sorted(pivots, reverse=True):
            v[p] = -sum(z * v[j] for j, z in pivots[p].items() if j != p)
        assert all(not any(acted(v, e, False)) for e in range(3))
        basis.append(v)
    return basis


def gram(vectors):
    return [[sum(a * b for a, b in zip(x, y)) for y in vectors] for x in vectors]


def determinant(a):
    return sum(
        (-1) ** sum(p[i] > p[j] for i in range(4) for j in range(i + 1, 4))
        * math.prod(a[i][j] for i, j in enumerate(p))
        for p in permutations(range(4))
    )


def angular_identity():
    basis = kernel()
    metric = gram(basis)
    for e, f in ((0, 1), (1, 0), (1, 2), (2, 1)):
        effect = gram([acted(acted(v, e, True), f, False) for v in basis])
        # Five rational evaluations identify this polynomial of degree four exactly.
        for x in map(Q, range(5)):
            pencil = [
                [a - x * b for a, b in zip(arow, brow)]
                for arow, brow in zip(effect, metric)
            ]
            assert (
                determinant(pencil)
                == determinant(metric) * (Q(5, 21) - x) * (Q(1, 6) - x) ** 3
            )


def angular_records(packet, change=False):
    m = json.loads((packet / "inputs.json").read_bytes())
    leaves = m["words"]["leaves_mass_and_verified_probability"]
    p = sum(mass * likelihood for mass, likelihood in leaves.values())
    assert len(leaves) == 81 and abs(p - 0.050844968963) < 1e-10
    for lab in m["labs"]:
        counts = lab["release_counts"]
        assert sum(counts.values()) == m["shots_per_bank"]
        trials = sum(v for k, v in counts.items() if "/" in k)
        positive = sum(v for k, v in counts.items() if k.endswith("/verified"))
        assert abs(positive / trials - p) < 0.0020
        for bank, expected in zip(
            lab["prior_domain_two_contact_banks"], [5 / 21, 1 / 6, 1 / 6, 1 / 6]
        ):
            hits, misses = bank["native"]
            if change:
                hits, misses = 0, hits + misses
            assert hits + misses == m["shots_per_bank"]
            assert abs(hits / (hits + misses) - expected) < 0.001388
            assert bank["spin_two_filter"] == [0, hits + misses]


def interference(packet, change=False):
    meta = json.loads((packet / "inputs.json").read_bytes())
    raw = json.loads(gzip.decompress((packet / "counts.json.gz").read_bytes()))
    for arm, group in meta["results"].items():
        for lab in group["labs"]:
            sample = lab["optical_and_internal_heralds"]
            for t in sample:
                assert sum(t["four_heralds"]) == 2**36
                assert sum(t["two_internal_signs"]) == t["four_heralds"][-1]
            for parity_index, pair in enumerate(meta["internal_parity_order"]):
                settings = raw[f"{arm}/{lab['seed']}/{parity_index}"]
                coeff = 0j
                for k, (u, v) in enumerate(meta["phase_quarters"]):
                    signed = 0
                    n = 0
                    for i, j in product(range(8), repeat=2):
                        grid = settings[k][i][j]
                        if (
                            change
                            and arm == "native"
                            and parity_index == 3
                            and (u + v) % 4 == 0
                        ):
                            grid[0][0] += grid[2][2]
                            grid[2][2] = 0
                        n += sum(sum(g) for g in grid)
                        sign = (-1) ** (i.bit_count() + j.bit_count())
                        signed += sign * grid[2][2]
                    assert n == sample[k]["two_internal_signs"][parity_index]
                    coeff += 4 * ((-1j) ** (u + v)) * signed / n
                assert abs(coeff - complex(*lab["coefficient_XY"][parity_index])) < 2e-9
                predicted = (pair[0] == pair[1]) * {
                    "native": 1,
                    "record": 0,
                    "joint_phase": -1,
                }[arm]
                assert max(abs(coeff.real - predicted), abs(coeff.imag)) < 0.03270


def rotation():
    name = "model/experiments/mamenas_visser_family_measurements/electron_prediction/identity/results.json"
    data = (RER / name).read_bytes()
    manifest = json.loads((OW / "electron_submission/SCIENCE.json").read_bytes())
    assert digest(data) == manifest["source_files_sha256"][name]
    raw = json.loads(data)
    trials = raw["shots_per_bank"]
    for lab in raw["labs"]:
        for sample in lab["rows"]:
            for route, panels in sample["spatial_controls"].items():
                for mode, banks in panels.items():
                    dark = (
                        route == "turn_2pi"
                        and mode in {"scalar_phase", "geometric_spinor"}
                    ) or (
                        route == "perpendicular_commutator"
                        and mode == "geometric_spinor"
                    )
                    for k in (0, 2):
                        x, y = banks[k]["positive_xy"]
                        if mode == "dephased_paths":
                            assert abs(2 * x / trials - 1) <= raw["signed_radius"]
                        else:
                            assert x == (0 if dark else trials)
                        assert abs(2 * y / trials - 1) <= raw["signed_radius"]


def reject(fn, packet):
    try:
        fn(packet, True)
    except AssertionError:
        return
    raise ValueError(f"{fn.__name__} accepted its altered record")


if __name__ == "__main__":
    angular_identity()
    rotation()
    for row, probe in (("01", charge), ("06", angular_records), ("07", interference)):
        cohort = files(row)
        probe(cohort)
        reject(probe, cohort)
    print("All independent checks and three altered-record controls passed.")
