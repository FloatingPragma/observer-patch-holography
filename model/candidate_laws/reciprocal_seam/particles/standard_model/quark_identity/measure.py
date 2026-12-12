"""Reconstruct the algebra of common turns on an occupied pair and its weak centre."""

import json
import subprocess
from argparse import ArgumentParser
from collections import defaultdict
from itertools import permutations, product
from pathlib import Path

import numpy as np
from scipy.linalg import qr

from ....openwave.row_12.closed_components.measure import MANIFESTS, RELEASE, require
from ....openwave.row_13.released_field.complete_sphere import enrollment
from ..quark_channels import sheet
from .certificate import certificate, wedge

HERE = Path(__file__).resolve().parent
TWIN = HERE.parent / "quark_flavour"
METER = HERE.parents[2] / "openwave/row_12/exchange_meter"
WORDS = [()] + [(i,) for i in range(12)] + list(product(range(12), repeat=2))
TOL = 2e-11


def near(x, y, label):
    require(np.allclose(x, y, atol=TOL, rtol=0), label)


def basis():
    eps = np.zeros((3, 3, 3), dtype=int)
    for i, j, k in permutations(range(3)):
        eps[i, j, k] = 1 if (j - i) % 3 == 1 else -1
    return eps


def source(archive, ldc):
    graph = enrollment(archive)
    extra = [str(ldc)] if ldc else []
    col = json.loads(
        subprocess.check_output(["node", str(TWIN / "columns.mjs"), *extra])
    )
    meter = json.loads(
        subprocess.check_output(["node", str(METER / "instrument.mjs"), *extra])
    )
    weak = col["repair"][0][6]
    charge = meter["including_weak_exterior"]
    weak_pairs = np.zeros((2, 2), dtype=int)
    for term in weak:
        i, j = term["left"], term["right"]
        require(
            (i, j) in [(4, 5), (5, 4)] and term["changeThirds"] == charge[i],
            "The same strict branch and local meter",
        )
        weak_pairs[i - 4, j - 4] += term["amplitudeHalves"] ** 2
    require(np.array_equal(weak_pairs, [[0, 2], [2, 0]]), "Exterior probe")
    data = json.loads((TWIN / "readings.json").read_bytes())
    require(
        data["level1_manifest_sha256"] == MANIFESTS["level1"]
        and data["wasm_sha256"] == meter["wasm_sha256"] == col["wasm_sha256"],
        "One law",
    )
    eps = basis()
    tips = np.einsum("abc,ade,bfg,chi->defghi", eps, eps, eps, eps)
    require(np.count_nonzero(tips) == 48, "Six-tip support")
    core = {}
    for name, host in data["preparations"].items():
        twin = host["twin_birth"]
        first, free = host["strict_seam"]
        a, probe = twin["other_strict_seam"]
        require(
            graph.has_edge(first, free) and graph.has_edge(a, probe), "Strict seams"
        )
        slot = host["centres"].index(a)
        i, j = host["colour_pairs"][slot]
        require(set(graph[a]) == {i, j, probe}, "Common neighbours and reference")
        # Undo the pair isometry only for the local coordinates. The other
        # four tips and the outside partner still resolve the input column.
        raw = np.moveaxis(tips, (2 * slot, 2 * slot + 1), (0, 1)).reshape(9, -1)
        projected = eps.reshape(3, 9) @ raw
        require(np.array_equal(eps.reshape(3, 9).T @ projected, 2 * raw), "Odd pair")
        colour = projected @ projected.T
        reduced = np.kron(colour, np.diag(weak_pairs.sum(axis=1)))
        require(
            np.array_equal(6 * reduced, np.trace(reduced) * np.eye(6, dtype=int)),
            "Full support",
        )
        # Both weak alternatives of the other strict birth are present.
        other = next(x for x in host["centres"] if x not in (a, first))
        require(twin["first_tip_to_second"][-1] == other, "Routed partner")
        by_probe = defaultdict(list)
        for b, d in product(weak, repeat=2):
            labels = {first: b["left"], other: b["right"], a: d["left"]}
            cuts = [charge[1] + charge[2] + charge[labels[c]] for c in host["centres"]]
            require(
                sum(cuts) + charge[d["right"]] == 0, "Three cuts and exterior probe"
            )
            by_probe[d["right"]].append(tuple(cuts))
        core[name] = {
            "pair": [i, j],
            "centre": a,
            "probe": probe,
            "cuts_in_raw_units_by_probe": {
                str(p): sorted(set(v)) for p, v in by_probe.items()
            },
        }
    # All signed permutations satisfy the same readings, including the other two colours.
    require(
        charge[1] == charge[2] == charge[3] and len(core) == 4, "Common calibration"
    )
    return {
        "wasm_sha256": col["wasm_sha256"],
        "level1_manifest_sha256": MANIFESTS["level1"],
        "hosts": core,
        "weak_centre_raw": [charge[4], charge[5]],
    }


def pulses(k):
    gates, *_ = sheet()
    block = []
    eps = basis().reshape(3, 9).T / np.sqrt(2)
    for gate in gates:
        raw = np.linalg.matrix_power(gate, k)
        c, w = raw[:3, :3], raw[3:, 3:]
        a = wedge(c)
        near(np.kron(c, c) @ eps, eps @ a, "Full pair receiver")
        near(a, np.linalg.det(c) * c.conj(), "Conjugate colour")
        block.append((a, w))
    return block


def words(block, copy_mid=False):
    # Each input j has a distinct untouched partner. A link keeps the *net*
    # shift. Copying an intermediate weak reading adds another orthogonal record.
    done = []
    for word in WORDS:
        a, w = np.eye(3), np.eye(len(block[0][1]))
        for p in word:
            a, w = block[p][0] @ a, block[p][1] @ w
        if not copy_mid:
            done.append(np.kron(a, w))
        else:
            left = block[word[0]][1] if word else np.eye(2)
            right = block[word[1]][1] if len(word) > 1 else np.eye(2)
            done.append(
                np.stack(
                    [np.kron(a, np.outer(right[:, r], left[r, :])) for r in range(2)]
                )
            )
    return np.stack(done)


def outputs(bank, charges):
    # Final local row, untouched partner index and retained net link shift.
    n = len(bank)
    records = np.zeros((n, 6, 6, 3), dtype=complex)
    shifts = sorted({x - y for x, y in product(charges, repeat=2)})
    for i, j in product(range(6), repeat=2):
        r = shifts.index(charges[i % 2] - charges[j % 2])
        records[:, i, j, r] = bank[:, i, j] / np.sqrt(6)
    return records.reshape(n, -1)


def word_span(bank):
    return int(np.linalg.matrix_rank(bank.reshape(len(bank), -1), tol=1e-9))


def overlaps(x, y):
    return x.conj() @ y.T


def bank_indices(bank):
    # Choose once on the calibration. The fixed list in the receipt is what is
    # measured. Different BLAS pivot ties must not change a replay.
    x = bank.reshape(len(bank), -1)
    _, _, idx = qr(x.T, pivoting=True)
    idx = list(map(int, idx[:36]))
    for _ in range(500):
        co = x @ np.linalg.inv(x[idx])
        i, j = map(int, np.unravel_index(np.abs(co).argmax(), co.shape))
        if abs(co[i, j]) <= 1.000001:
            break
        idx[j] = i
    return sorted(idx)


def audit(k, q, idx):
    block = pulses(k)
    bank = words(block)
    x = outputs(bank, q)
    gram = overlaps(x, x)
    near(
        gram,
        bank.reshape(len(bank), -1).conj() @ bank.reshape(len(bank), -1).T / 6,
        "Sum over final link sectors",
    )
    near(gram.diagonal(), 1, "All final outcomes")
    record = certificate(k, idx)
    record["numerical_ranks"] = [word_span(bank[:i]) for i in (1, 13, len(bank))]
    if idx is None:
        return record
    chosen = bank[idx]
    y = x[idx]
    g = overlaps(y, y)
    gap = float(np.linalg.eigvalsh(g)[0])
    require(gap > 0.01, "Insufficient conditioning")
    run = [np.kron(a, w) for a, w in block]
    up, down = np.diag([1, 0] * 3), np.diag([0, 1] * 3)
    residual = 0.0
    actions = []
    extensions = []
    # Reconstruct each left multiplication from receiver overlaps against
    # the fixed independent panel and check the entire extended return.
    for u in run + [up, down]:
        future = u @ chosen
        z = outputs(future, q)
        h = overlaps(y, z)
        action = np.linalg.solve(g, h)
        near(action.T @ y, z, "Missing extension on a final outcome")
        near(
            action.T @ chosen.reshape(36, -1),
            future.reshape(36, -1),
            "Left multiplication",
        )
        residual = max(residual, float(np.max(np.abs(action.T @ y - z))))
        actions.append(action)
        extensions.append(np.stack([h.real, h.imag], axis=-1))
    require(residual < 1e-11, "Closure residual")
    # Probe records are compared with independent correlations using longer
    # words, outside the Gram panel and its one-call extensions.
    idle = outputs(bank[:1], q)
    v0 = np.linalg.solve(g, overlaps(y, idle)[:, 0])
    longer = [
        (p, (p + 5) % 12, (p + 2) % 12, (p + 7) % 12, (p + 11) % 12) for p in range(12)
    ]
    checks = []
    for test in longer:
        v = v0.copy()
        u = np.eye(6)
        for p in test:
            u = run[p] @ u
            v = actions[p] @ v
        actual = outputs(u[None, :, :], q)
        near(v @ y, actual[0], "Held history")
        h = overlaps(idle, actual)[0, 0]
        near(overlaps(idle, y)[0] @ v, h, "Held fringe")
        checks.append(
            [
                test,
                round(float((1 + h.real) / 2), 10),
                round(float((1 + h.imag) / 2), 10),
            ]
        )
    # Fixed and repeated representations. Omit the centre, freeze its label,
    # or retain a copy halfway between the two letters.
    bare = words([(a, np.ones((1, 1))) for a, _ in block])
    static = np.stack([np.kron(u, np.eye(2)) for u in bare])
    mixed = bank.copy()
    for i, j in product(range(6), repeat=2):
        if i % 2 != j % 2:
            mixed[:, i, j] = 0
    copied = words(block, True).reshape(len(WORDS), -1) / np.sqrt(6)
    copied_gram = overlaps(copied, copied)
    near(copied_gram.diagonal(), 1, "Copied history normalization")
    require(np.max(np.abs(copied_gram - gram)) > 0.1, "Unresolved history")
    for count in [2, 3]:
        repeated = np.stack([np.kron(np.eye(count), u) for u in bank]).reshape(
            len(bank), -1
        )
        near(overlaps(repeated, repeated) / (6 * count), gram, "Family ambiguity")
    # Include the raw complex extension fringes. The unrounded executable
    # calculation defines the equality test. Decimal records are for inspection.
    record["extension_order"] = list(range(12)) + ["upper", "lower"]
    record["extension_re_im_1e10"] = (
        np.rint(np.array(extensions) * 10**10).astype(np.int64).tolist()
    )
    record.update(
        {
            "bank_indices": idx,
            "minimum_eigenvalue": round(gap, 10),
            "sufficient_absolute_error_per_complex_overlap": 0.00025,
            "calibration_gram_re_im": [
                [[round(float(z.real), 9), round(float(z.imag), 9)] for z in row]
                for row in g
            ],
            "closed_on_generators_and_two_charge_filters": True,
            "closure_residual_below": 1e-11,
            "held_word_and_two_plus_probabilities": checks,
            "controls": {
                "bare_colour_rank": word_span(bare),
                "frozen_weak_rank": word_span(static),
                "same_charge_blocks_rank": word_span(mixed),
                "copied_midpoint_rank": word_span(copied),
                "max_copied_gram_change": round(
                    float(np.max(np.abs(copied_gram - gram))), 10
                ),
                "indistinguishable_identical_copies": [1, 2, 3],
            },
        }
    )
    return record


def run(archive, ldc, idx):
    prep = source(archive, ldc)
    q = prep["weak_centre_raw"]
    return {
        "release": RELEASE,
        "preparation": prep,
        "single": audit(1, q, None),
        "repeated": audit(4, q, idx),
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--ldc", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    path = HERE / "algebra.json"
    old = json.loads(path.read_bytes()) if path.exists() else None
    idx = old["repeated"]["bank_indices"] if old else bank_indices(words(pulses(4)))
    result = json.loads(json.dumps(run(args.archive, args.ldc, idx)))
    if args.write:
        # Keep one compact line per extension matrix.
        ext = result["repeated"].pop("extension_re_im_1e10")
        main = json.dumps(result, indent=2)
        body = ",\n".join("      " + json.dumps(x, separators=(",", ":")) for x in ext)
        path.write_text(
            main[:-6]
            + ',\n    "extension_re_im_1e10": [\n'
            + body
            + "\n    ]\n  }\n}\n"
        )
    else:
        require(old == result, "Detector record changed")
    print(result["repeated"]["minimum_eigenvalue"], result["repeated"]["controls"])
