"""Three pure weak rates on sixteen Level 202 bridge paths, with every free field step active."""

from collections import Counter
from cmath import exp
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
import math

import numpy as np
import sympy as sp

from ..release_energy.chart import key
from ..release_energy.survival import certify
from ..weak_reactions.packing import matching, tensor, disjoint_controls
from .fixture import HERE, UPPERS, SEED_PAIRS, cluster_positions, replay, cli

WORDS = list(combinations(range(9), 4))
CHARGED = [UPPERS.index((*w, 9)) for w in WORDS]
NEUTRAL = [UPPERS.index(tuple(i for i in range(9) if i not in w)) for w in WORDS]
SEED = 2026120202
SHOTS = 2**18


def read_field(layout, native):
    # Collapse each fixed-total cluster to its entrance for the common flux.
    # The remaining entries are true bridges by the full distal survey.
    q = Counter({i: 1 for i in layout["colours"]})
    bridge = set()
    for group in layout["clusters"]:
        chain = group["chain"]
        bridge.update(key(x, y) for x, y in zip(chain, chain[1:]))
        q[chain[0]] = -3 if group["kind"] == "single" else -6
    assert sum(q.values()) == 0
    shared = {}
    for x, y in reversed(layout["tree"]):
        shared[key(x, y)] = (1 if y < x else -1) * q[y]
        q[x] += q[y]
    assert q[layout["home"]] == 0 and all(shared[e] == 0 for e in bridge)
    exterior = [shared.get(e, 0) for e in layout["edges"] if e not in bridge]
    assert exterior == native.pop("common")
    energy = F(sum(v * v for v in exterior), 36)
    release = []
    shifted = []
    off = []
    main_count = sum(
        len(g["chain"]) - 1 for g in layout["clusters"] if g["kind"] == "main"
    )
    printed = []
    for w, row in zip(UPPERS, native.pop("measured"), strict=True):
        x = [int(i not in w) for i in range(10)]
        field = []
        for g in layout["clusters"]:
            Q = cluster_positions(x, g["kind"], g["params"])
            assert len(Q) == len(g["chain"])
            assert sum(Q) == (1 if g["kind"] == "single" else 2)
            field.extend(3 * sum(Q[j + 1 :]) for j in range(len(Q) - 1))
        assert field == row["flux"]
        r = sum(t * t for t in field)
        nA = x[0] * x[1] + x[2] * x[3]
        nB = x[5] * x[6] + x[7] * x[8]
        s = x[9]
        assert r == 9 * (
            27
            + 5 * sum(x)
            + 4 * nA
            + 6 * nB
            + 4 * s
            + 4 * s * x[4]
            - 2 * s * sum(x[5:9])
        )
        assert row["slide"] == r - 9 * (x[5] + x[6]) ** 2
        # Four inactive auxiliary pair chains each cost 9. Their single
        # chains have no distal charge with the booking withdrawn.
        assert row["withoutAux"] == sum(v * v for v in field[:main_count]) + 36
        assert all(v in (0, 3, 6) for v in field)
        release.append(F(r, 36))
        shifted.append(F(row["slide"], 36))
        off.append(F(row["withoutAux"], 36))
        printed.append(
            [
                "".join(map(str, w)),
                row["steps"],
                "".join(str(v // 3) for v in field),
                r,
                row["slide"],
                row["withoutAux"],
            ]
        )
    for i, j in zip(CHARGED, NEUTRAL, strict=True):
        assert release[i] == release[j]
    return (
        release,
        shifted,
        off,
        dict(
            bridges=len(bridge),
            common_links=len(exterior),
            common_work_at_loading=str(energy),
            weak_tip_and_twelve_colours_thirds=[-3, 0],
            probe_thirds=[0, -3],
            nine_paired_plus_twenty_four_colours_thirds=[-3, -3],
            probe_with_parent_thirds=[-3, -3],
            wide_roots_and_seventy_five_colours_thirds=0,
            min_load_swaps=min(r[1] for r in printed),
            max_load_swaps=max(r[1] for r in printed),
            header=[
                "uppers",
                "encoding_swaps",
                "bridge_flux_divided_by_three",
                "squared_flux",
                "control_squared_flux",
                "auxiliary_off_squared_flux",
            ],
            measurements=printed,
        ),
    )


def labels(layout, native):
    # Read the signs independently of which tags the field retained.
    columns = []
    for p, arm in zip(layout["permutations"], native["arms"], strict=True):
        result = matching([(p[i], p[j]) for i, j in SEED_PAIRS])
        observed = {tuple(map(int, w[:-1])): v for w, v in arm["image"].items()}
        assert all(w[-1] == "9" for w in arm["image"])
        assert result == observed
        columns.append(sp.Matrix([observed.get(w, 0) for w in WORDS]))
    a, b, c, d, e = columns
    V = sp.Matrix.hstack(a, b + c, d + e)
    norms = V.T * V
    assert norms == sp.diag(16, 24, 24)
    assert all(sum(bool(x) for x in row) <= 1 for row in V.tolist())
    assert disjoint_controls()[9] == [16, 24, 24]
    original = matching([(0, 1), (2, 3)])
    extra = matching([(5, 6), (7, 8)])
    left = {(0, 1): 1, (2, 3): -1, (0, 4): -1, (1, 4): -1, (2, 4): 1, (3, 4): 1}
    right = {(5, 6): 1, (7, 8): -1, (4, 5): -1, (4, 6): -1, (4, 7): 1, (4, 8): 1}
    direct = [tensor(original, extra), tensor(left, extra), tensor(original, right)]
    assert V == sp.Matrix([[v.get(w, 0) for v in direct] for w in WORDS])
    cols = sp.zeros(252, 3)
    for i, j in enumerate(CHARGED):
        cols[j, :] = V[i, :]
    reflected = sp.zeros(252, 3)
    for i, j in enumerate(NEUTRAL):
        reflected[j, :] = V[i, :]
    probe = sp.zeros(252, 3)
    flags = []
    for i, j in native["routes"]:
        index = [
            UPPERS.index(tuple(sorted({i: j, j: i}.get(x, x) for x in w)))
            for w in UPPERS
        ]
        assert all(index[t] == k for k, t in enumerate(index))
        if j == 9:
            probe += cols[index, :]
            continue
        signal = (cols - cols[index, :]) / 2
        diag = norms.inv() * cols.T * signal
        assert diag.is_diagonal() and cols * diag == signal
        assert reflected * diag == (reflected - reflected[index, :]) / 2
        flags.append([int(x) for x in diag.diagonal()])
    assert flags == [[1, 0, 1], [1, 0, 1], [1, 1, 0], [1, 1, 0]]
    assert probe == 4 * cols + reflected
    # Complementation commutes with every swap including the outside probe.
    complement = [
        UPPERS.index(tuple(i for i in range(10) if i not in w)) for w in UPPERS
    ]
    assert probe[complement, :] == 4 * reflected + cols
    assert cols.T * reflected == sp.zeros(3)
    return V, dict(
        odd_flags=flags,
        squared_norms=[int(q) for q in norms.diagonal()],
        bright_launch_probabilities=["1", "3/8", "3/8"],
        bright_probe_opposite_tag_preserved="1/81",
        probe_odd_sum_at_pi_opposite_tag_preserved="1",
        copied_tag_returns=[str(1 / t) for t in norms.diagonal()],
        unpaired_same_weak_weight="1/3",
    )


def audit(V, release, shifted, off):
    rows = list(combinations(range(9), 3))
    L = sp.Matrix([[int(set(t) <= set(w)) for w in WORDS] for t in rows])
    assert L.rank() == 84 and L * V == sp.zeros(84, 3)
    # Sum the decoded whole-path transpositions. The associated odd
    # probabilities read the lowering norm without recording any one word.
    total = np.zeros((126, 126), dtype=int)
    for i, j in combinations(range(9), 2):
        for a, w in enumerate(WORDS):
            b = WORDS.index(tuple(sorted({i: j, j: i}.get(t, t) for t in w)))
            total[b, a] += 1
    assert sp.Matrix(total) - 12 * sp.eye(126) == L.T * L
    # S9 transitivity makes all diagonal entries of the projector equal.
    assert F(126 - L.rows, 126) == F(1, 3)
    rates = [release[i] for i in CHARGED]
    blocks = []
    for rate in sorted(set(rates)):
        ids = [i for i, v in enumerate(rates) if v == rate]
        rank = L[:, ids].rank()
        blocks.append(
            dict(
                bridge_work=str(rate), words=len(ids), rank=rank, kernel=len(ids) - rank
            )
        )
    assert [v["kernel"] for v in blocks] == [1, 1, 1, 0, 0, 0]
    actual = []
    pivots = []
    for v in V.columnspace():
        indices = [i for i, q in enumerate(v) if q]
        pivots.append(indices[0])
        spectrum = set(rates[i] for i in indices)
        assert len(spectrum) == 1
        actual.append(spectrum.pop())
    assert actual == [F(13), F(14), F(29, 2)]
    # One record suffices. Remove one independent column from each known
    # null vector and certify every remaining column of the stack.
    keep = [i for i in range(126) if i not in pivots]
    residual = certify(
        np.array(L[:, keep], dtype=int), [(rates[i] - actual[0]) / 3 for i in keep]
    )
    assert len(keep) == 123

    def control(mapping, energy):
        out = []
        for v in V.columnspace():
            counter = Counter(energy[j] for j, a in zip(mapping, v, strict=True) if a)
            amp = sum(
                n * exp(-1j * float(w * 12 / 3)) for w, n in counter.items()
            ) / sum(counter.values())
            out.append(
                dict(
                    distribution={str(k): v for k, v in sorted(counter.items())},
                    tag_return_after_twelve=round(abs(amp) ** 2, 12),
                )
            )
        return out

    left, right = control(CHARGED, shifted), control(NEUTRAL, shifted)
    assert left[0]["tag_return_after_twelve"] == left[1]["tag_return_after_twelve"] == 1
    assert (
        left[2]["tag_return_after_twelve"] < 1
        and right[2]["tag_return_after_twelve"] < 1
    )
    return actual, dict(
        work_blocks=blocks,
        charged_and_neutral_bridge_work=list(map(str, actual)),
        gap_fraction=str((actual[1] - actual[0]) / (actual[2] - actual[0])),
        one_record_stacked_rank=len(keep),
        removed_upper_words=[WORDS[i] for i in pivots],
        left_inverse_defect_below=residual,
        shorter_56_charged=left,
        shorter_56_neutral=right,
        auxiliary_off_charged=control(CHARGED, off),
        auxiliary_off_neutral=control(NEUTRAL, off),
    )


def detector(V, energy, release):
    # A path selector chooses a normalized source arm. Account for failed
    # two-path preparations and the adjoint copies at the detector.
    shots = []
    rng = np.random.default_rng(SEED)
    p = [F(1), F(3, 8), F(3, 8)]
    for i, j in combinations(range(3), 2):
        herald = 2 / (1 / p[i] + 1 / p[j])
        angle = (energy[j] - energy[i]) / 3
        for wait in (1, 5):
            for phase in (1, 1j):
                factor = abs(1 + phase * exp(-1j * float(angle * wait))) ** 2 / 4
                for sector in CHARGED, NEUTRAL:
                    # Each launch has mutually orthogonal word support.
                    def amplitude(k):
                        v = V[:, k]
                        return sum(
                            complex(q * q / v.dot(v))
                            * exp(-1j * float(release[t] * wait / 3))
                            for q, t in zip(v, sector, strict=True)
                            if q
                        )

                    assert (
                        abs(abs(amplitude(i) + phase * amplitude(j)) ** 2 / 4 - factor)
                        < 1e-13
                    )
                    assert (
                        abs((abs(amplitude(i)) ** 2 + abs(amplitude(j)) ** 2) / 4 - 0.5)
                        < 1e-13
                    )
                target = float(herald) * factor
                shots.append(
                    dict(
                        tags=[i, j],
                        records=wait,
                        phase_per_record=str(angle),
                        quadrature="sin" if phase == 1j else "cos",
                        preparation=str(herald),
                        conditional_bright=round(target, 12),
                        hits=int(rng.binomial(SHOTS, target)),
                    )
                )
        shots.append(
            dict(
                tags=[i, j],
                control="copy arm",
                conditional_bright=float(herald) / 2,
                hits=int(rng.binomial(SHOTS, float(herald) / 2)),
            )
        )
    radius = math.sqrt(math.log(2 * len(shots) / 0.01) / (2 * SHOTS))
    assert all(abs(x["hits"] / SHOTS - x["conditional_bright"]) < radius for x in shots)
    # Resolve all three signed phase differences at one record, allowing
    # for different bright probabilities for the three launch pairs.
    bands = []
    for sample in shots[1::5]:
        h = float(F(sample["preparation"]))
        bands.append((sample["hits"] / SHOTS / h, radius / h))
    assert all(abs(a - b) > c + d for (a, c), (b, d) in combinations(bands, 2))
    return dict(
        shots_per_prepared_sample=SHOTS,
        seed=SEED,
        simultaneous_99_radius=round(radius, 12),
        draws=shots,
    )


def run(args):
    history, layout, native = replay(args)
    release, shifted, off, field = read_field(layout, native)
    V, preparation = labels(layout, native)
    energy, spectrum = audit(V, release, shifted, off)
    meter = detector(V, energy, release)
    # The tree is specified by root, ordered shortest paths and controller
    # paths. Bind all retained geometry to a digest.
    serialized = json.dumps(layout, separators=(",", ":")).encode()
    sizes = {k: len(layout.pop(k)) for k in ("edges", "tree", "words")}
    return dict(
        release=history["release"],
        manifests=history["manifests"],
        digests=history["digests"],
        geometry_sha256=sha256(serialized).hexdigest(),
        sizes=sizes,
        c4=dict(h="1/3", action_unit=18),
        layout=layout,
        collider=native,
        preparation=preparation,
        spectrum=spectrum,
        meter=meter,
        field=field,
    )


if __name__ == "__main__":
    args = cli()
    output = json.dumps(run(args), indent=2) + "\n"
    if args.verify:
        assert output == (HERE / "readings.json").read_text()
        print(
            "Verified nine weak slots, all field words, three rates and their neutral partners."
        )
    else:
        print(output, end="")
