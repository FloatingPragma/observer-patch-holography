"""Exact joint law of two returned references. No draws and no phase fit."""

from argparse import ArgumentParser
from collections import deque
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
PAIRS = tuple(product(range(5), repeat=2))
A = (0, 0, 1, -1, 0)
B = (0, 0, 0, 1, -1)
BLADES = ((1, -1, 0, 0, 0), (0, 1, -1, 0, 0), A, B)
LAPS = (
    (3, -1),
    (4, 1),
    (4, 3),
    (0, 0),
    (1, 0),
    (0, 1),
    (1, 1),
    (2, 1),
    (3, 1),
    (-3, 1),
    (6, -2),
)
RUN = "20261203-electric-seams-v1"
LEVEL1 = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
LEVEL202 = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"


def require(test, reason):
    if not test:
        raise ValueError(reason)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def circuits(archive):
    small = json.loads((HERE.parent / "exchange_meter/paths.json").read_bytes())
    large = json.loads(
        (HERE.parent / "complete_code_circuit/observations.json").read_bytes()
    )
    edges = json.loads(
        (
            HERE.parent.parent / "row_02/charged_recoil_grating/closed-enrollment.json"
        ).read_bytes()
    )
    require(
        small["level1_manifest_sha256"] == LEVEL1
        and large["manifest_sha256"] == edges["manifest_sha256"] == LEVEL202,
        "wiring sources",
    )
    rings = [small["cycle"], *large["rings"]]
    for ring in large["rings"]:
        for a, b in zip(ring, ring[1:] + ring[:1]):
            require(
                any(
                    x == a and y == b and rank > 0
                    for x, y, _, _, rank, *_ in edges[
                        "oriented_gates_owner_peer_slots_rank_receipts_flux"
                    ]
                ),
                "directed enrollment",
            )
    if archive:
        # Optional raw custody reread of just the named gates.
        import struct

        for j, ring in enumerate(rings):
            folder = archive / ("level202-r7904" if j else "level1")
            require(
                digest(folder / "manifest.json") == (LEVEL202 if j else LEVEL1),
                "manifest",
            )
            mat = folder / "material"
            indices = (
                ring if not j else edges["participant_rows"][10 * (j - 1) : 10 * j]
            )

            def read(name, i, layout):
                size = struct.calcsize(layout)
                with (mat / name).open("rb") as f:
                    f.seek(i * size)
                    return struct.unpack(layout, f.read(size))

            for addr, i, k in zip(ring, indices, indices[1:] + indices[:1]):
                if j:
                    require(
                        read("keys.u64", i, "<Q") == (addr,)
                        and read("core-mask.u8", i, "B") == (1,),
                        "address",
                    )
                s = read("neighbors.u32", i, "<3I").index(k)
                t = read("reverse.u8", i, "3B")[s]
                require(
                    read("neighbors.u32", k, "<3I")[t] == i
                    and read("reverse.u8", k, "3B")[t] == s,
                    "reciprocal slots",
                )
                left, right = (read("rows.u8", row, "48B") for row in (i, k))
                require(left[7] & (1 << s) and right[7] & (1 << t), "enrollment")
                require(
                    left[8 + 2 * s : 10 + 2 * s]
                    == right[8 + 2 * t : 10 + 2 * t]
                    != (0, 0),
                    "rank",
                )
    return rings


def shortest(n, k, m):
    """Breadth first on lifted positions. An edge swaps whoever is at its ends."""
    initial, target = (0, 1), (k * n, 1 + m * n)
    queue = deque([initial])
    prev = {initial: None}
    while queue:
        state = queue.popleft()
        if state == target:
            break
        for edge in range(n):
            dest = tuple(
                x + ((x - edge) % n == 0) - ((x - edge) % n == 1) for x in state
            )
            if dest not in prev:
                prev[dest] = state, edge
                queue.append(dest)
    steps = []
    while prev[state] is not None:
        state, edge = prev[state]
        steps.append(edge)
    return list(reversed(steps))


def sign_law(words, a=A, b=B):
    """Trace links, then contract the product of the two local sign operators."""
    require(len(words) == 25, "all letters")
    corr = 0
    for p, (i, j) in enumerate(PAIRS):
        for r, (s, t) in enumerate(PAIRS):
            if words[p] == words[r]:
                corr -= (a[i] - a[s]) * (b[j] - b[t])
    # Imaginary antisymmetric local signs against real amplitudes have zero means.
    numerators = [625 + x * y * corr for x, y in product((1, -1), repeat=2)]
    require(min(numerators) >= 0 and sum(numerators) == 2500, "joint sign law")
    return corr, numerators


def alternative(n, steps, c, shift=0):
    """A changed electric write on the same occupied and vacant permutation."""
    q = [0] + [c + shift] * 3 + [shift, shift - 1, 2 * shift - 1]
    words = []
    for a, b in PAIRS:
        stock = [a + 1, b + 1] + [0] * (n - 2)
        f = [0] * n
        for i in steps:
            j = (i + 1) % n
            f[i] += q[stock[j]] - q[stock[i]]
            stock[i], stock[j] = stock[j], stock[i]
        require(
            stock == [a + 1, b + 1] + [0] * (n - 2) and len(set(f)) == 1,
            "control route",
        )
        words.append(f[0])
    return words


def spectrum(k, m, c):
    q = (c, c, c, 0, -1)
    return [k * q[i] + m * q[j] for i, j in PAIRS]


def catalogue(k, m):
    """A change of coherence partition requires a root of a nonconstant gap."""
    v, w = spectrum(k, m, 0), spectrum(k, m, 1)
    roots = set()
    for i, j in combinations(range(25), 2):
        base = v[i] - v[j]
        slope = w[i] - w[j] - base
        if slope:
            roots.add(F(-base, slope))
    # Evaluate all real non-roots at one exact representative.
    generic = max(roots, default=0) + 1
    decoder = {str(x): sign_law(spectrum(k, m, x))[0] for x in sorted(roots)}
    decoder["other"] = sign_law(spectrum(k, m, generic))[0]
    return decoder


def infer(corr, decoder):
    candidates = [x for x, value in decoder.items() if value == corr]
    require(len(candidates) == 1 and candidates != ["other"], "ambiguous sign records")
    return F(candidates[0])


def equal_turns(words):
    return [sign_law(words, d, d)[0] for d in BLADES]


def gap_squares(q, d):
    # Independent contraction by oriented charge gaps. A common scale cancels.
    by_gap = {}
    for i, j in PAIRS:
        g = q[i] - q[j]
        by_gap[g] = by_gap.get(g, 0) + d[i] - d[j]
    require(
        sum(g * h for g, h in by_gap.items()) == 10 * sum(x * v for x, v in zip(q, d)),
        "first moment",
    )
    return sum(h * h for h in by_gap.values())


def qualify(colour):
    require(colour[0] == colour[1] == 0 and colour[3] > 0, "colour/weak partition")


def split_test(q):
    words = [q[i] + q[j] for i, j in PAIRS]
    equal = equal_turns(words)
    require(equal == [gap_squares(q, d) for d in BLADES], "same-turn gap calculation")
    return equal


def verify(runs, routes, rings):
    decoder = catalogue(*LAPS[0])
    require(len(runs) == len(rings) * len(LAPS), "route count")
    paired = equal_turns(runs[LAPS.index((1, 1))])
    qualify(paired)
    # Once the equalities and weak difference are resolved, the ratio
    # decoder receives the joint sign expectation alone.
    estimate = infer(sign_law(runs[0])[0], decoder)
    require(estimate == F(1, 3), "weak-only scale mismatch")
    q = [estimate] * 3 + [0, -1]
    require(paired == split_test(q), "shared gap prediction")
    split_controls = []
    for i in (0, 1, 2, 4):
        other = q.copy()
        other[i] = 0
        values = split_test(other)
        require(any(values[:2]) or values[3] == 0, "missed a charge split")
        split_controls.append(dict(zeroed_index=i, self_correlations_over_625=values))
    outcomes = []
    for h, (k, m) in enumerate(LAPS):
        corr, nums = sign_law(spectrum(k, m, estimate))
        for j, ring in enumerate(rings):
            words = runs[j * len(LAPS) + h]
            require(sign_law(words) == (corr, nums), "held sign prediction")
            if (k, m) == (1, 1):
                require(paired == equal_turns(words), "held equalities")
            # Independent source audit after the material prediction.
            require(
                words == [-3 * d for d in spectrum(k, m, estimate)], "sharp field audit"
            )
            n = len(ring)
            require(
                len(routes[n][h])
                == abs(k - m) + abs(n * k - (k - m)) + abs(n * m + (k - m)),
                "contact lower bound",
            )
            if not h:
                require(
                    sign_law([(pair[0], word) for pair, word in zip(PAIRS, words)])[0]
                    == 0,
                    "coherence control",
                )
        outcomes.append(
            dict(
                laps=[k, m],
                correlation_over_625=corr,
                pp_pm_mp_mm_over_2500=nums,
                raw_cycle_words=runs[h],
            )
        )
    controls = {}
    for t in (F(0), F(1, 6), F(-1, 3), F(2, 3), F(1)):
        c = sign_law(spectrum(*LAPS[0], t))[0]
        require(c != outcomes[0]["correlation_over_625"], "alternative matched")
        for n, paths in routes.items():
            require(sign_law(alternative(n, paths[0], t))[0] == c, "changed write")
        controls[str(t)] = c
    for n, paths in routes.items():
        shifted = alternative(n, paths[0], estimate, F(1, 2))
        require(shifted == [F(x, 3) - 1 for x in runs[0]], "offset shift")
        require(sign_law(shifted) == sign_law(runs[0]), "common charge should cancel")
    return dict(
        outcomes=outcomes,
        one_lap_each_same_blade_over_625=paired,
        alternate_spectra=split_controls,
        all_real_ratios_at_3_minus_1_over_625=decoder,
        inferred_relative_colour=str(estimate),
        changed_colour_over_625=controls,
        copied_first_letter_over_625=0,
        half_unit_offset_cycle_change_in_weak_units=-1,
    )


def replay(ldc, archive):
    rings = circuits(archive)
    routes = {
        n: [shortest(n, *laps) for laps in LAPS] for n in sorted(set(map(len, rings)))
    }
    source = LAW / "runs/manifest.json"
    require(
        digest(source)
        == "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a",
        "release",
    )
    contract = LAW / "coupled/table-contract.json"
    require(
        json.loads(contract.read_bytes())["analyzers"][:4]
        == ["00-11", "11-22", "22-33", "33-44"],
        "blades",
    )
    result = json.loads(
        subprocess.check_output(
            ["node", str(HERE / "circuit.mjs"), str(ldc)],
            input=json.dumps(dict(rings=rings, routes=routes)),
            text=True,
        )
    )
    runs = result.pop("runs")
    proof = verify(runs, routes, rings)
    require(result["weak"] == [[0, -3]] * len(rings), "separate vacancy calibration")
    return dict(
        release=RUN,
        manifest_sha256=digest(source),
        level1_manifest_sha256=LEVEL1,
        level202_r7904_manifest_sha256=LEVEL202,
        blade_contract_sha256=digest(contract),
        rings=rings,
        routes_by_size=routes,
        collider=result,
        **proof,
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--ldc", type=Path, default=LAW.parents[3] / "large-defect-collider")
    p.add_argument("--archive", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    result = replay(args.ldc, args.archive)
    body = json.dumps(result, indent=2) + "\n"
    saved = HERE / "readings.json"
    if args.write:
        saved.write_text(body)
    else:
        require(saved.read_text() == body, "saved evidence changed")
    for case in result["outcomes"]:
        print(case["laps"], case["correlation_over_625"], "/ 625")
    print(result["all_real_ratios_at_3_minus_1_over_625"])
