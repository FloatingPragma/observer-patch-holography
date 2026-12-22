"""Independent high-precision continuation of port directions at prespecified individual addresses."""

from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
import mpmath as mp
from scipy.stats import beta


def formation_endpoints(directory, usb=None):
    data = json.loads((directory / "inputs.json").read_bytes())
    if usb:
        for item, key in (
            ("protocol.json", "protocol_sha256"),
            ("manifest.json", "archive_manifest_sha256"),
        ):
            assert sha256((usb / item).read_bytes()).hexdigest() == data[key]
        metadata = json.loads((usb / "protocol.json").read_bytes())
        assert data["root_neighbors"] == metadata["root_neighbor"]
        assert data["root_reverse_slots"] == metadata["root_reciprocal_slot"]
        files = json.loads((usb / "manifest.json").read_bytes())["files"]
        for lev, endpoints in data["archived_endpoint_bytes"].items():
            key = "L" + lev + ".gates"
            assert data["archive_file_receipts"][key] == files[key]
            with (usb / key).open("rb") as original:
                for idx, measured in endpoints.items():
                    original.seek(3 * int(idx))
                    assert original.read(3) == bytes(measured)
    return {lev: len(v) for lev, v in data["archived_endpoint_bytes"].items()}


def go(directory, precision=172, omit_radial=False):
    proposal = json.loads((directory / "addresses.json").read_bytes())
    src = json.loads((directory / "inputs.json").read_bytes())
    arr = []
    modulus = 3 * 20 * 4**202
    assert int(proposal["population"]) == modulus
    assert proposal["bits"] == modulus.bit_length()
    assert (
        proposal["protocol_sha256"]
        == sha256((directory / "DESIGN.md").read_bytes()).hexdigest()
    )
    assert (
        src["address_ledger_sha256"]
        == sha256((directory / "addresses.json").read_bytes()).hexdigest()
    )
    for r in proposal["draws"]:
        assert len(bytes.fromhex(r["b"])) == (proposal["bits"] + 7) // 8
        original = int(r["b"], 16) & ((1 << proposal["bits"]) - 1)
        accept = r["v"] is not None
        assert accept == (original < modulus)
        if accept:
            assert int(r["v"]) == original
            arr.append(divmod(original, 3))
    assert len(arr) == 32
    arr.extend([(face, k) for face in (4**202 - 1, 0) for k in range(3)])
    with mp.workdps(precision):
        golden = (mp.sqrt(5) + 1) / 2

        def add(v, w):
            return tuple(a + b for a, b in zip(v, w))

        def norm(v):
            return mp.sqrt(mp.fsum(q * q for q in v))

        def unit(v):
            n = norm(v)
            return tuple(q / n for q in v)

        def cross(a, b):
            return (
                a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0],
            )

        def dot(a, b):
            return mp.fsum(x * y for x, y in zip(a, b))

        base = src["geometric_literals"]
        points = [
            unit(
                tuple(x if abs(x) != 2 else (1 if x == 2 else -1) * golden for x in row)
            )
            for row in base["BASE_VERTICES"]
        ]
        triangles = []
        for tpl in base["BASE_FACES"]:
            a, b, c = [points[j] for j in tpl]
            if dot(cross(a, b), c) < 0:
                b, c = c, b
            triangles.append((a, b, c))
        root_n = src["root_neighbors"]
        root_s = src["root_reverse_slots"]

        @lru_cache(None)
        def face(lev, idx):
            if not lev:
                return triangles[idx]
            dad, kind = divmod(idx, 4)
            corners = face(lev - 1, dad)
            if kind == 3:
                return tuple(
                    unit(add(corners[j], corners[(j + 1) % 3])) for j in range(3)
                )
            h = corners[kind]
            return (
                h,
                unit(add(h, corners[(kind + 1) % 3])),
                unit(add(h, corners[(kind + 2) % 3])),
            )

        @lru_cache(None)
        def neighbor(lev, idx, edge):
            if not lev:
                return root_n[idx][edge], root_s[idx][edge]
            dad, k = divmod(idx, 4)
            if k == 3:
                return dad * 4 + (edge + 1) % 3, 1
            if edge == 1:
                return dad * 4 + 3, (k - 1) % 3
            other, back = neighbor(lev - 1, dad, (k + (edge == 2) * 2) % 3)
            return 4 * other + (back + (edge == 0)) % 3, 2 - edge

        @lru_cache(None)
        def center(lev, i):
            x, y, z = face(lev, i)
            return unit(add(x, add(y, z)))

        literal_scores = {}

        @lru_cache(None)
        def slots(lev, i):
            w = center(lev, i)
            ref = (1, 0, 0) if abs(w[2]) > mp.mpf(".9") else (0, 0, 1)
            tx = unit(cross(ref, w))
            ty = cross(w, tx)
            scores = []
            epsilon = mp.mpf("1e-95")
            for k in range(3):
                j, s = neighbor(lev, i, k)
                assert neighbor(lev, j, s) == (i, k)
                target = center(lev, j)
                delta = unit(tuple(b - a for a, b in zip(w, target)))
                oriented = tuple(dot(delta, q) for q in (tx, ty, w))
                if omit_radial:
                    oriented = (*oriented[:2], 0)
                scores.append([dot(v, oriented) for v in points])
            literal_scores[lev, i] = scores
            poss = [
                [k for k, q in enumerate(row) if max(row) - q <= epsilon]
                for row in scores
            ]
            taking = [p[0] for p in poss]
            if all(len(p) == 1 for p in poss) and len(set(taking)) == 3:
                return tuple(frozenset(p) for p in poss)
            # Identify all maximizing distinct triples. A tie outside the requested slot
            # does not prevent classifying a gateway if every maximizer on that slot agrees.
            seq = list(permutations(range(12), 3))
            costs = [sum(scores[j][w[j]] for j in range(3)) for w in seq]
            high = max(costs)
            tied = [w for w, f in zip(seq, costs) if high - f <= epsilon]
            return tuple(frozenset(w[j] for w in tied) for j in range(3))

        anti = src["native_generator_antipodes"]
        answers = {}
        for L in (0, 1, 2, 6, 12, 13, 202):
            groups = []
            margins = {}
            archival = Counter()
            for index, (original, slot) in enumerate(arr):
                idx = original >> (2 * (202 - L))
                j, other = neighbor(L, idx, slot)
                a = slots(L, idx)[slot]
                b = slots(L, j)[other]
                states = {anti[x] == y for x in a for y in b}
                tag = (
                    "uncertain"
                    if len(states) != 1
                    else "silent"
                    if True in states
                    else "active"
                )
                groups.append([tag, sorted(a), sorted(b)])
                if L == 202 and index in (0, 36):
                    margins[index] = []
                    for index_cell, face_slot, possible in (
                        (idx, slot, a),
                        (j, other, b),
                    ):
                        scores = literal_scores[L, index_cell]
                        if len(possible) == 1:
                            chosen = next(iter(possible))
                            seq = [
                                (sum(scores[s][v[s]] for s in range(3)), v)
                                for v in permutations(range(12), 3)
                            ]
                            best = max(s for s, v in seq)
                            rejected = max(s for s, v in seq if v[face_slot] != chosen)
                            margins[index].append(float(best - rejected))

                if L < 202:
                    raw = src["archived_endpoint_bytes"][str(L)][str(idx)][slot]
                    n = src["archived_endpoint_bytes"][str(L)][str(j)][other]
                    assert (raw & 15) == (n >> 4) and (n & 15) == (raw >> 4)
                    label = (
                        "matches_allowed_angular_endpoints"
                        if (raw & 15) in a and (raw >> 4) in b
                        else "materialized_choice_outside_angular"
                    )
                    archival[label] += 1
            ct = Counter(r[0] for r in groups[:32])
            count = ct["silent"]
            bound = 0 if count == 0 else beta.ppf(0.01, count, 33 - count)
            answers[str(L)] = dict(
                random_counts=dict(ct),
                minimum_silent_fraction_one_sided_99=bound,
                archival_compared=dict(archival),
                deterministic_status=[v[0] for v in groups[32:]],
            )
            if L == 202:
                answers[str(L)]["in_ledger_order"] = groups[:32]
                answers[str(L)]["first_gateway_port_margins"] = margins[0]
                answers[str(L)]["corner_ports"] = groups[36]
                answers[str(L)]["fixed_corner_port_margins"] = margins[36]
        return answers


if __name__ == "__main__":
    d = (
        Path(__file__).resolve().parents[3]
        / "gravity_geometry/row28_level/level202_gateway"
    )
    print(json.dumps(go(d), indent=2, sort_keys=True))
