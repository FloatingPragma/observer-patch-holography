"""Independently verify frozen detector records with the Python standard library."""

import argparse
import hashlib
import heapq
import json
import math
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE / name).read_bytes())


def require(condition, message):
    if not condition:
        raise ValueError(message)


def close(a, b, tol=3e-11):
    return math.isclose(a, b, rel_tol=tol, abs_tol=tol)


def cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def polyhedron(lengths):
    # Calculate every triangle from independent Cartesian coordinates, without
    # the acquisition's cap replacement expression or a convex-hull library.
    first, second, middle = lengths
    r = middle / (2 * math.sin(math.pi / 5))
    h = math.sqrt(middle**2 - (2 * r * math.sin(math.pi / 10)) ** 2) / 2

    def ring(offset, z):
        return [
            (
                r * math.cos(i * 2 * math.pi / 5 + offset),
                r * math.sin(i * 2 * math.pi / 5 + offset),
                z,
            )
            for i in range(5)
        ]

    top = ring(0, h)
    lower = ring(math.pi / 5, -h)
    tip = (0.0, 0.0, h + math.sqrt(first**2 - r * r))
    base = (0.0, 0.0, -h - math.sqrt(second**2 - r * r))
    area = volume = 0.0
    for i in range(5):
        j = (i + 1) % 5
        facets = (
            (tip, top[i], top[j]),
            (base, lower[i], lower[j]),
            (top[i], top[j], lower[i]),
            (lower[i], lower[j], top[j]),
        )
        for a, b, c in facets:
            ab = tuple(y - x for x, y in zip(a, b))
            ac = tuple(y - x for x, y in zip(a, c))
            area += math.hypot(*cross(ab, ac)) / 2
            volume += abs(sum(x * y for x, y in zip(a, cross(b, c)))) / 6
    return area, volume


def probabilities(s, t):
    x = [s / 3] * 3 + [(1 - s) / 3] * 3
    y = [t / 3] * 3 + [(1 - t) / 3] * 3
    pairs = ((x, x), (y, y), (x, y))
    odds = [(1 - sum(a * b for a, b in zip(left, right))) / 2 for left, right in pairs]
    words = [
        math.prod(q if bit == "1" else 1 - q for bit, q in zip(f"{v:03b}", odds))
        for v in range(8)
    ]
    return words, sum(words[i] for i in (1, 3, 5))


def lengths(s, t, b):
    return tuple(0.5 / probabilities(p, q)[1] for p, q in ((s, b), (t, b), (b, b)))


def entropy(counts):
    total = sum(counts)
    return -sum((h / total) * math.log(h / total) for h in counts if h)


def matched_area_from_counts(groups, reference_volume):
    intervals = []
    for successes, ticks, n in groups:
        r = math.sqrt(math.log(2 * 32768 / 0.01) / (2 * n))
        f = successes / n
        g = ticks / n
        intervals.append(((g - r) / (f + r), (g + r) / (f - r)))
    middle_low, middle_high = intervals[2]
    ratios = [(low / middle_high, high / middle_low) for low, high in intervals[:2]]
    small = polyhedron([q[0] for q in ratios] + [1.0])
    large = polyhedron([q[1] for q in ratios] + [1.0])
    radius = 1 / (2 * math.sin(math.pi / 5))
    base_area = 2.5 * radius**2 * math.sin(2 * math.pi / 5)
    for u, v in ratios:
        # dA/dL and dV/dL decrease in each polar L with M=1, whereas
        # total A,V increase. Enclose the normalized shape derivative on
        # the entire count box to select its extremal corners.
        largest_dA = 2.5 * u / math.sqrt(u * u - 0.25)
        smallest_dV = base_area * v / (3 * math.sqrt(v * v - radius**2))
        require(
            largest_dA - 2 * small[0] * smallest_dV / (3 * large[1]) < -1e-4,
            "sign of shape derivative throughout count box",
        )

    def normalized(pair):
        return pair[0] * (reference_volume / pair[1]) ** (2 / 3)

    return normalized(large) - 1e-10, normalized(small) + 1e-10


def clock():
    data = read("full-clock.json")
    material = read("matched-material.json")
    n = data["opportunities"]
    require(n == 2**39 and material["shots"] == 2**28, "acquisition exposures")
    edges = data["edges"]
    reference_volume = polyhedron(lengths(0.25, 0.25, 0.5))[1]
    risk = math.sqrt(math.log(2 * 32768 / 0.01) / (2 * n))
    material_radius = math.sqrt(math.log(2 * 32768 / 0.01) / (2 * material["shots"]))
    nearest = {}
    matched_areas = {}
    for panel, mat in zip(data["panels"], material["panels"], strict=True):
        tag = (panel["name"], panel["t"])
        require(tag == (mat["name"], mat["t"]), "stock panel mismatch")
        s, t, b = panel["pole0"], panel["pole3"], panel["belt"]
        sites = [b] * 12
        sites[0], sites[3] = s, t
        groups = [[0, 0, 0] for _ in range(3)]
        for edge, word, ticks in zip(
            edges, panel["sign_words"], panel["independent_ticks"], strict=True
        ):
            probs, activation = probabilities(*(sites[v] for v in edge))
            require(
                sum(word) == n and all(isinstance(x, int) and x >= 0 for x in word),
                "word totals",
            )
            require(
                0 <= ticks <= n and abs(ticks / n - 0.5) <= risk, "fair clock counts"
            )
            require(
                all(abs(c / n - p) < risk for c, p in zip(word, probs)),
                "three-sign frequencies",
            )
            require(
                abs(sum(word[i] for i in (1, 3, 5)) / n - activation) < risk,
                "activation mismatch",
            )
            target = groups[0 if 0 in edge else 1 if 3 in edge else 2]
            target[0] += sum(word[i] for i in (1, 3, 5))
            target[1] += ticks
            target[2] += n
        dist = lengths(s, t, b)
        area, volume = polyhedron(dist)
        require(
            all(close(x, y) for x, y in zip(dist, panel["model_ranges"])),
            "model ranges",
        )
        require(
            close(area, panel["model_area"]) and close(volume, panel["model_volume"]),
            "twenty-face geometry",
        )
        for key, value in (
            ("area_joint_99", area),
            ("volume_joint_99", volume),
            ("scaled_area_joint_99", area * (reference_volume / volume) ** (2 / 3)),
        ):
            lo, hi = panel[key]
            require(lo <= value <= hi, key)
        if tag[0] == "unscaled_volume":
            matched_areas[tag[1]] = matched_area_from_counts(groups, reference_volume)
            require(
                abs(volume - reference_volume) < 2e-12,
                "volume drift on actually matched path",
            )
            lo, hi = panel["root"]["endpoints"]
            denom = panel["root"]["denominator"]
            differences = [
                polyhedron(lengths(s, t, side / denom))[1] - reference_volume
                for side in (lo, hi)
            ]
            require(differences[0] > 0 > differences[1], "matched root bracket")
        observed = sum(entropy(bank["six"]) for bank in mat["banks"])
        require(close(observed, mat["entropy"]), "six-line observer entropy")
        half_width = 0.0
        for bank, odds in zip(mat["banks"], sites, strict=True):
            shots = material["shots"]
            require(
                sum(bank["six"]) == bank["first"] + bank["second"] == shots,
                "material totals",
            )
            frequencies = [k / shots for k in bank["six"]]
            expected = [odds / 3] * 3 + [(1 - odds) / 3] * 3
            require(
                max(abs(a - b) for a, b in zip(frequencies, expected))
                <= material_radius,
                "native readout",
            )
            half_width += 3 * material_radius * math.log(
                max(frequencies) / min(frequencies)
            ) + 6 * material_radius**2 / min(frequencies)
        nearest[tag] = (observed, half_width)

    def volume(s, b):
        return polyhedron(lengths(s, s, b))[1]

    def reduced(s):
        area, vol = polyhedron(lengths(s, 0.25, 0.5))
        return area * (reference_volume / vol) ** (2 / 3)

    e = 2e-5

    def dc(f, x):
        return (f(x + e) - f(x - e)) / (2 * e)

    dVb = dc(lambda b: volume(0.25, b), 0.5)
    compensation = -dc(lambda s: volume(s, 0.5), 0.25) / dVb
    dA = dc(reduced, 0.25)
    price = -math.log(3) / dA
    rates = [
        dc(lambda t: lengths(0.25 + t, 0.25 + t, 0.5 + t * compensation)[j], 0.0)
        for j in range(3)
    ]
    fa = data["differential"]
    require(
        close(compensation, sum(fa["unscaled_volume_belt_compensation"]) / 2, 1e-7)
        and close(price, sum(fa["ordinary_restricted_price"]) / 2, 1e-7),
        "ordinary linearization",
    )
    require(max(map(abs, rates)) < 1e-7 and abs(dVb) > 1, "fixed-volume tangent")
    for h in (1 / 64, 1 / 32):
        high, high_width = nearest[("unscaled_volume", h)]
        low, low_width = nearest[("unscaled_volume", -h)]
        value = (high - low) / (2 * h)
        width = (high_width + low_width) / (2 * h)
        reported = material["secants"][str(h)]
        require(
            close(value, reported["entropy"])
            and close(value - width, reported["entropy_99"][0])
            and value - width > 2,
            "entropy secant from measured six-line records",
        )
        print(
            f"Matched t=±{h:g}: measured entropy slope {value:.6f} [{value - width:.6f}, {value + width:.6f}]."
        )
        al, ah = matched_areas[-h]
        bl, bh = matched_areas[h]
        a_low, a_high = (bl - ah) / (2 * h), (bh - al) / (2 * h)
        require(
            (a_low > 0 if h == 1 / 32 else a_low < 0 < a_high), "held finite area sign"
        )
        print(
            f"Observed-area slope from independent count-box corners [{a_low:.7f}, {a_high:.7f}]."
        )
    print(
        f"Ordinary uniform-rescaling price {price:.6f}; measured-volume belt slope {compensation:.8f}."
    )
    print(
        "On the latter tangent all edge derivatives vanish and material entropy rises by 2 log 3."
    )


def shortest(edges, weights, partner):
    graph = [[] for _ in range(12)]
    for (a, b), w in zip(edges, weights, strict=True):
        graph[a].append((b, w))
        graph[b].append((a, w))
    queue = [(0.0, 0)]
    visited = set()
    while queue:
        dist, i = heapq.heappop(queue)
        if i == partner:
            return dist
        if i in visited:
            continue
        visited.add(i)
        for j, edge in graph[i]:
            if j not in visited:
                heapq.heappush(queue, (dist + edge, j))
    raise ValueError("disconnected graph")


def tags():
    data = read("two-tags.json")
    edges = data["edges"]
    n = data["n"]
    require(n == 8192 and len(edges) == 30, "release exposures")
    capture = []
    for panel in data["panels"]:
        j = panel["partner"]
        fixed = (0, j)
        control = panel["exchange_control"]
        model = [1.5 if (a in fixed) == (b in fixed) else 1.0 for a, b in edges]
        prediction = shortest(edges, model, j)
        require(
            prediction == [1.5, 2.0, 3.5][j - 1] == panel["native_predicted_ticks"],
            "routed native prediction",
        )
        for age in (0, 4, 8, 16):
            e = panel["epochs"][str(age)]
            pairs = e["occupied_pairs"]
            require(
                sum(pairs.values()) == n and e["offered_per_edge"] == n, "tag census"
            )
            separation = [0] * 4
            for key, hits in pairs.items():
                u, v = map(int, key.split(","))
                # Graph distance with u promoted to the source address.
                relabeled = [
                    [0 if k == u else u if k == 0 else k for k in e] for e in edges
                ]
                dest = 0 if v == u else u if v == 0 else v
                separation[int(shortest(relabeled, [1.0] * len(edges), dest))] += hits
            require(
                separation == e["graph_separations"], "histogram of tag separations"
            )
            require(
                pairs.get(f"0,{j}", 0) == e["unchanged_pair"],
                "initial-pair cross-check",
            )
            weight = [
                c / h
                for c, h in zip(
                    e["independent_ticks"], e["cross_negative"], strict=True
                )
            ]
            require(
                close(shortest(edges, weight, j), e["original_address_distance"]),
                "routed clock measurement",
            )
            if not control:
                require(
                    pairs == {f"0,{j}": n}
                    and e["routed_99"][0] < prediction < e["routed_99"][1],
                    "stationary pair/ruler",
                )
        remaining = panel["epochs"]["16"]["unchanged_pair"]
        capture.append(remaining)
        require(
            len(panel["active_signs_by_age_and_edge"]) == 16
            and all(
                len(row) == 30 and all(0 <= k <= n for k in row)
                for row in panel["active_signs_by_age_and_edge"]
            ),
            "service counts",
        )
    require(capture == [8192, 132, 8192, 128, 8192, 113], "release control counts")
    print(
        "Two tags at distances 1, 2, 3: 8192/8192 pairs fixed in every native arm; 132, 128, 113 fixed in exchange controls."
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--full",
        action="store_true",
        help="also regenerate and verify every cohort and compile Lean using this interpreter",
    )
    args = cli.parse_args()
    receipt = read("RECEIPT.json")
    for name, digest in receipt["study_files"].items():
        require(
            hashlib.sha256((HERE / name).read_bytes()).hexdigest() == digest,
            f"frozen study file {name}",
        )
    if args.full:
        repo = HERE.parents[6]
        for name, digest in receipt["rer_source_inputs"].items():
            require(
                hashlib.sha256((repo / name).read_bytes()).hexdigest() == digest,
                f"native RER input {name}",
            )
    designs = {
        "DESIGN.md": "protocol.json",
        "CLOCK_DESIGN.md": "clock-protocol.json",
        "POLARIZATION_REPEAT.md": "repeat-protocol.json",
        "TWO_TAG_DESIGN.md": "two-tag-protocol.json",
        "FULL_CLOCK_DESIGN.md": "full-clock-protocol.json",
        "HOMOGENEOUS.md": "homogeneous-protocol.json",
        "MATCHED_MATERIAL.md": "matched-material-protocol.json",
    }
    for design, protocol in designs.items():
        require(
            hashlib.sha256((HERE / design).read_bytes()).hexdigest()
            == read(protocol)["design_sha256"],
            design,
        )
    clock()
    tags()
    if args.full:
        for script in (
            "algebra",
            "run",
            "polarization_repeat",
            "homogeneous",
            "clock_offset",
            "two_tags",
            "full_clock",
            "matched_material",
            "check_lean",
        ):
            subprocess.run(
                [sys.executable, "-B", str(HERE / (script + ".py"))],
                cwd=HERE,
                check=True,
            )
    print("All specified checks passed.")


if __name__ == "__main__":
    main()
