"""Decode the finite contacts and bound independent binary writes to one cell."""

from collections import Counter, deque
from fractions import Fraction
import gzip
import hashlib
import json
import math
from pathlib import Path
import struct

HERE = Path(__file__).resolve().parent


def components(size, edges):
    adj = [[] for _ in range(size)]
    for left, right in edges:
        adj[left].append(right)
        adj[right].append(left)
    seen = set()
    counts = Counter()
    for start in range(size):
        if start in seen:
            continue
        seen.add(start)
        todo = [start]
        found = 0
        while todo:
            cell = todo.pop()
            found += 1
            for other in adj[cell]:
                if other not in seen:
                    seen.add(other)
                    todo.append(other)
        counts[found] += 1
    return counts


def census():
    data = gzip.decompress((HERE / "contacts.bin.gz").read_bytes())
    src = json.loads((HERE / "formation-source.json").read_text())
    if hashlib.sha256(data).hexdigest() != src["raw_sha256"]:
        raise ValueError("The input is outside the recorded source")
    pos, surveys = 0, []
    while pos < len(data):
        size, n = struct.unpack_from("<II", data, pos)
        pos += 8
        block = data[pos : pos + 9 * n]
        pos += 9 * n
        if len(block) != 9 * n or 2 * n != 3 * size:
            raise ValueError("Incomplete trivalent survey")
        endpoints, permitted, degrees = set(), [], Counter()
        for a, b, bits in struct.iter_unpack("<IIB", block):
            if not (a < size and b < size and a != b and bits < 4):
                raise ValueError("Invalid contact or herald")
            edge = (min(a, b), max(a, b))
            if edge in endpoints:
                raise ValueError("Duplicate contact")
            endpoints.add(edge)
            degrees.update((a, b))
            if bits in (0, 3):
                permitted.append(edge)
        if len(degrees) != size or set(degrees.values()) != {3}:
            raise ValueError("Contacts do not cover the survey")
        groups = components(size, permitted)
        if sum(k * v for k, v in groups.items()) != size or components(
            size, endpoints
        ) != {size: 1}:
            raise ValueError("Census or connected control failed")
        surveys.append(
            {
                "cells": size,
                "links": n,
                "permitted": len(permitted),
                "largest": max(groups),
                "largest_fraction": max(groups) / size,
                "mean_size_seen_by_uniform_receiver": sum(
                    k * k * v for k, v in groups.items()
                )
                / size,
                "component_size_multiplicity": {
                    str(k): groups[k] for k in sorted(groups)
                },
            }
        )
    return surveys


def survival(depth):
    """Exact probabilities for the three-root/two-child independent fair tree."""
    q = Fraction(1)
    for _ in range(depth - 1):
        q = 1 - (1 - q / 2) ** 2
    return 1 - (1 - q / 2) ** 3


def enumerate_board(size, edges):
    layers, lives = [0] * size, [0] * size
    families = 1 << len(edges)
    for mask in range(families):
        adj = [[] for _ in range(size)]
        for i, (a, b) in enumerate(edges):
            if (mask >> i) & 1:
                adj[a].append(b)
                adj[b].append(a)
        for root in range(size):
            lengths = {root: 0}
            todo = deque([root])
            while todo:
                a = todo.popleft()
                for b in adj[a]:
                    if b not in lengths:
                        lengths[b] = lengths[a] + 1
                        todo.append(b)
            for depth in lengths.values():
                layers[depth] += 1
            for depth in range(max(lengths.values()) + 1):
                lives[depth] += 1
    total = size * families
    for d in range(1, size):
        if Fraction(layers[d], total) > Fraction(3, 2) or Fraction(
            lives[d], total
        ) > survival(d):
            raise ValueError("Finite enumeration violates branching domination")
    return {
        "cells": size,
        "edge_patterns": families,
        "root_cases": total,
        "reached_depth_counts": lives,
        "discovered_at_depth": layers,
    }


def finite_bounds(pixel, sky_upper):
    n = 20 * 4**202
    r = 2 * (math.isqrt(n - 1) + 1)
    b = (1 + Fraction(3, 2) * (r - 1)) / n + Fraction(6, r + 3)
    screen = 3 * math.pi * 1e122 / (5 * pixel * 4**202)
    fraction = (pixel / 4) * screen / (sky_upper * math.log(2))
    # Using the upper Lambda endpoint gives the smallest permitted entropy.
    return {
        "cells": str(n),
        "cut_depth": str(r),
        "E_cluster_fraction_upper": float(b),
        "fraction_needed_for_nominal_entropy": (pixel / 4) / math.log(2),
        "minimum_readable_fraction_for_flat_sky_95": fraction,
        "prob_any_receiver_reaches_minimum_upper": float(b) / (fraction**2),
    }


def control():
    data = json.loads((HERE / "comparator.json").read_text())
    n = data["trials_per_arm"]
    width = math.sqrt(math.log(8 / 0.01) / (2 * n))
    rows = {}
    for name, rates in (("native", (0.5, 0.5)), ("invariant_veto", (4 / 9, 0.5))):
        obs = data["arms"][name]
        if not all(row["minus"] + row["plus"] == n for row in obs):
            raise ValueError("Control is missing outcomes")
        observed = [row["minus"] / n for row in obs]
        if any(abs(got - want) > width for got, want in zip(observed, rates)):
            raise ValueError(
                "Fresh sign records disagree with the registered predictions"
            )
        rows[name] = {
            "first_negative": observed,
            "circular_minus_real": observed[1] - observed[0],
        }
    if rows["invariant_veto"]["circular_minus_real"] <= 2 * width:
        raise ValueError("The opposed-herald comparator failed its sensitivity control")
    return {"simultaneous_99_halfwidth": width, "arms": rows}


def evaluate(pixel, upper):
    tetra = [(a, b) for a in range(4) for b in range(a)]
    cube = [
        (a, a ^ (1 << bit)) for a in range(8) for bit in range(3) if not a & (1 << bit)
    ]
    return {
        "surveys": census(),
        "gate_control": control(),
        "enumerations": [enumerate_board(4, tetra), enumerate_board(8, cube)],
        "iid_preparation": finite_bounds(pixel, upper),
    }
