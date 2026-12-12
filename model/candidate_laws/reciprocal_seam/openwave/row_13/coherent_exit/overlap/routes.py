"""Certify joint scores using sharp inputs as well as possible outputs."""

import json
import tempfile
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from pathlib import Path

from ..support import (
    HASH,
    MANIFEST,
    Meter,
    adjacency,
    bounds,
    kernel,
    regroup_index,
    require,
    sharp_words,
    source,
    spent,
)
from .pairs import CAP, HERE, UNIT, Calendar, cases, compile_check, second, separated

# Multipliers in thousandths. The pilot sought any sum below 81 x 7000.
# What matters for verification is the exact inequality on every support.
# fmt: off
PRICES = (
    6639, 7994, 6572, 6572, 7963, 6572, 6572, 6615, 6619,
    8137, 8055, 7660, 6593, 7976, 6621, 8092, 7986, 7850,
    6572, 6828, 6668, 6572, 7900, 8703, 6572, 6637, 6572,
    6587, 6733, 6572, 6572, 6725, 6572, 6604, 6572, 6572,
    8097, 8008, 6849, 6572, 6692, 6572, 8058, 6678, 7872,
    6572, 6637, 6572, 6572, 6682, 6572, 6572, 6572, 6572,
    6585, 6666, 6572, 6572, 6669, 6572, 6572, 6572, 6572,
    6929, 8055, 6916, 6572, 6572, 6572, 6620, 6772, 6572,
    6572, 6572, 6572, 6572, 7663, 6572, 6572, 6572, 6572,
)
# fmt: on


def exact(diagonal, graph):
    """Find positive integers v with 1000 Av <= Dv on the restricted graph."""
    require(
        all(0 < x < 10000 for x in diagonal.values()), "prices must preserve positivity"
    )
    neighbors = {i: [j for j in graph[i] if j in diagonal] for i in diagonal}
    v = dict.fromkeys(diagonal, 1)
    for step in range(501):
        diff = {
            i: 1000 * sum(v[j] for j in neighbors[i]) - diagonal[i] * v[i]
            for i in diagonal
        }
        if max(diff.values()) <= 0:
            return step
        v = {i: 10000 * v[i] + diff[i] for i in diagonal}
    raise ValueError("support lacks a positive certificate")


def small(n, price):
    # On K3 square K3 square K3 square K3 the constant direction has
    # eigenvalue 8 and the rest has eigenvalue <=5. Cauchy on n entries.
    return 27 * (price - 5000) >= 1000 * n


def proof(g, buf, words, ceiling, prices=()):
    graph = adjacency(words)
    maps = regroup_index(words)
    require(
        all(len(row) == 8 for row in graph)
        and sum(map(len, maps.values())) == 280 * 81,
        "assignment graph",
    )

    @lru_cache(None)
    def lowest(mask):
        return min(x for u, x in enumerate(prices) if mask >> u & 1)

    maximum = 0
    large = 0
    runs = 0
    blocks = 0
    all_inputs = 0
    min_price = min(prices) if prices else ceiling
    for key, qs in separated(g, buf):
        blocks += 1
        for mask in qs.values():
            all_inputs |= mask
        if small(len(qs), min_price):
            continue
        groups = defaultdict(dict)
        for q, mask in qs.items():
            for k, z in maps[q]:
                groups[k][z] = mask
        for h in groups.values():
            if small(len(h), min_price):
                continue
            large += 1
            if not small(len(h), ceiling):
                runs += 1
                maximum = max(maximum, exact(dict.fromkeys(h, ceiling), graph))
            if prices:
                runs += 1
                maximum = max(
                    maximum, exact({z: lowest(v) for z, v in h.items()}, graph)
                )
    require(0 < all_inputs < 1 << 81, "launch count")
    costs = prices or (ceiling,) * 81
    total = sum(x for j, x in enumerate(costs) if all_inputs >> j & 1)
    require(len(costs) == 81 and total < 81 * 7000, "unconditional bound")
    return dict(
        split_blocks=blocks,
        large_groups=large,
        certificates=runs,
        most_steps=maximum,
        excluded_starts=[i for i in range(81) if not (all_inputs >> i & 1)],
        per_split_upper=str(F(ceiling, 1000)),
        unweighted_split_per_attempt=str(F(total, 81000)),
    )


def profile(g, m, r):
    from ...unconditional_breakup.branches import trace

    witnesses = []
    for k, j in enumerate((3, 58, 8)):
        q = r["rows"][j]["q"]
        require(q[:9].index(0) // 3 == k, "wrong minority")
        sites = r["sites"]
        final, delta = trace(sites, q, [(78, 79)], g)
        require(
            final == sites[:8] + [79, 7] and 79 not in sites, "wrong profile placement"
        )
        lo, hi = bounds(g, m, sites, q, F(r["residual_radius"]))[1][78, 79]
        require(hi <= 0, "control exceeds allowed work")
        witnesses.append(
            dict(
                input=j,
                word=q,
                group_totals=[sum(q[a : a + 3]) for a in (0, 3, 6)],
                change=delta[78, 79],
                work_bound=[str(lo), str(hi)],
            )
        )
    return dict(
        booking=[78, 79],
        sites=final,
        criteria=witnesses,
        matched_centre_probability="1/2 + sqrt(2)/3",
        given_herald="1/81",
        accepted="1/8748",
        resolved_score=0,
    )


def run(archive=False):
    data, g = source(archive)
    require(kernel() == 36, "swap kernel")
    m = Meter(g)
    c = Calendar(g, m)
    report = dict(
        release=data["release"],
        manifest=MANIFEST,
        sphere=data["sphere_sha256"],
        source=HASH,
        lines=sha256((HERE / "lines.json").read_bytes()).hexdigest(),
        cap=str(F(CAP, UNIT)),
        profile=profile(g, m, data["neutral"]),
    )
    with tempfile.TemporaryDirectory() as root:
        program = Path(root) / "match"
        compile_check(program)
        for i, name in enumerate(("neutral", "positive")):
            r = data[name]
            words = list(sharp_words(i))
            require(words == [tuple(row["q"]) for row in r["rows"]], "launch order")
            part = dict(
                sites=r["sites"],
                residual=r["residual_radius"],
                positive_control=spent(g, m, r, words),
            )
            for title, waits, upper, prices in [
                ("short", (0, 1), 6750, ()),
                ("arbitrary", (None,), (7150, 7240)[i], PRICES if i else ()),
            ]:
                steps = list(cases(g, m, r, c, waits))
                counts, buf = second(program, steps)
                counts["first_choices"] = len(steps) // len(waits)
                part[title] = dict(counts, **proof(g, buf, words, upper, prices))
                del steps, buf
            report[name] = part
    return report


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", action="store_true")
    p.add_argument("--create", action="store_true")
    args = p.parse_args()
    path = HERE / "receipt.json"
    answer = run(args.archive)
    text = json.dumps(answer, indent=2) + "\n"
    if args.create:
        with path.open("x") as f:
            f.write(text)
    else:
        require(path.read_text() == text, "overlap receipt mismatch")
    for name in ("neutral", "positive"):
        print(name, answer[name]["arbitrary"])
