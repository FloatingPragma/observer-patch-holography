"""Check the transport of the colour indicators and the source obstruction."""

import argparse
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

from .measure import HERE, native_columns, require


def run(ldc):
    k = native_columns(ldc)
    c = (0, 1, 1, 1, 0, 0, 0)
    counts = {}
    for name in ("repair", "withhold", "exchange"):
        total = 0
        for a, b in product(range(7), repeat=2):
            labels = (c[a], c[b])
            target = labels[::-1] if name == "exchange" else labels
            for term in k[name][a][b]:
                require(
                    (c[term["left"]], c[term["right"]]) == target,
                    "Local colour positions",
                )
                if name != "exchange":
                    require(term["changeThirds"] % 3 == 0, "Primary fractional step")
                total += 1
        counts[name] = total
    require(sum(counts.values()) == 153, "Complete columns")
    # Independent Bernoulli colour indicators at three positions.
    # Pi Pj = U Fij. U denotes all three colours. Fij misses both i and j.
    inspected = 0
    for p in product([F(i, 8) for i in range(9)], repeat=3):

        def event(*zero):
            a, b, d = (1 - x if i in zero else x for i, x in enumerate(p))
            return a * b * d

        U = event()
        bad = [event(i, (i + 1) % 3) for i in range(3)]
        valid = sum(event(i) for i in range(3))
        require(U + sum(bad) + valid + event(0, 1, 2) == 1, "Partition")
        for i in range(3):
            require(event(i) * event((i + 1) % 3) == U * bad[i], "Factorization")
        require(3 * U * sum(bad) <= (1 - valid) ** 2, "Two times the failure mass")
        inspected += 1
    # All independent five-level sites, unconditioned. Compare with a
    # freely chosen mask containing just two colours in each group.
    m = 3 * F(3, 5) ** 2 * F(2, 5)
    require(8 * m**3 < 1 and 2 < F(7999999, 1000000), "Discriminating contrast")
    print(k["wasm_sha256"], counts, inspected, m, 8 * m**3)
    recorded = json.loads((HERE / "readings.json").read_text())
    require(recorded["wasm_sha256"] == k["wasm_sha256"], "Same release")
    for sector in ("neutral", "positive"):
        require(
            F(recorded[sector]["deficit_upper"]["value"]) < F(1, 10**6),
            "Prepared control fails to cross ceiling",
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path)
    run(parser.parse_args().ldc)
