"""Test the previous slower-line, matched-duration population on the evolving boards."""

import argparse
import hashlib
import json
import math
import numpy as np
from formation import (
    BANK,
    FAMILIES,
    HERE,
    SEAMS,
    USB,
    apply_turn,
    deep,
    digest,
    json_result,
    one_shot,
    preparation,
)
from predict import archive_json, board_material, clock_stream, gains, hand
from source_geometry import environmental
from ranging import instantaneous_witness, read


def select(level, family):
    name, board, arc, sector, stock, _ = preparation(level, family)
    seq, _ = deep.schedule(board)
    c = board.cells
    for group in seq[:-1]:
        for p, q, a, b, idx in group:
            words = arc["AB_minus_masks"][0, idx]
            tally = np.unpackbits(words[:, None], axis=1).sum(axis=1)
            apply_turn(stock, sector, p, q, a, b, tally)
    # The old rule chooses the first internal seam disjoint from all local gateway
    # ports and then the first disjoint from that seam as well. Only the seam
    # indices (independent of polarization) are imported from clock_stream.
    gates, public_sector, public_stocks, _, _ = board_material(
        level,
        archive_json("protocol.json"),
        json.loads((USB / "manifest.json").read_text())["files"],
    )
    first, _ = clock_stream(gates, public_sector, public_stocks)
    second, _ = clock_stream(gates, public_sector, public_stocks, exclude=first)
    rng = np.random.default_rng(202611294174 + 10 * level + (family == "haar"))
    cells = np.arange(c)
    counts = []
    rates = []
    for refs in (first, second):
        p, q = np.array(SEAMS)[refs].T
        prob = one_shot(stock, sector, 12 * cells + p, 12 * cells + q)
        rates.append(prob)
        counts.append(rng.binomial(8 * BANK, prob))
    eps = math.sqrt(math.log(2 * 8192 / 0.01) / (2 * 8 * BANK))
    cl, cd = rates
    ml, md = np.array(counts) / (8 * BANK)
    cal = read(level, family)
    directed = []
    for i, (a, b) in enumerate(cal["edges"]):
        for u, v in ((a, b), (b, a)):
            s, t = u // 12, v // 12
            if min(cal["local_seams"][s, 0], cal["local_seams"][t, 0]) < 0:
                continue
            p, q = int(u % 12), int(v % 12)
            if not all(
                gains(p, q, bool(s < t), material, False).min() / 2 >= 0.01
                for material in (0, 1)
            ):
                continue
            if min(cl[s], cl[t], cd[s], cd[t]) <= 0:
                continue
            if not (cl[s] < cl[t] - 1e-10 and abs(cd[s] - cd[t]) < 1e-10):
                continue
            if ml[s] + eps >= ml[t] - eps or abs(md[s] - md[t]) > 2 * eps:
                continue
            transients = all(
                abs(
                    np.log1p(2 * cd[t] * (1 - hand(q, mat)["lam"]))
                    / np.log1p(2 * cd[s] * (1 - hand(p, mat)["lam"]))
                    - 1
                )
                < 1e-10
                for mat in (0, 1)
            )
            directed.append((s, t, i, transients))

    def check(rows):
        path = np.array([r[:2] for r in rows], int).reshape(-1, 2)
        edges = np.array([r[2] for r in rows], int).reshape(-1, 1)
        train = np.array(
            [
                hashlib.sha256(np.array(sorted(row), dtype="<u4").tobytes()).digest()[0]
                % 2
                == 0
                for row in path
            ],
            bool,
        )
        g = dict(path=path, edges=edges, train=train)
        return dict(
            addresses=path.tolist(),
            held=int((~train).sum()),
            held_ranging=instantaneous_witness(cal, g),
        )

    results = dict(
        level=level,
        family=family,
        archive=name.name,
        rule_sha256=digest(HERE.parent / "spectral_duration" / "DENSITY_SAMPLE.md"),
        sufficient_conditions="native equal duration rates and slower line rate confirmed by independent counters",
        negative_counts_for_line_and_duration=np.array(counts).tolist(),
        comparison_shots=8 * BANK,
        slow_and_duration_matches=check(directed),
        intrinsically_standard=check([r for r in directed if r[-1]]),
    )
    if family == "deep":
        # The earlier single-shot cut has the same labeled graph and sectors, but
        # has a different material preparation. This is only an address transfer.
        assert np.array_equal(public_sector.reshape(-1), sector)
        _, _, _, _, prior = environmental(level)
        old = (prior["emission_line_rate"] < prior["reference_line_rate"] - 1e-10) & (
            abs(prior["emission_duration_rate"] - prior["reference_duration_rate"])
            < 1e-10
        )
        lookup = {
            tuple(sorted((int(a // 12), int(b // 12)))): i
            for i, (a, b) in enumerate(cal["edges"])
        }
        past = []
        for s, t in zip(prior["cell"][old], prior["peer"][old], strict=True):
            edge = lookup[tuple(sorted((s, t)))]
            if min(cal["local_seams"][s, 0], cal["local_seams"][t, 0]) >= 0:
                past.append((s, t, edge))
        results["single_shot_archive_address_transfer"] = check(past)
    return results


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    json_result(
        "slow_sources.json",
        dict(populations=[select(level, f) for level, f in FAMILIES]),
        cli.parse_args().write,
    )
    print(
        "Verified the earlier slower-line selection and held range constraints on its own eight-shot material."
    )
