"""Test native transmission from the enrolled ports with the relay apparatus removed."""

import argparse
import math
import numpy as np
from formation import (
    BANK,
    FAMILIES,
    HERE,
    T,
    apply_turn,
    deep,
    digest,
    json_result,
    one_shot,
    preparation,
    reference,
    stations,
)


def run(level, family):
    _, board, archive, sector, base, calibration = preparation(level, family)
    seq, contacts = deep.schedule(board)
    edges = np.asarray(board.external)
    c = board.cells
    src, local, _ = stations(sector, edges)
    addresses = 12 * np.flatnonzero(src >= 0) + src[src >= 0]
    partner = {a: b for a, b in edges} | {b: a for a, b in edges}
    exposed = np.array(
        [a for a in addresses if a in partner and sector[a] == sector[partner[a]]], int
    )
    screened = np.setdiff1d(addresses, exposed)
    arms = (screened, exposed)
    batches = [base.copy() for _ in range(3)]
    outside = []
    for stocks, subset in zip(batches[1:], arms, strict=True):
        stocks[subset] = np.roll(stocks[subset], 1, axis=1)
        mask = np.ones(len(sector), bool)
        mask[subset] = False
        outside.append(mask)
    rng = np.random.default_rng(reference.BASE + 100 + level)
    detector = np.random.default_rng(202611294082 + 10 * level + (family == "haar"))
    unilateral = np.random.default_rng(202611294126 + 10 * level + (family == "haar"))
    by_arm = [[], []]
    readouts = {}
    single_sources = []
    eps = math.sqrt(math.log(2 * 4096 / 0.01) / (2 * 8 * BANK))
    for n in range(T):
        order = seq if n % 2 == 0 else [*reversed(seq[:-1]), seq[-1]]
        changed = np.zeros(2, int)
        for grouping in order:
            for p, q, a, b, ids in grouping:
                is_external = ids[0] >= 30 * c
                innovations = rng.random((len(a), 8))
                probs = [one_shot(v, sector, a, b) for v in batches]
                signs = [innovations < v[:, None] for v in probs]
                if n < 16:
                    np.testing.assert_array_equal(
                        np.packbits(signs[0], axis=1, bitorder="little")[:, 0],
                        archive["AB_minus_masks"][n, ids],
                    )
                for j in (0, 1):
                    changed[j] += np.sum(np.any(signs[j + 1] != signs[0], axis=1))
                if n == 0 and is_external:
                    for i in np.flatnonzero(np.isin(a, exposed) | np.isin(b, exposed)):
                        # Both ends may be enrolled. Report the one actual shared
                        # comparison and identify both ends when that occurs.
                        counts = [
                            int(detector.binomial(8 * BANK, probs[j][i]))
                            for j in (0, 2)
                        ]
                        change = (counts[1] - counts[0]) / (8 * BANK)
                        readouts[str(int(ids[i] - 30 * c))] = dict(
                            ends=[int(a[i]), int(b[i])],
                            eligible_ports=[
                                int(v) for v in (a[i], b[i]) if v in exposed
                            ],
                            marks=counts,
                            difference=change,
                            interval=[change - 2 * eps, change + 2 * eps],
                        )
                        for src, dst in ((a[i], b[i]), (b[i], a[i])):
                            if src not in exposed:
                                continue
                            # Vary only this sender, including when its peer
                            # qualifies as a different emitter in the same survey.
                            pair = np.stack((batches[2][src], batches[0][dst]))
                            p1 = one_shot(pair, sector[[src, dst]], [0], [1])[0]
                            reports = [
                                int(unilateral.binomial(8 * BANK, q))
                                for q in (probs[0][i], p1)
                            ]
                            delta = (reports[1] - reports[0]) / (8 * BANK)
                            single_sources.append(
                                dict(
                                    sender=int(src),
                                    receiver=int(dst),
                                    marks=reports,
                                    difference=delta,
                                    interval=[delta - 2 * eps, delta + 2 * eps],
                                )
                            )
                for stocks, record in zip(batches, signs, strict=True):
                    apply_turn(stocks, sector, p, q, a, b, record.sum(axis=1))
        innovations = rng.random((2, c, 12))
        words = []
        for stocks in batches:
            bright = 1 - abs(np.einsum("ij,ij->i", calibration.conj(), stocks)) ** 2
            words.append(innovations.reshape(2, -1) < np.clip(bright, 0, 1))
        if n < 16:
            printed = (words[0].reshape(2, c, 12) @ (1 << np.arange(12))).astype("<u2")
            np.testing.assert_array_equal(
                printed, archive["polarization_click_words"][n]
            )
        for j in (0, 1):
            dif = words[j + 1] != words[0]
            by_arm[j].append(
                [
                    int(changed[j]),
                    int(dif[:, ~outside[j]].sum()),
                    int(dif[:, outside[j]].sum()),
                ]
            )
            if j == 0:
                assert by_arm[j][-1][0] == by_arm[j][-1][-1] == 0
    panels = {}
    for label, subset, counts in zip(
        ("screened", "exposed"), arms, by_arm, strict=True
    ):
        panels[label] = dict(
            selected_addresses=subset.tolist(),
            with_clock=int((local[subset // 12, 0] >= 0).sum()),
            changed_service_and_terminal_bits_by_sweep=counts,
            totals=np.sum(counts, axis=0).tolist(),
        )
    resolved = {
        v
        for r in readouts.values()
        if r["interval"][0] * r["interval"][1] > 0
        for v in r["eligible_ports"]
    }
    return dict(
        level=level,
        family=family,
        ports_per_sweep=len(sector),
        native_banks_per_sweep=contacts,
        arms=panels,
        first_service_measured_differences=readouts,
        sites_on_resolved_shared_links=len(resolved),
        same_receiver_one_sender=single_sources,
        resolved_unilateral=sum(
            s["interval"][0] * s["interval"][1] > 0 for s in single_sources
        ),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    json_result(
        "native_emission.json",
        dict(
            design_sha256=digest(HERE / "NATIVE_EMISSION.md"),
            independent_shots_per_arm_per_queried_link=8 * BANK,
            populations=[run(level, family) for level, family in FAMILIES],
        ),
        cli.parse_args().write,
    )
    print(
        "Verified native emission interventions, local terminal meters and unguided shared records."
    )
