"""Repeat the first-booking three-tag ranking at every native date of the X gateway."""

import argparse
import json
from collections import Counter
from pathlib import Path

import numpy as np

from . import shared_spectators as pair
from . import singleton_roles as roles
from .spectator_work_meter import enrolled


RESULT = Path(__file__).with_name("electron-role-history.json")
TOL = 1e-10


def summarize(tables):
    """All three pairwise excesses must agree with a strict order."""
    orders = Counter()
    terminal = Counter()
    for table in tables:
        margin, order = roles.direction(table)
        key = "".join("XYZ"[i] for i in order) if margin > TOL else "unresolved"
        orders[key] += 1
        terminal[key[0] if key != "unresolved" else key] += 1
    average = np.mean(tables, axis=0)
    margin, order = roles.direction(average)
    return {
        "dates": len(tables),
        "complete_orders_terminal_first": dict(sorted(orders.items())),
        "terminal_labels": dict(sorted(terminal.items())),
        "equal_date_mean_out_by_in": average.round(12).tolist(),
        "equal_date_mean_order": "".join("XYZ"[i] for i in order)
        if margin > TOL
        else None,
        "equal_date_mean_minimum_directed_excess": float(margin),
    }


def run():
    owners, words, _, digest = enrolled()
    raw = json.loads(pair.RECEIPT.read_text())["capture"]
    sector = (words[:, None] >> np.arange(12)) & 1
    tag = np.eye(3)
    stock = np.zeros((2, 12, 3))
    stock[..., 0] = 1
    gates = {}
    for i, (p, q) in enumerate(pair.law.LABELLING):
        turns = np.array([pair.sim.rotation(p, q, n).real for n in range(9)])
        gates[i] = np.stack([turns[:, :3, :3], turns[:, 3:, 3:]])
    tables = []
    unconditioned = []
    verified_clicks = verified_signed_bits = 0
    for t in range(1000):
        # The three test inputs are re-prepared in the same instrument axes at
        # the start of each sweep. The original trajectory advances once.
        frame = tag.copy()
        banks = np.empty((2, 30), dtype=np.uint8)
        for i in range(30) if t % 2 == 0 else reversed(range(30)):
            p, q = pair.law.LABELLING[i]
            overlap = (stock[:, p] * stock[:, q]).sum(axis=1) * (
                sector[:, p] == sector[:, q]
            )
            neg = (
                pair.DRAW(t, pair.sim.INTERNAL, i, owners, 8)
                < ((1 - overlap**2) / 2)[:, None]
            )
            banks[:, i] = np.packbits(neg, axis=1, bitorder="little")[:, 0]
            counts = neg.sum(axis=1)
            for port in (p, q):
                turn = gates[i][sector[:, port], counts]
                stock[:, port] = np.einsum("nij,nj->ni", turn, stock[:, port])
                if port == pair.PORTS[0]:
                    assert sector[0, p] != sector[0, q]
                    frame = turn[0] @ frame
        receiver = stock[1, pair.PORTS[1]]
        p_minus = np.clip((1 - (receiver @ frame) ** 2) / 2, 0, 1)
        _, local, joint = roles.endpoint_probabilities(
            pair.PORTS, frame, receiver, p_minus
        )
        tables.append(joint)
        unconditioned.append(local)
        overlap = stock[0, pair.PORTS[0]] @ receiver
        signed = (
            pair.DRAW(t, pair.sim.EXTERNAL, 1, (owners[0],), 8)[0]
            < (1 - overlap**2) / 2
        )
        stock = pair.turn_gateway(stock, int(signed.sum()))
        date = t + 1
        if f"sign{date}" in raw:
            original = np.frombuffer(bytes.fromhex(raw[f"sign{date}"]), "u1").reshape(
                2, 33
            )
            np.testing.assert_array_equal(original[:, :30], banks)
            np.testing.assert_array_equal(
                original[:, 31], np.repeat(np.packbits(signed, bitorder="little"), 2)
            )
            verified_signed_bits += (2 * 30 + 1) * 8
        if f"click{date}" in raw:
            cuts = pair.DRAW(t, pair.sim.READER, 0, owners, 24).reshape(2, 2, 12)
            clicked = cuts < (1 - stock[..., 0] ** 2)[:, None, :]
            original = np.frombuffer(bytes.fromhex(raw[f"click{date}"]), "<u2").reshape(
                2, 2
            )
            np.testing.assert_array_equal(clicked @ (1 << np.arange(12)), original)
            verified_clicks += 48
    registered = json.loads((pair.HERE / "singleton-roles.json").read_text())
    first = registered["best_shuffling_control_with_two_clear_receivers"][
        "same_arrival_joint_probabilities"
    ]
    np.testing.assert_allclose(tables[0], first, atol=1e-13, rtol=0)
    examples = {}
    for date, table in enumerate(tables[500:], start=501):
        margin, order = roles.direction(table)
        label = "XYZ"[order[0]]
        if margin > TOL and label not in examples:
            examples[label] = {
                "first_held_sweep": date,
                "minimum_directed_excess": float(margin),
                "out_by_in_per_launch": table.round(12).tolist(),
            }
    return {
        "source_row_port": [pair.ROWS[0], pair.PORTS[0]],
        "peer_row_port": [pair.ROWS[1], pair.PORTS[1]],
        "original_capture_sha256": digest,
        "original_distinct_signed_bits_checked": verified_signed_bits,
        "original_terminal_bits_checked": verified_clicks,
        "first_sweep": summarize(tables[:1]),
        "sweeps_2_to_500": summarize(tables[1:500]),
        "held_sweeps_501_to_1000": summarize(tables[500:]),
        "held_donor_only": summarize(unconditioned[500:]),
        "first_held_witness_per_terminal_label": examples,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = run()
    if parser.parse_args().write:
        RESULT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        saved = json.loads(RESULT.read_text())
        assert result == saved, "three-tag history differs from the deposited replay"
    print(result["held_sweeps_501_to_1000"]["terminal_labels"])
