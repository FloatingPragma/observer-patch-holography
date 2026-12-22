"""Read two physical collar heads and the parent's independent vacancy reference."""

import json
from functools import lru_cache
from itertools import combinations

import numpy as np

from model.candidate_laws.interval_echo import candidate
from model.executable_model import federation
from model.executable_model.carrier import CELL_SEAMS
from .graph import History, donor_selection
from .source import edge, install, triangles


HEADS = ((0, 5), (1, 5))
PARENT = 5
LABELS = tuple(
    f"05 {'reversed' if n & 4 else 'installed'}, "
    f"15 {'reversed' if n & 2 else 'installed'}, "
    f"5 {'occupied' if n & 1 else 'vacant'}"
    for n in range(8)
)


@lru_cache(maxsize=1)
def native_columns():
    """Check both selective outputs of each reader in the native 99-state basis."""
    law = candidate.native_law
    identity = np.eye(law.DIM, dtype=int)
    n = law.N_SRC
    # Each supported arrow contains BOTH signs of the written contrast. The
    # physical coin read selects a head, leaving the full sign state unchanged.
    arrows = []
    coins = []
    for coin in (0, 1):
        for loads in range(n):
            indices = [n * (1 + law.LABELS.index((coin, sign))) + loads for sign in (-1, 1)]
            arrows.append(identity[:, indices].sum(axis=1))
            coins.append(coin)
    arrows = np.asarray(arrows).T
    coin_labels = np.repeat([-1] + [coin for coin, _ in law.LABELS], n)
    for answer in (False, True):
        # Both head addresses start with the head at the smaller endpoint
        # (coin one). A positive report means its physical head reversed.
        selected = ((coin_labels == 0) == answer)[:, None] * arrows
        np.testing.assert_array_equal(selected, arrows * ((np.asarray(coins) == 0) == answer))

    # The occupancy interrogation echoes the center port against a distinct
    # empty rail of its degree-five reference. After the sharp nonzero-contrast
    # read, undoing the echo restores every accepted or rejected source column.
    blank = identity[:, [law.SRC.index((0, 0)), law.SRC.index((1, 0))]]
    written = law._write_pattern()
    encoded = written @ blank[:n]
    has_contrast = np.repeat([False] + [d != 0 for _, d in law.LABELS], n)
    echo = law.echo()
    for answer in (False, True):
        mask = has_contrast == answer
        expect = blank * (np.array([False, True]) == answer)
        filtered = mask[n:, None] * encoded
        # sqrt(2) W is integer. These are precisely the blank and written
        # output blocks of the inverse echo, with their denominators removed.
        np.testing.assert_array_equal(written.T @ filtered, 2 * expect[:n])
        np.testing.assert_array_equal(2 * filtered - written @ (written.T @ filtered), 0 * filtered)
        np.testing.assert_allclose(echo.T @ (mask[:, None] * (echo @ blank)), expect,
                                   atol=2e-15, rtol=0)
    return {"seam_dimension": law.DIM, "arrow_columns": arrows.shape[1], "blank_reference_columns": 2}


def codes(tree, choice):
    """Return all raw integer codes in tree order, accepted code, and all eight labels."""
    native_columns()
    if tree.board.degree[PARENT] != 5 or any(tree.heads[e] != e[0] for e in HEADS):
        raise ValueError("the installed head or the vacant reference at port 5 differs")
    values = []
    for path in tree.paths:
        # This source reduction predicts the three sharp readings. The
        # observer needs only their local heads and the final occupation bit.
        changes = {edge(a, b) for a, b in zip(path, path[1:])}
        values.append(4 * (HEADS[0] in changes) + 2 * (HEADS[1] in changes) + int(path[-1] == PARENT))
    values = np.asarray(values, dtype=int)
    if choice["analyzer"] not in (14, 15):
        raise ValueError("unknown archived spectroscopy analyzer")
    accepted = {14: 4, 15: 2}[choice["analyzer"]]
    selected = {tree.paths[i] for i in np.flatnonzero(values == accepted)}
    if selected != {tuple(w) for w in choice["paths"]} or len(selected) != 2:
        raise ValueError("the station accepts an extraneous spectator or loses a signed tip")
    return values, accepted, LABELS


def menu_census(trees, choices):
    """Enumerate all fixed raw menus of up to three home-cell head or port queries."""
    # Include every home port even if it has no vacant degree reference. This
    # enlarged comparison menu gives the lower bound without an accessibility
    # assumption for the rejected alternatives. All chosen queries are physical.
    channels = [("head", e) for e in CELL_SEAMS] + [("occupation", p) for p in range(12)]
    distinguishing = set()
    splitting = 0
    for tree in trees:
        signatures = {}
        for w in tree.paths:
            changed = {edge(a, b) for a, b in zip(w, w[1:])}
            signature = sum(1 << i for i, e in enumerate(CELL_SEAMS) if e in changed)
            if w[-1] < 12:
                signature |= 1 << (len(CELL_SEAMS) + w[-1])
            signatures[w] = signature
        for choice in choices:
            left, right = map(tuple, choice["paths"])
            goal = signatures[left]
            splitting |= goal ^ signatures[right]
            distinguishing.update(goal ^ s for w, s in signatures.items() if w not in (left, right))
    counts = []
    matches = []
    for size in range(4):
        tried = 0
        passed = 0
        for subset in combinations(range(len(channels)), size):
            tried += 1
            mask = sum(1 << i for i in subset)
            if not (mask & splitting) and all(mask & difference for difference in distinguishing):
                matches.append([channels[i] for i in subset])
                passed += 1
        counts.append([tried, passed])
    return {"tested_and_passing_by_size": counts, "passing_menus": matches}


def run():
    boards = [federation(i) for i in range(3)]
    trees = [History(board, install(board, triangles(board)[0])[0]) for board in boards]
    choices = donor_selection(trees[0])["choices"]
    sectors = []
    for tree in trees:
        choices_report = {}
        for choice in choices:
            values, accepted, _ = codes(tree, choice)
            choices_report[choice["analyzer"]] = {"accepted_code": accepted,
                                                  "histories_per_code": np.bincount(values, minlength=8).tolist()}
        sectors.append({"cells": int(tree.board.cells), "reachable": len(tree.paths), "choices": choices_report})
    return {"physical_columns": native_columns(), "labels": LABELS, "sectors": sectors,
            "common_menu_census": menu_census(trees, choices)}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
