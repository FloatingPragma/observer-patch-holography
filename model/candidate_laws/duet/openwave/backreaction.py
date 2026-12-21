"""All-history block-algebra comparison with the native phase labels coarsened."""

from collections import defaultdict
from copy import deepcopy
from itertools import product
import json
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..quantum.instrument import (
    Branch,
    WORK,
    event,
    opening,
    pair_branches,
    phase_projectors,
)
from ..receipts import same
from . import strict

RECEIPT = Path(__file__).with_suffix(".json")
IDENTITY = np.eye(5, dtype=complex)
TAGS = (0, 1, 2, 0, 4)
BLOCKS = np.array([0, 0, 0, 1, 1])
PAIR_BLOCKS = np.kron(BLOCKS, np.ones(5, int)) * 2 + np.tile(BLOCKS, 5)
Y = np.array([1 / 3] * 3 + [-1 / 2] * 2)


def blocks_of(key):
    """Keep every readiness and work answer. Merge only raw phase 0 and 3."""
    n = (len(key) - 2) // 2
    if not n:
        return key
    return (*key[: 2 + n], *(TAGS[j] for j in key[2 + n :]))


def groups(branches):
    result = defaultdict(list)
    for key, k in branches.items():
        result[blocks_of(key)].append(k)
    return result


def diagonal_factor(row, arbitrary=False, erase=False):
    """Right input factor for a phase intervention on an admitted load branch."""
    if row["kind"] != "load" or row["before"]["load"] == row["after"]["load"]:
        return np.ones(25, complex)
    if arbitrary:
        # Independent phases on the two transported block alternatives.
        a = np.exp(1j * np.array([0.37, -1.21])[BLOCKS])
        b = np.exp(1j * np.array([2.12, 0.82])[BLOCKS])
        result = np.kron(a, b)
        if row["outcome"] == "strict":
            result *= np.exp(1j * np.array([0.11, -0.73, 0.24, 1.19])[PAIR_BLOCKS])
        return result
    if erase:
        # Removing L from (L^* ⊗ L)SWAP requires the reciprocal inverse
        # on the INPUT, before the swap. The strict sign is its own inverse.
        e = row["before"]["electric"][0]
        link = np.exp(1j * e * Y / 3)
        result = np.kron(link.conj(), link)
        if row["outcome"] == "strict":
            result *= np.diag(duet.STRICT_SIGN)
        return result
    return np.ones(25, complex)


def local_certificate():
    allowed = BLOCKS[:, None] == BLOCKS[None, :]
    rows = []
    for home in (0, 1):
        projections = phase_projectors(home)
        for work in WORK:
            for labels in ((0, 3), (1,), (2,), (4,)):
                for i, j in zip(*np.where(allowed), strict=True):
                    effect = np.outer(IDENTITY[:, i], IDENTITY[:, j].conj())
                    dual = sum(
                        work @ projections[k] @ effect @ projections[k] @ work
                        for k in labels
                    )
                    np.testing.assert_allclose(dual[~allowed], 0, atol=1e-12, rtol=0)
                    rows.append(1)
    # A classical merge retains the mixture of two sharp outcomes. Replacing
    # the detector by their combined Lüders projector is a different operation.
    plus, _, _, minus, _ = phase_projectors(0)
    ground = np.outer(IDENTITY[:, 0], IDENTITY[:, 0].conj())
    merged = plus @ ground @ plus + minus @ ground @ minus
    coherent = (plus + minus) @ ground @ (plus + minus)
    np.testing.assert_allclose(np.diag(merged), [0.5, 0, 0, 0.5, 0], atol=1e-12, rtol=0)
    p = np.exp(-duet.BETA * (3 - duet.SCORES))
    gap = float(np.dot(p, (np.diag(merged) - np.diag(coherent)).real))
    assert gap > 0.01
    # A face is a tensor product of these same filters; each filter
    # preserves the local algebra for every matrix unit.
    ready_checks = 0
    law = opening(duet.graph())
    for q in (3, 3.5, 19):
        levels = [(int(2 * q) - 2 * a, -b) for a, b in duet.HAND_ENERGIES]
        _, amplitudes = law.readiness_amplitudes(levels)
        for amplitude in amplitudes:
            filter_matrix = np.diag(amplitude)
            for i, j in zip(*np.where(allowed), strict=True):
                effect = np.outer(IDENTITY[:, i], IDENTITY[:, j].conj())
                dual = filter_matrix.conj().T @ effect @ filter_matrix
                np.testing.assert_allclose(dual[~allowed], 0, atol=1e-12, rtol=0)
                ready_checks += 1
    return dict(
        local_matrix_unit_checks=len(rows),
        readiness_matrix_unit_checks=ready_checks,
        coherent_merge_ready_gap=gap,
    )


def pair_certificate(law, op):
    branches, row = pair_branches(law, op)
    keep = PAIR_BLOCKS[:, None] == PAIR_BLOCKS[None, :]
    i, j = np.where(keep)
    assert len(i) == 169
    # Entire dual action, not just IDENTITY or a chosen prepared state: row i of K
    # (conjugated) and row j of K give K^* |i><j| K.
    arbitrary = diagonal_factor(row, arbitrary=True)
    erased = diagonal_factor(row, erase=True)
    largest_off = 0.0
    largest_changed = 0.0
    for key, ks in groups(branches).items():
        dual = sum(np.einsum("ni,nj->nij", k[i].conj(), k[j]) for k in ks)
        off = float(np.max(np.abs(dual[:, ~keep])))
        assert off < 1e-12
        largest_off = max(largest_off, off)
        if key[:2] == (0, 0):
            for factor in (arbitrary, erased):
                relative = np.outer(factor.conj(), factor) - 1
                change = float(np.max(np.abs(dual * relative)))
                assert change < 1e-12
                largest_changed = max(largest_changed, change)
    return dict(
        pair=list(law.actors(op)),
        read_kind=op.kind,
        setting=op.choice,
        load=row["before"]["load"],
        e=row["before"]["electric"][0],
        admitted_outcome=row["outcome"],
        coarse_branches=len(groups(branches)),
        basis_effects=len(i),
        max_off_block=round(largest_off, 12),
        max_phase_change=round(largest_changed, 12),
    )


def charged_opening(graph, pair=(0, 1), sign=1):
    loads = (0, 1) if sign == 1 else (2, 1)
    law = opening(graph, pair=pair, loads=loads)
    law.hands[:] = IDENTITY[:, 4]
    # Preimage is pure upper. The receiving single at the lower home
    # has a positive phase-0 branch and thus a known coherent new ray.
    first = event(law, pair, int(sign == 1))
    row, replies = law.compare(first, Branch((0, 0, 2, 0)))
    assert row["outcome"] == "odd" and row["after"]["electric"] == [sign]
    assert replies[-1]["answer"] == 0 and replies[-1]["home"] == pair[0]
    return law


def pair_panel(graph):
    cases = []
    # Both fair directions and both assignments on each material axis.
    for pair in ((0, 1), (0, 4), (0, 6)):
        for loads, bit in product(((0, 2), (2, 0)), range(2)):
            law = opening(graph, pair=pair, loads=loads)
            cases.append(pair_certificate(law, event(law, pair, bit)))
        for sign in (-1, 1):
            law = charged_opening(graph, pair, sign)
            cases.append(pair_certificate(law, event(law, pair, int(sign == -1))))
        law = opening(graph, pair=pair)
        cases.append(pair_certificate(law, event(law, pair, 1)))
    # The local certificate covers both receiving phase bases. Also
    # check a complete pair dual in every additional realized parity/port combination.
    seen = set()
    for pair in ((0, 1), (0, 4), (0, 6)):
        p = graph[0].pair.tolist().index(list(pair))
        seen.add((int(graph[0].port[p]), pair[0] % 2, pair[1] % 2))
    for pair, port in zip(graph[0].pair, graph[0].port, strict=True):
        a, b = map(int, pair)
        signature = (int(port), a % 2, b % 2)
        if signature in seen:
            continue
        seen.add(signature)
        law = opening(graph, pair=(a, b), loads=(0, 2))
        cases.append(pair_certificate(law, event(law, (a, b), 0)))
    assert len(seen) == 12
    floor = opening(graph, loads=(0, 1), reserves=(6, 6))
    cases.append(pair_certificate(floor, event(floor, (0, 1), 1)))
    law = charged_opening(graph)
    cases.append(pair_certificate(law, event(law, (0, 1), 1)))
    cases.append(pair_certificate(law, event(law, (0, 1), 0, "reserve")))
    return cases


def raw_link_control(graph):
    law = charged_opening(graph)
    op = event(law, (0, 1), 0)
    branches, row = pair_branches(law, op)
    assert row["before"]["electric"] == [1] and row["after"]["electric"] == [0]
    ray = np.kron(law.hands[0], law.hands[1])
    erased_factor = diagonal_factor(row, erase=True)

    def phase_vector(v):
        probabilities = np.zeros(5)
        for key, k in branches.items():
            if key[:2] == (0, 0):
                probabilities[key[-1]] += np.linalg.norm(k @ v) ** 2
        return probabilities / probabilities.sum()

    native = np.zeros(5)
    for work in range(3):
        trial = deepcopy(law)
        _, q = trial.compare(op, Branch((0, 0, work)))
        assert q[-1]["home"] == 1 and q[-1]["analyser"] == "native"
        native += q[2]["probabilities"][work] * np.array(q[-1]["probabilities"])
    removed = phase_vector(ray * erased_factor)
    np.testing.assert_allclose(native, phase_vector(ray), atol=1e-12, rtol=0)
    merged = [native[0] + native[3], native[1], native[2], native[4]]
    counterpart = [removed[0] + removed[3], removed[1], removed[2], removed[4]]
    np.testing.assert_allclose(merged, counterpart, atol=1e-12, rtol=0)
    assert abs((native[0] - native[3]) - (removed[0] - removed[3])) > 0.01
    return dict(
        electric=row["before"]["electric"][0],
        raw_native=native.tolist(),
        raw_removed=removed.tolist(),
        merged=merged,
        native_phase_contrast=float(native[0] - native[3]),
        removed_phase_contrast=float(removed[0] - removed[3]),
    )


def strict_control(graph):
    law, op = strict.prepare(graph, (0, 2), 1, 0)
    branches, row = pair_branches(law, op)
    ray = np.kron(law.hands[0], law.hands[1])
    table, _, _ = strict.direct(law, op, strict.distribution(branches, [ray]))
    erased = strict.distribution(branches, [diagonal_factor(row, erase=True) * ray])

    def merged(t):
        out = np.zeros((3, 3, 5, 5))
        for i, j in product(range(5), repeat=2):
            out[:, :, TAGS[i], TAGS[j]] += t[:, :, i, j]
        return out

    np.testing.assert_allclose(merged(table), merged(erased), atol=1e-12, rtol=0)
    native = strict.summarize(table, 0)
    removed = strict.summarize(erased, 0)
    assert native["xz"] > 0.75 and abs(removed["xz"]) < 1e-12
    return dict(
        native_xz=native["xz"],
        removed_xz=removed["xz"],
        native_given_tags=native["x_given_lower_or_upper"],
        removed_given_tags=removed["x_given_lower_or_upper"],
    )


def ledger_control(graph):
    charged = charged_opening(graph)
    fresh = opening(graph, loads=(1, 0), reserves=tuple(map(int, charged.reserve2[:2])))
    fresh.hands[:2] = charged.hands[:2]
    outputs = []
    for law in (charged, fresh):
        op = event(law, (0, 1), 0)
        row, _ = law.compare(op, Branch((0, 0, 2, 4)))
        assert row["outcome"] == "odd"
        assert abs(np.vdot(law.hands[1], IDENTITY[:, 4])) > 0.999999
        _, reads = law.compare(event(law, (1, 5), 0, "reserve"), Branch((0, 0)))
        outputs.append(
            dict(
                e_before=row["before"]["electric"][0],
                recipient_price2=row["after"]["reserve2"][1],
                next_ready=reads[0]["probabilities"][0],
            )
        )
    assert outputs[0]["recipient_price2"] == outputs[1]["recipient_price2"] + 2
    assert outputs[0]["next_ready"] < outputs[1]["next_ready"]
    return outputs


def two_step_control(graph):
    law, op = strict.prepare(graph, (0, 2), 1, 0)
    first, row = pair_branches(law, op)
    after = deepcopy(law)
    after.apply(op)
    second, _ = pair_branches(after, event(after, (0, 1), 0))
    ray = np.kron(law.hands[0], law.hands[1])
    alternative = diagonal_factor(row, erase=True) * ray
    difference = 0.0
    mass = 0.0
    cases = 0
    for key, maps in groups(first).items():
        if key[:2] != (0, 0):
            continue
        for final in second.values():
            native = sum(float(np.linalg.norm(final @ k @ ray) ** 2) for k in maps)
            erased = sum(
                float(np.linalg.norm(final @ k @ alternative) ** 2) for k in maps
            )
            difference = max(difference, abs(native - erased))
            mass += native
            cases += 1
    assert difference < 1e-12
    return dict(
        coarse_histories=cases,
        matched_first_ready_probability=mass,
        max_difference=round(difference, 12),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    return dict(
        local=local_certificate(),
        pairs=pair_panel(graph),
        raw_link=raw_link_control(graph),
        raw_strict=strict_control(graph),
        changed_ledger=ledger_control(graph),
        two_step=two_step_control(graph),
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Backreaction receipt changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
