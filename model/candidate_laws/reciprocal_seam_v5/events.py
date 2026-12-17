"""Finite programs of recorded operations, their joint outcome weights and the effects observers read."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def require(test, message):
    if not test:
        raise ValueError(message)


@dataclass(frozen=True)
class Halt:
    label: str = "complete"


@dataclass(frozen=True)
class Step:
    name: str
    branches: tuple  # (public label, Kraus matrix, next program)


def compile_program(program, dimension):
    """Flatten the entire tree; hidden records can be mapped away afterwards."""
    if isinstance(program, Halt):
        return {(program.label,): np.eye(dimension, dtype=complex)}
    require(isinstance(program, Step), "unknown program constructor")
    require(
        len({label for label, _, _ in program.branches}) == len(program.branches),
        "duplicate primitive labels",
    )
    gram = np.zeros((dimension, dimension), complex)
    result = {}
    for label, k, next_program in program.branches:
        require(
            k.shape == (dimension, dimension) and np.isfinite(k).all(),
            "invalid native map",
        )
        gram += k.conj().T @ k
        for history, following in compile_program(next_program, dimension).items():
            result[(label, *history)] = following @ k
    require(
        np.max(np.abs(gram - np.eye(dimension))) < 2e-12,
        "incomplete primitive: retain refusal outcomes",
    )
    return result


def event_effect(branches, event):
    """The effect of all recorded histories that satisfy the event."""
    dim = next(iter(branches.values())).shape[0]
    return sum(
        (k.conj().T @ k for label, k in branches.items() if event(label)),
        np.zeros((dim, dim), complex),
    )


def runtime_law(branches, rho):
    """Probability of every recorded history on one normalized preparation."""
    require(
        np.max(np.abs(rho - rho.conj().T)) < 1e-12 and np.linalg.eigvalsh(rho).min() > -1e-12,
        "positive initial density required",
    )
    require(abs(np.trace(rho) - 1) < 1e-12, "normalized initial law required")
    weights = {label: float(np.trace(k @ rho @ k.conj().T).real) for label, k in branches.items()}
    require(
        min(weights.values()) > -1e-12 and abs(sum(weights.values()) - 1) < 2e-11,
        "runtime mass lost",
    )
    return weights


def unitary(name, u, following):
    """One recorded operation with a single outcome."""
    return Step(name, ((name, u, following),))
