"""Finite opposite-register preparations for the five-source experiment.

The screen, sources, grants, rotors, collectors and receiver priorities are
supplied. The bounded 202 opening uses only the archived names and side graph.
No terminal stocks, payments, clock readings or pair pages enter a run.
"""

from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path

import numpy as np

if __package__:
    from .screen import Screen
else:
    from screen import Screen


PATCH = Path(__file__).parent / "data" / "L202-321-equal-stock-original.npz"
PATCH_SHA256 = "e5d72bb2418905261940c7cfcdf4a6c0548b8853fa45bbcbca634c82bbff833a"


@dataclass
class Opening:
    level: int
    placement: int
    seed: int
    names: list[int]
    sources: list[int]
    bea: int
    near: np.ndarray
    sink: int
    stock: np.ndarray
    hand: np.ndarray
    active: np.ndarray
    mask: np.ndarray
    priority: np.ndarray
    fallback_collector: int | None

    def address(self, i: int) -> list:
        """Recover the physical triangle name and lane from a compact register."""
        if not 0 <= i < self.sink:
            raise IndexError("A register must identify a triangle and lane")
        return [str(self.names[i // 2]), int(i % 2)]


def _geometry(level):
    if level == 202:
        if sha256(PATCH.read_bytes()).hexdigest() != PATCH_SHA256:
            raise ValueError("The frozen Level 202 patch has changed")
        with np.load(PATCH, allow_pickle=False) as data:
            # Last row of near is the absorbing boundary, with no home name.
            return list(map(int, data["homes"])), data["near"][:-1]
    if level not in range(6):
        raise ValueError("Choose a complete level 0–5 or the bounded 202 patch")
    screen = Screen(level)
    return list(range(screen.n_homes)), screen.across


def _sources(level, placement, count):
    # Match the draws of the archived probe, including the two draws before
    # choosing the five compact patch indices. Every source starts in lane 0.
    rng = np.random.default_rng(placement)
    faces = rng.choice(20, 5, replace=False)
    fractions = rng.random(5)
    if level == 202:
        homes = rng.choice(count, 5, replace=False)
    else:
        size = 4**level
        homes = faces * size + np.floor(fractions * size).astype(int)
    return (2 * homes).tolist()


def _check_contacts(near, active, sink):
    # Working contacts must be reciprocal. This lets a receiver find every
    # possible sender from its own three neighbours.
    h, k = np.nonzero(active[:, None] & (near != sink))
    v = near[h, k]
    if np.any((h % 2) == (v % 2)) or not np.all(
        (near[v] == h[:, None]).sum(axis=1) == 1
    ):
        raise ValueError("Expected reciprocal opposite-register contacts")

    # An infinite legal execution on a finite opening would fire one register
    # infinitely often. Cyclic service propagates this along each path to a
    # collector, contradicting finite funding.
    reaches = ~active
    while not reaches.all():
        expanded = reaches | reaches[near].any(axis=1)
        if np.array_equal(expanded, reaches):
            raise ValueError("A working component has no path to an absorber")
        reaches = expanded


def prepare(
    level, placement=1, *, seed=1477, stock=4, mute_fifth=False, reverse_priority=False
) -> Opening:
    """Create a fresh opening. Register 0 is Ada, the last row is a common sink.

    On each triangle side, a transfer crosses to the opposite register lane.
    Priority lists the possible senders at the receiver, padded with -1.
    Muting keeps the fifth location protected and suppresses only its label.
    """
    for name, value in (
        ("level", level),
        ("placement", placement),
        ("seed", seed),
        ("stock", stock),
    ):
        if type(value) is not int or value < 0:
            raise ValueError(f"{name} must be a nonnegative integer")
    names, across = _geometry(level)
    count = len(names)
    sink = 2 * count
    sources = _sources(level, placement, count)
    # Side 1 reaches triangle 3 after subdivision, triangle 5 on the base.
    bea = 2 * int(across[0, 1]) + 1
    protected = [0, bea // 2, *(h // 2 for h in sources)]
    drains = np.arange(count) % 257 == 139
    drains[protected] = False
    fallback = None
    if not drains.any():
        # Supplied small-sphere convention when the main recipe leaves no
        # absorber. Both lanes at the last unprotected triangle are drains.
        fallback = next(i for i in reversed(range(count)) if i not in protected)
        drains[fallback] = True
    active = np.r_[np.repeat(~drains, 2), False]
    if not 1 <= stock <= np.iinfo(np.int32).max // int(active.sum()):
        raise ValueError("Use positive grants whose total fits a signed 32-bit stock")
    loads = np.where(active, stock, 0).astype(np.int32)
    hand = np.random.default_rng(seed).integers(3, size=sink + 1, dtype=np.int32)
    mask = np.zeros(sink + 1, dtype=np.uint8)
    mask[sources] = [1, 2, 4, 8, 0 if mute_fifth else 16]

    # Physical IDs at Level 202 are unbounded Python integers. Only compact
    # array slots enter this int32 graph and the drain and priority recipes.
    near = np.full((sink + 1, 3), sink, dtype=np.int32)
    for lane in (0, 1):
        near[lane:sink:2] = np.minimum(sink, 2 * across + (1 - lane))
    near[~active[near]] = sink
    _check_contacts(near, active, sink)
    priority = np.sort(near, axis=1)
    priority[~active] = -1
    priority[priority == sink] = -1
    if reverse_priority:
        # Keep padding at the end also for one- and two-contact receivers.
        priority = np.sort(priority, axis=1)[:, ::-1].copy()
    return Opening(
        level,
        placement,
        seed,
        names,
        sources,
        bea,
        near,
        sink,
        loads,
        hand,
        active,
        mask,
        priority,
        fallback,
    )
