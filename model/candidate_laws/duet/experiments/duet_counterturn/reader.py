"""Read the two incoming signs from the released packet books."""

from dataclasses import dataclass
from functools import lru_cache
import gzip
from hashlib import sha256
import numpy as np
from ...openwave.calorimeter import arrival, flight
from .release import COPIES, FILES, PANELS, WAIT_COPIES, WAIT_FILES, WAIT_PANELS

WAIT_PINS = (
    "69803d71862d8c05eca2d1c3feb667291226a7109ae5d666ab25e16c89cbbd2a",
    "d0a69be6f9c0d668c7c8cfa20f73c00f56203255c6f1ef4cafb4520acb9271c0",
)

PINS = (
    "380ec18fdc80eaad6d3d7015fff287fdf6604b25319fefe3a5c646281a2211e5",
    "2b68ab7d37bc8a0f0d4b0cdfa87a874d24adc96cdc26f0508f730fb09f1d0c68",
)


def records(raw, offset):
    sites, faces, ports = arrival.locations()
    while offset < len(raw):
        setting, flags, status, lo, hi = raw[offset : offset + 5]
        kind, local = divmod(setting, 60)
        if kind > 2:
            raise ValueError("Unknown contact")
        address, choice = divmod(local, 5 if kind == 1 else 2)
        homes = (faces if kind == 1 else sites)[address]
        mask = flags & 31
        n = 2 * (flags >> 5)
        offset += 5 + n
        prices = lo + 256 * hi
        label = flight.OUT[status]
        if mask >= 1 << len(homes) or (label == "waiting") != (
            mask + 1 != 1 << len(homes)
        ):
            raise ValueError("Invalid reply mask")
        if prices >= 1 << (2 * len(homes)) or offset > len(raw):
            raise ValueError("Incomplete price record")
        if (
            n not in (0, 2, 4)
            or (n == 4) != (label == "strict")
            or (n == 2 and label != "odd")
        ):
            raise ValueError("Unexpected receiving tag")
        yield homes, choice, (
            ports[address] if kind == 0 else None
        ), mask, label, prices, n, offset
        if label == "strict":
            return
    raise ValueError("Missing strict meeting")


def read_one(raw, start, opening):
    """Mark each question on the hand that actually takes it. The detector
    gets only the two starting addresses, contact conventions and reports."""
    holder = list(opening)
    words = [[], []]
    count = np.zeros((2, 4, 4), int)
    moves = [0, 0]
    for homes, choice, port, mask, label, prices, n, end in records(raw, start):
        for j, h in enumerate(holder):
            if h not in homes:
                continue
            pos = homes.index(h)
            price = (prices >> (2 * pos)) & 3
            count[j, 0, price] += 1
            if (mask >> pos) & 1:
                count[j, 1, price] += 1
                if h == opening[j]:
                    count[j, 2, price] += 1
            elif h != opening[j]:
                # The holder is identified before the operation, including
                # on a return request that a participant refuses.
                count[j, 3, price] += 1
            if label in ("odd", "strict"):
                if port is None or (label == "odd" and holder[1 - j] in homes):
                    raise ValueError("Unmatched transfer")
                words[j].append((port, (2 * choice - 1) * (1 - 2 * pos)))
                if n == 2:
                    holder[j] = homes[1 - pos]
                    moves[j] += 1
    if tuple(holder) != tuple(opening) or set(homes) != set(holder):
        raise ValueError("Return did not reach its original endpoints")
    # A strict transfer sends each hand to the other home.
    axes = [amplitudes(tuple(w)) for w in words]
    tags = raw[end - 2 : end]
    outcomes = [tags[1 - homes.index(h)] for h in holder]
    if not set(outcomes) <= {0, 3, 4}:
        raise ValueError("Terminal tag outside the upper prediction")
    return count, moves, axes, [int(y == 4) for y in outcomes], end


@lru_cache(maxsize=4096)
def amplitudes(word):
    # Recover the two launch projectors from the calibrated material turn.
    # No axis register or accumulated phase from the simulation is supplied.
    eye = np.eye(2)
    proj = (arrival.turn(1, 1) - eye) / np.expm1(-1j * np.pi / 6)
    row = eye[1]
    for port, sense in reversed(word):
        row = row @ arrival.turn(port, sense)
    return (row @ (eye - proj))[1], (row @ proj)[1]


@dataclass
class Book:
    questions: np.ndarray
    ticks: np.ndarray
    at_home: np.ndarray
    away_waits: np.ndarray
    moves: np.ndarray
    amplitudes: np.ndarray
    tags: np.ndarray
    settings: np.ndarray
    events: int

    def phase(self, steps, marks=None):
        return ((self.ticks if marks is None else marks) @ steps) * np.array([1, -1])

    def predict(self, phase):
        a, b = self.amplitudes[..., 0], self.amplitudes[..., 1]
        return np.clip(abs(a + b * np.exp(-2j * phase)) ** 2, 0, 1)


@lru_cache(maxsize=2)
def read(waits=False):
    raw = [
        gzip.decompress(path.read_bytes()) for path in (WAIT_FILES if waits else FILES)
    ]
    if tuple(sha256(r).hexdigest() for r in raw) != (WAIT_PINS if waits else PINS):
        raise ValueError("Unexpected archive digest")
    # Verify the matched histories, retaining different responses.
    counts = []
    moves = []
    amplitudes_list = []
    tags = []
    settings = []
    start = events = 0
    for a, b, _ in (WAIT_PANELS if waits else PANELS):
        for _ in range(WAIT_COPIES if waits else COPIES):
            c, m, u, y, end = read_one(raw[1], start, (a, b))
            if raw[0][start : end - 2] != raw[1][start : end - 2]:
                raise ValueError("Earlier records disagree")
            control = raw[0][end - 2 : end]
            if not set(control) <= {0, 3, 4}:
                raise ValueError("Invalid control tag")
            counts.append(c)
            settings.append(raw[1][end - 9] % 2)
            moves.append(m)
            amplitudes_list.append(u)
            tags.append([[int(control[int(h == min(a, b))] == 4) for h in (a, b)], y])
            events += (end - start - 4 - 2 * sum(m)) // 5
            start = end
    if any(start != len(r) for r in raw):
        raise ValueError("More records than registered")
    q, t, h, away_waits = np.moveaxis(np.asarray(counts), 2, 0)
    return Book(
        q,
        t,
        h,
        away_waits,
        np.asarray(moves),
        np.asarray(amplitudes_list),
        np.moveaxis(np.asarray(tags), 1, 0),
        np.asarray(settings),
        events,
    )
