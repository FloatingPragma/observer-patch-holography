"""Local phase, record append and transmission by previous-version references."""

from contextlib import contextmanager
from contextvars import ContextVar
from hashlib import sha256

import numpy as np

from ..chime import memory

THETA = np.pi / 6
DU = THETA / np.log(3)


def load_changes(codes):
    return (codes // 3 % 3 != codes // 27).any(axis=-1)


_active_read = ContextVar("active_read", default=load_changes)


@contextmanager
def active_reads(trigger):
    """Scope one candidate's active read mask to its writer or replay."""
    token = _active_read.set(trigger)
    try:
        yield
    finally:
        _active_read.reset(token)


def changes(codes):
    """The same rule governs the physical read and the commitment check."""
    return _active_read.get()(codes)


def hashes(*arrays):
    """One SHA-256 per row, with fixed sizes and little-endian storage."""
    rows = np.concatenate(
        [np.ascontiguousarray(a).view("u1").reshape(len(a), -1) for a in arrays],
        axis=1,
    )
    return np.frombuffer(b"".join(sha256(row).digest() for row in rows), "u1").reshape(
        -1, 32
    )


class Versions:
    """Copy-on-write store. Duplicated measurements use one immutable payload.

    Each receiver imports the neighbours' preceding prefixes on every commit.
    During final delivery only payloads up to and including the stop propagate.
    """

    def __init__(self, log, flag, source):
        self.links = np.asarray(log["neighbors"], dtype="<i4")
        self.faces = np.asarray(log["faces"], dtype="<i4")
        self.slot = memory.chart(log)[2]
        n = len(self.links)
        self.n = n
        self.source = source
        self.phase = THETA
        self.basis = np.arange(n) % 2
        self.amplitude = np.ones(n, complex)  # ratio of the two amplitudes
        self.hands = []
        self.end = np.zeros(n, dtype="<i4")
        self.root = hashes(
            np.arange(n, dtype="<i4"),
            self.faces,
            self.links,
            np.asarray(log["partners"], dtype="<i4"),
            np.asarray(log["initial_loads"], dtype="u1"),
            np.asarray(log["ballots"], dtype="<i4"),
            np.full(n, flag, "u1"),
        )
        self.snapshots = [self.root]

    def pulse(self, active, ask):
        if np.any(ask & ~active):
            raise ValueError("read on halted program")
        if isinstance(self.source, np.random.Generator):
            self.amplitude[active] *= np.exp(-1j * self.phase)
            view = self.amplitude[ask]
            mean = np.where(self.basis[ask], view.imag, view.real)
            hand = np.zeros(self.n, dtype="i1")
            hand[ask] = np.where(self.source.random(len(mean)) < (1 + mean) / 2, 1, -1)
            self.amplitude[ask] = 1  # sharp read, followed by re-preparation
        else:
            hand = self.source[len(self.hands)]
            if np.any(np.abs(hand) != ask.astype(int)):
                raise ValueError("wrong read or missing hand")
        self.hands.append(hand)
        return hand

    def repair(self, codes, lo, hi, rate, close, flag, lab=None):
        """One admitted phase and one commit. All three contacts are retained."""
        hand = self.pulse(np.ones(self.n, bool), changes(codes))
        self.root = hashes(
            self.root,
            self.root[self.links],
            codes,
            np.asarray(lo[self.slot], dtype="<f8"),
            np.asarray(hi[self.slot], dtype="<f8"),
            np.asarray(rate[self.faces], dtype="<f8"),
            np.asarray(close[self.slot], dtype="<f8"),
            np.full(self.n, flag, "u1"),
            hand,
            *(() if lab is None else (np.asarray(lab, dtype="<i4"),)),
        )
        self.snapshots.append(self.root)

    def finish(self):
        """Stop new field samples. Deliver the last version and seal once empty."""
        T = len(self.hands)
        stop_root = self.root
        shared = np.frombuffer(sha256(stop_root.tobytes()).digest(), "u1")
        seen = [1 << i for i in range(self.n)]
        while np.any(self.end == 0):
            next_seen = []
            for own, (a, b, c) in zip(seen, self.links):
                next_seen.append(own | seen[a] | seen[b] | seen[c])
            active = self.end == 0
            seal = active & np.array([a == b for a, b in zip(seen, next_seen)])
            if any(next_seen[i].bit_count() != self.n for i in np.where(seal)[0]):
                raise ValueError("disconnected journal")
            # Only new origin handles belong to this delivery. Keep seal read local.
            digests = np.frombuffer(
                b"".join(
                    (a ^ b).to_bytes((self.n + 7) // 8, "little")
                    for a, b in zip(seen, next_seen)
                ),
                "u1",
            ).reshape(self.n, -1)
            hand = self.pulse(active, seal)
            # Every receiver has all the active packets at its first empty check.
            updated = hashes(self.root, digests, hand, seal[:, None] * shared)
            self.root = np.where(active[:, None], updated, self.root)
            self.end[seal] = len(self.hands)
            seen = next_seen
        return dict(
            hand=np.stack(self.hands),
            seal=self.end,
            active_root=stop_root,
            local_root=self.root,
            passes=np.array(T, dtype="<i4"),
        )


def audit(log, tape, saved):
    """Replay the public commitments without the private qubits or random seed."""
    from ..chime import sphere

    n, T = len(log["faces"]), log["passes"]
    flags = log["stop_flags"]
    codes = sphere._codes(log).reshape(n, T, 3)
    for t in range(T + 1):
        loads = (
            np.asarray(log["initial_loads"]) if not t else codes[:, t - 1, -1] // 3 % 3
        )
        word = int(np.any(loads == 0)) + 2 * int(np.any(loads == 2))
        if word != flags[t] or (word == 3) != (t < T):
            raise ValueError("wrong consent word")
    replay = Versions(log, flags[0], saved["hand"])
    for t in range(T):
        replay.repair(
            codes[:, t],
            *(tape[k][t] for k in ("lo", "hi", "rate", "close")),
            flags[t + 1],
            tape["lab"][t] if "lab" in tape else None,
        )
    for k, value in replay.finish().items():
        if not np.array_equal(saved[k], value):
            raise ValueError("bad commit " + k)
    return replay.snapshots


def check_seal(routes, T, who, origin, digest, hand, expected):
    """Recompute a recipient's own chain from actual arrivals and its last read."""
    n = len(routes)
    root = origin.tobytes()
    last = routes[-1][1]
    for step in range(1, last + 2):
        fresh = sum(1 << item for item, t, _ in routes if t == step)
        seal = step == last + 1
        raw = fresh.to_bytes((n + 7) // 8, "little")
        raw += bytes([int(hand) % 256 if seal else 0])
        raw += bytes.fromhex(digest) if seal else bytes(32)
        root = sha256(root + raw).digest()
    if root != expected.tobytes():
        raise ValueError(
            f"receiver {who} seal at {T + last + 1} does not match packets"
        )


class Relay:
    """All-origin front at home 0. Payload storage is shared by reference."""

    def __init__(self, log, receive):
        self.links = log["neighbors"]
        self.seen = [1 << i for i in range(len(self.links))]
        self.receive = receive
        self.opening = dict(
            faces=log["faces"], neighbors=self.links, partners=log["partners"]
        )
        self.delay = None

    def advance(self, journal, readings, root, flag):
        v = len(journal)
        if self.delay is None:
            prev = self.seen
            self.seen = [
                prev[i] | prev[a] | prev[b] | prev[c]
                for i, (a, b, c) in enumerate(self.links)
            ]
            if self.seen[0].bit_count() == len(self.links):
                self.delay = v
                self.receive.open(self.opening, v)
            return
        # Each entry in row t can reach 0 by v=t+delay along the same paths.
        i = v - self.delay - 1
        self.receive.step(
            v,
            root.tobytes().hex(),
            flag,
            journal[i].copy(),
            **{k: col[i].copy() for k, col in readings.items()},
        )
