"""Opt into the Collider's portable arithmetic for original arm64 archives."""

from contextlib import contextmanager
from contextvars import ContextVar
from hashlib import sha256
import json
from pathlib import Path
import struct
from subprocess import PIPE, Popen

import numpy as np

# muellerberndt/large-defect-collider, docs/kernel, LF-normalized JS.
REVISION = "5e1371f8276a9b01989c3dbc855c178da660f31d"
DIGEST = "457a90b5d40a0fd9300f14c3a5d97157f44fa1456ee09ad23bd8b7a906bcb6e6"
current = ContextVar("loom_arithmetic", default=None)


def verify(root):
    h = sha256()
    files = {f.relative_to(root).as_posix(): f for f in root.rglob("*.js")}
    for name, file in sorted(files.items()):
        h.update(
            name.encode() + b"\0" + file.read_bytes().replace(b"\r\n", b"\n") + b"\0"
        )
    if h.hexdigest() != DIGEST:
        raise ValueError(f"expected Collider docs/kernel at {REVISION}")


@contextmanager
def arithmetic(root):
    """Use one worker in this context. No law, observer or random stream changes."""
    root = Path(root).resolve()
    verify(root)
    with Popen(
        ["node", Path(__file__).with_suffix(".mjs"), root], stdin=PIPE, stdout=PIPE
    ) as p:
        token = current.set(Operations(p))
        try:
            yield
        finally:
            current.reset(token)
            p.stdin.close()
        if p.wait():
            raise RuntimeError("Collider arithmetic failed")


class Operations:
    def __init__(self, process):
        self.process = process
        self.active = None

    def send(self, op, n, *args):
        pipe = self.process.stdin
        pipe.write(struct.pack("<cI", op, n))
        for arg in args:
            pipe.write(arg)
        pipe.flush()

    def receive(self, size):
        block = self.process.stdout.read(size)
        if len(block) != size:
            raise EOFError("short reply from Collider arithmetic")
        return block

    def normal(self, before, native, after):
        """Check an independent replay of the exact PCG64 stream, including its end."""
        self.send(
            b"N",
            native.size,
            before["state"].to_bytes(16, "little"),
            before["inc"].to_bytes(16, "little"),
        )
        raw = self.receive(8 * native.size)
        end = int.from_bytes(self.receive(16), "little")
        if end != after["state"] or before["inc"] != after["inc"]:
            raise ArithmeticError("different PCG64 stream")
        replay = np.frombuffer(raw, "<f8").reshape(native.shape)
        # Only the tail's log1p can change the value of an accepted draw.
        changed = native != replay
        x = native[changed]
        if x.size and not np.all(
            np.isfinite(x)
            & (np.abs(x) >= 3.654152885361009)
            & (np.abs(x - replay[changed]) <= 2 * np.spacing(np.abs(x)))
        ):
            raise ArithmeticError("normal draw beyond tail rounding")
        return replay.copy()

    def matrices(self, count):
        block = self.receive(400 * count)
        return np.frombuffer(block, "<c16").reshape(count, 5, 5).copy()

    def turns(self, port, delta):
        port = np.asarray(port)
        if (
            port.ndim != 1
            or port.dtype.kind not in "ui"
            or np.any((port < 0) | (port >= 12))
        ):
            raise ValueError("one port number from 0 to 11 per seam")
        if delta.shape != (len(port),):
            raise ValueError("one opening contrast per port")
        self.send(
            b"T",
            len(port),
            np.ascontiguousarray(port, "u1"),
            np.ascontiguousarray(delta, "<f8"),
        )
        return self.matrices(len(port))

    def select(self, mesh):
        if mesh is self.active:
            return
        chart = json.dumps(mesh.chart).encode()
        self.send(b"M", len(chart), chart)
        self.active = mesh

    def evaluate(self, mesh, u):
        self.select(mesh)
        n = len(mesh.ends)
        self.send(b"E", n, matrices(u, n))
        return self.matrices(mesh.size), self.matrices(n)

    def step(self, mesh, u, e, flux, gradient):
        self.select(mesh)
        n = len(mesh.ends)
        if np.shape(flux) != (n,):
            raise ValueError("one transfer per seam")
        self.send(
            b"S",
            n,
            matrices(u, n),
            matrices(e, n),
            np.ascontiguousarray(flux, "<f8"),
            matrices(gradient, n),
        )
        return self.matrices(n), self.matrices(n)


def matrices(a, n):
    if a.shape != (n, 5, 5):
        raise ValueError("one five by five matrix per seam")
    return np.ascontiguousarray(a, "<c16")
