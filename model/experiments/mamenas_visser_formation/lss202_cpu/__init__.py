"""Compiled replay of independent-stock Mamenas–Visser observer records."""

import ctypes as C
import os
from pathlib import Path
import shlex
import subprocess
import sys

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as mv
from .. import dynamic_slice as reference


def build_library(output, compiler=None, *, scalar_shake=False):
    """Compile for the host with FP64 contraction disabled."""
    output = Path(output).resolve()
    compiler = compiler or os.environ.get("CXX", "c++")
    arm = os.uname().machine in {"arm64", "aarch64"}
    architecture = "-mcpu=native" if arm else "-march=native"
    linkage = "-dynamiclib" if sys.platform == "darwin" else "-shared"
    defines = ["-DOPH_LSS_SCALAR_SHAKE"] if scalar_shake else []
    subprocess.run(
        [
            *shlex.split(compiler),
            "-std=c++20",
            "-O3",
            architecture,
            "-ffp-contract=off",
            *defines,
            "-fPIC",
            linkage,
            "-pthread",
            str(Path(__file__).with_name("kernel.cpp")),
            "-o",
            str(output),
        ],
        check=True,
    )
    return output


def _key_table(level, owners, order):
    if sys.byteorder != "little":
        raise ValueError("The compiled SHAKE lane layout requires a little-endian CPU")
    prefix = (
        reference.SCHEME.encode()
        + b"\0"
        + (reference.BASE + 100 + level).to_bytes(8, "big")
    )
    if len(prefix) != 49:
        raise ValueError(
            "The compiled SHAKE format requires the registered draw prefix"
        )
    padded = bytearray(112 * len(owners))
    for i, owner in enumerate(order):
        offset = 112 * i + 55
        padded[offset : offset + 52] = owners[owner].to_bytes(52, "big")
    keys = np.frombuffer(padded, np.uint8).reshape(-1, 112)
    keys[:, :49] = np.frombuffer(prefix, np.uint8)
    keys[:, 107] = 0x1F
    return keys.view(np.uint64)


def _edge_table(layout, index):
    rows = []
    for (p, q), (a, s, b, t) in layout.links.items():
        if not (0 <= p < 12 and 0 <= q < 12):
            raise ValueError("Gateway port outside the declared 12-port cell")
        if np.any((a < 0) | (a >= b) | (b >= len(index))):
            raise ValueError("External booking requires an ordered pair of owners")
        if np.any((s < 0) | (s >= 3) | (t < 0) | (t >= 3)):
            raise ValueError("Gateway slot outside the declared three neighbors")
        fields = s | (p << 8) | (t << 16) | (q << 24)
        rows.append(np.stack((index[a], index[b], fields), axis=1))
    if not rows:
        return np.empty((0, 3), np.uint32), np.empty(0, np.int64)
    edges = np.concatenate(rows)
    a, b, fields = edges.T
    for width, left, right in (
        (12, (fields >> 8) & 255, fields >> 24),
        (3, fields & 255, (fields >> 16) & 255),
    ):
        ends = np.concatenate((width * a + left, width * b + right))
        if np.any(np.bincount(ends) > 1):
            raise ValueError(
                "External bookings must use each port and slot at most once"
            )
    d = np.empty(len(index), np.int64)
    d[index] = layout.distance
    # Both endpoints are active and at least one is inside the outer ring.
    required = np.maximum(np.maximum(d[a], d[b]), 1 + np.minimum(d[a], d[b]))
    order = np.argsort(required, kind="stable")
    return edges[order].astype(np.uint32), required[order]


def _rotation_table(pairs):
    turns = np.zeros((12, 12, 8, 2, 3, 3), dtype=np.float64)
    for p, q in pairs:
        for count in range(1, 5):
            turn = reference.rotation(p, q, count)
            if np.any(turn.imag) or np.any(turn[:3, 3:]) or np.any(turn[3:, :3]):
                raise ValueError(
                    "The compiled engine requires real, sector-preserving turns"
                )
            turns[p, q, count - 1, 0] = turn[:3, :3].real
            turns[p, q, count - 1, 1] = turn[3:, 3:].real
        # The reference contrast saturates at sqrt(2) for counts 4 through 8.
        turns[p, q, 4:] = turns[p, q, 3]
    return turns


def _pointer(array):
    return C.c_void_p(array.ctypes.data)


class CpuSlice:
    """Prepare a certified coordinate slice for repeated exact-address replay."""

    def __init__(self, layout, level, *, library):
        if not 0 <= level <= 202:
            raise ValueError("Use a level from 0 to 202")
        owners = len(layout.owners)
        if not 0 < owners < 2**32:
            raise ValueError("The compiled engine requires 32-bit dense row indices")
        if (
            layout.distance.shape != (owners,)
            or not np.issubdtype(layout.distance.dtype, np.integer)
            or layout.distance.min() != 0
            or layout.distance.max() > layout.radius
        ):
            raise ValueError("Owner distance outside the supplied halo")
        self.seams = np.asarray(mv.LABELLING)
        if self.seams.shape != (30, 2) or np.any((self.seams < 0) | (self.seams >= 12)):
            raise ValueError("The compiled engine requires the declared 30 seam slots")
        self.seams = self.seams.astype(np.uint8)
        if not (
            np.array_equal(reference.X, [1, 0, 0, 0, 0, 0])
            and np.array_equal(reference.Y, [0, 0, 0, 1, 0, 0])
        ):
            raise ValueError(
                "The compiled engine requires the two heralded basis preparations"
            )
        self.kernel = C.CDLL(str(Path(library).resolve()))
        self.kernel.lss202_evolve.argtypes = [
            C.c_uint32,
            C.c_uint32,
            C.c_uint32,
            C.c_uint,
            C.c_bool,
            *([C.c_void_p] * 12),
        ]
        self.kernel.lss202_evolve.restype = C.c_int
        self.kernel.lss202_draw.argtypes = [
            C.c_void_p,
            C.c_uint32,
            C.c_uint8,
            C.c_uint8,
            C.c_void_p,
        ]
        self.kernel.lss202_draw.restype = None
        backend = getattr(self.kernel, "lss202_backend", None)
        if backend is None:
            self.backend = "unspecified"
        else:
            backend.argtypes = []
            backend.restype = C.c_char_p
            self.backend = backend().decode("ascii")
        self.layout = layout
        self.order = np.argsort(layout.distance, kind="stable")
        self.index = np.empty(len(self.order), np.int64)
        self.index[self.order] = np.arange(len(self.order))
        self.distance = layout.distance[self.order]
        self.edges, self.edge_distance = _edge_table(layout, self.index)
        if len(self.edges) >= 2**32:
            raise ValueError("The compiled engine requires 32-bit dense edge indices")
        self.keys = _key_table(level, layout.owners, self.order)
        self.words = reference.source_words(level, layout.owners, "native")[self.order]
        self.rotations = _rotation_table(set(mv.LABELLING) | layout.links.keys())

    def active_counts(self, sweeps):
        outer = self.layout.radius - np.arange(sweeps)
        return tuple(
            np.searchsorted(values, outer, side="right").astype(np.uint32)
            for values in (self.distance, self.edge_distance)
        )

    def draws(self, owner, sweep, family, slot):
        """Expose a prepared addressed draw for byte-exact hash cross-checks."""
        row = self.keys[self.index[owner]]
        values = np.empty(24, dtype=np.float64)
        self.kernel.lss202_draw(_pointer(row), sweep, family, slot, _pointer(values))
        return values if family == reference.READER else values[: reference.SHOTS]

    def evolve(self, core_radius, sweeps, arm="native", *, threads=1):
        """Report the same sign banks and detector words as dynamic_slice.evolve."""
        if (
            not 0 < sweeps < 2**32
            or not 0 <= core_radius <= self.layout.radius - sweeps
        ):
            raise ValueError(
                "The initial neighborhood must include one halo hop per sweep"
            )
        if arm not in reference.ARMS or not 0 < threads <= 1024:
            raise ValueError("Use a declared formation arm and 1 to 1024 workers")
        selected = np.flatnonzero(self.layout.distance <= core_radius)
        count = len(selected)
        n = len(self.order)
        active_cells, active_edges = self.active_counts(sweeps)
        owner_by_core = self.index[selected].astype(np.uint32)
        core_by_owner = np.full(n, count, dtype=np.uint32)
        core_by_owner[owner_by_core] = np.arange(count, dtype=np.uint32)
        words = self.words if arm != "blank" else np.zeros_like(self.words)
        banks = np.zeros((sweeps, count, 33), dtype=np.uint8)
        reader_words = np.zeros((sweeps, count, 2), dtype=np.uint16)
        metrics = np.empty(3, dtype=np.float64)
        status = self.kernel.lss202_evolve(
            n,
            count,
            sweeps,
            min(n, threads),
            arm == "native",
            *map(
                _pointer,
                (
                    self.keys,
                    words,
                    self.seams,
                    self.edges,
                    active_cells,
                    active_edges,
                    core_by_owner,
                    owner_by_core,
                    self.rotations,
                    banks,
                    reader_words,
                    metrics,
                ),
            ),
        )
        if status:
            raise RuntimeError("The compiled formation workers could not complete")
        margin, norm_error, sector_error = map(float, metrics)
        if max(norm_error, sector_error) > 2e-12:
            raise ArithmeticError(
                "Core stock failed its normalization or recorded sector check"
            )
        return {
            "owners": tuple(self.layout.owners[row] for row in selected),
            "words": words[owner_by_core],
            "sign_banks": banks,
            "click_words": reader_words,
            "norm_error": norm_error,
            "sector_error": sector_error,
            "minimum_draw_margin": margin,
        }
