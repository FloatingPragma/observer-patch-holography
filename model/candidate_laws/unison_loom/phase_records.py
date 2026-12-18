"""One-interval readings. Float signs never stand in for a detector response."""
from dataclasses import dataclass
import numpy as np

from ..chime import sphere
from . import reader
from .law import HERE, BOOKINGS
from .latency import packet


@dataclass
class Rings:
    key: str
    mesh: reader.Layout
    local: np.ndarray
    C: np.ndarray
    offers: np.ndarray
    stock: np.ndarray
    gains: np.ndarray
    close: np.ndarray
    opening: np.ndarray
    triplet: np.ndarray
    doublet: np.ndarray


def read(key):
    info, tape, y, gains, opening, closing, _, scaled = packet(key)
    mesh = reader.layout(info)
    n, t = mesh.n, len(y)
    # Use only the two ends' receipts and the signed ring incidence.
    C = np.sign(scaled)
    codes = sphere._codes(info).reshape(n, t, 3).transpose(1, 0, 2).astype(int)
    stock = codes[:, :, 0]//27
    b = tape['rate']
    return Rings(key, mesh, np.array(info['faces'][0]), C, tape['lo'] > tape['hi'],
                 stock, gains, closing @ C, opening @ C,
                 b[:, :, 0]+1j*b[:, :, 1], b[:, :, 2]+1j*b[:, :, 3])


def name(level, seed):
    return f'L{level}-{seed}'


def group(level):
    return [read(name(l, seed)) for l, seed in BOOKINGS if l == level]
