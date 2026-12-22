"""Native seam postings, stationary monodromies and unfiltered Ramsey counts."""
from functools import cache
from hashlib import sha256
import math

import numpy as np
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser import candidate as law


POST_SHOTS = 2**48
READ_SHOTS = 2**21
EDGES = tuple(sorted(law.LABELLING))
ADDRESS = (0, 1, 5, 4, 2, 3)
STATIONS = ("east", "west")
IDENTITY = np.eye(3)


def rng(*keys):
    digest = sha256(repr(("OW17 stationary stocks v1", *keys)).encode()).digest()
    return np.random.default_rng(int.from_bytes(digest[:16], "big"))


def num(x):
    return round(float(x), 12)


def stock(x):
    return ((1 - x) * law.SECTORS[0] + x * law.SECTORS[1]) / 3


def sign_probability(x, y):
    return (1 - np.trace(stock(x) @ stock(y)).real) / 2


def active(signs):
    a, b, c = signs
    return math.sqrt(max(0., min(2., (4 * c - 2 * a - 2 * b) / POST_SHOTS)))


def bank_key(station, geometry, board, edge, x, y):
    return f"{station}/{geometry}/{board}/{edge[0]}-{edge[1]}/{x:g}-{y:g}"


@cache
def signed_bank(key, x, y):
    sampler = rng("calibrator", key)
    return tuple(int(sampler.binomial(POST_SHOTS, sign_probability(a, b)))
                 for a, b in ((x, x), (y, y), (x, y)))


@cache
def native(edge, s, commutator):
    full = law.seam_unitary(law.cell_seam_terms(edge), s, commutator=commutator)
    if np.max(np.abs(full.imag)) > 2e-13:
        raise ArithmeticError("expected the native real triplet representation")
    return full[:3, :3].real, full[3:, 3:].real


class Apparatus:
    def __init__(self, commutator=True):
        self.commutator = commutator
        self.banks = {}
        self._cycles = {}

    def posting(self, station, geometry, board, edge, x, y):
        if station == "exact":
            return math.sqrt(law.mismatch(stock(x), stock(y)))
        key = bank_key(station, geometry, board, edge, x, y)
        if key not in self.banks:
            self.banks[key] = list(signed_bank(key, x, y))
        return active(self.banks[key])

    def cycle(self, fractions, station, geometry, board, reverse=False):
        key = (tuple(fractions), station, geometry, board, reverse)
        if key in self._cycles:
            return self._cycles[key]
        edges = ((0, 1),) if geometry == "edge" else EDGES
        transfers = np.tile(IDENTITY, (len(fractions), 2, 1, 1))
        for i, j in reversed(edges) if reverse else edges:
            s = self.posting(station, geometry, board, (i, j), fractions[i], fractions[j])
            turn = native((i, j), s, self.commutator)
            for site in (i, j):
                transfers[site] = np.asarray(turn) @ transfers[site]
        self._cycles[key] = transfers
        return transfers


def angles(cycles):
    matrices = np.concatenate(cycles)
    return Rotation.from_matrix(matrices.reshape(-1, 3, 3)).magnitude().reshape(len(matrices), 2)


def modes(matrix):
    """For sorted eigenphases [-angle, 0, +angle] return a right eigenbasis."""
    v = Rotation.from_matrix(matrix).as_rotvec()
    theta = np.linalg.norm(v)
    if theta < 1e-14:
        return 0., IDENTITY.astype(complex)
    axis = v / theta
    first = IDENTITY[np.argmin(abs(axis))]
    first = first - axis * (axis @ first)
    first /= np.linalg.norm(first)
    other = np.cross(axis, first)
    lower = (first + 1j * other) / math.sqrt(2)
    basis = np.column_stack((lower, axis, lower.conj()))
    return float(theta), basis


def transfer_read(transfers, word):
    """Overlap of both full-payload alternatives after the supplied coherent SWAPs."""
    theta, z = [], np.ones(3, complex)
    for pair, sector in zip(transfers, word, strict=True):
        turn = pair[sector]
        angle, axes = modes(turn)
        diag = np.diag(axes.conj().T @ turn @ axes)
        phases = np.exp(1j * np.array([-angle, 0., angle]))
        if max(abs(diag - phases)) > 2e-11:
            raise ArithmeticError("the prepared clock ray fails its native period transfer")
        z *= diag.conj() * np.roll(diag, -1)
        theta.append(angle)
    return theta, z


def bank_counts(key, alternatives, periods):
    """All launches are retained; choose a blank-sector word, then one of three mode keys."""
    sampler = rng("observer", key)
    slots = list(alternatives)
    weights = np.full(3 * len(slots), 1 / (3 * len(slots)))
    data = {}
    for n in periods:
        counts = []
        for coordinate in ("X", "Y"):
            totals = sampler.multinomial(READ_SHOTS, weights).reshape(len(slots), 3)
            column = []
            for i, name in enumerate(slots):
                response = alternatives[name]
                z = response[n] if isinstance(response, dict) else response ** n
                part = z.real if coordinate == "X" else z.imag
                bright = sampler.binomial(totals[i], np.clip((1 + part) / 2, 0, 1))
                column.append(np.stack((bright, totals[i] - bright), axis=1).tolist())
            counts.append(column)
        data[str(n)] = counts
    return {"order":slots, "XY_word_mode_bright_dark":data}


def width_support(levels, fractions, seconds):
    """Ground-to-axial spans over all words with exactly 'seconds' sector-2 blanks."""
    fixed = sum(a[int(x)] for a,x in zip(levels, fractions, strict=True) if x in (0., 1.))
    vac = np.asarray([a for a,x in zip(levels, fractions, strict=True) if x not in (0., 1.)])
    delta = np.sort(vac[:,1] - vac[:,0])
    baseline = fixed + sum(vac[:,0])
    return [float(baseline + sum(delta[:seconds])),
            float(baseline + sum(delta[-seconds:] if seconds else []))]


def prepare_words(fractions):
    """Two equal-probability public face assignments, preserving each blank's fair marginal."""
    blank = np.flatnonzero(np.asarray(fractions) == .5)
    first = np.array([0 if x == .5 else int(x) for x in fractions])
    first[blank[::2]] = 1
    other = first.copy()
    other[blank] = 1 - first[blank]
    return [first.tolist(), other.tolist()]
