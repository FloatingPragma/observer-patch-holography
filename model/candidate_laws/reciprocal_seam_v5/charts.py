"""Certificate of the booked five-level current and of both lifts of each port map."""

import json
from functools import cache
from hashlib import sha256
from itertools import combinations, permutations
from math import pi

import numpy as np

from model.executable_model import carrier

from .base import archive
from .base import cyclotomic as exact
from .base.cell import port_service, probe_blades
from .base.delivery import Q

WORDS = "5a2c60a59c2ee4142c04240a2e927866aea42b4ca4a4d26ba7269ae73d427fd5"
TABLE = "7537d4f64fd7e4e39cc2ed1dc9587b0639efaa67f6c8f4ee206e61fcf82be13a"
TOL = 5e-12
PORTS = range(12)


def mul(a, b):
    return tuple(a[p] for p in b)


def proper_actions():
    """The sixty port maps of the cell that keep the orientation of its triangles."""
    seams = carrier.CELL_SEAMS
    near = {frozenset(s) for s in seams}
    faces = [
        f
        for f in combinations(range(12), 3)
        if all(frozenset(e) in near for e in combinations(f, 2))
    ]
    # Neighbouring triangles run through their common seam in opposite directions.
    direction = {}
    pending = [faces[0]]
    while pending:
        a, b, c = pending.pop()
        if any(e in direction for e in ((a, b), (b, c), (c, a))):
            continue
        for u, v in ((a, b), (b, c), (c, a)):
            direction[u, v] = (a, b, c)
        for u, v in ((a, b), (b, c), (c, a)):
            for f in faces:
                if {u, v} < set(f) and (v, u) not in direction:
                    w = next(p for p in f if p not in (u, v))
                    if set(f) != {a, b, c}:
                        pending.append((v, u, w))
    assert len(direction) == 60
    turned = {t for a, b, c in direction.values() for t in ((a, b, c), (b, c, a), (c, a, b))}
    proper = {
        tuple(g)
        for g in carrier.automorphisms(seams)
        if all(tuple(g[i] for i in f) in turned for f in direction.values())
    }
    assert len(proper) == 60
    return proper


@cache
def _entries():
    raw = (archive.TABLES / "atomic-rechart.json").read_bytes()
    if sha256(raw).hexdigest() != WORDS:
        raise ValueError("The source of booked port words changed")
    rows = json.loads(raw)["port_maps_and_native_word_witnesses"]
    return tuple((tuple(r["map"]), tuple(map(tuple, r["vertex_generator_words"]))) for r in rows)


@cache
def booked_generators():
    """Original oriented H[p] = P[p] − Q[p]. The returned array is read-only."""
    h = np.asarray(port_service())
    h.setflags(write=False)
    return h


def pulse(port, theta):
    """Positive phase convention exp(+i theta H_p) of base/make_tables.py."""
    if port not in PORTS:
        raise ValueError("Port outside the twelve-port cell")
    h = booked_generators()[port]
    return np.eye(5) + 1j * np.sin(theta) * h - 2 * np.sin(theta / 2) ** 2 * (h @ h)


@cache
def _opposites():
    h = booked_generators()[:, :3, :3]
    # The opposite three-level projector is its complex conjugate.
    pairing = np.max(abs(h[:, None] - h.conj()[None, :]), axis=(2, 3)) < TOL
    assert np.all(pairing.sum(axis=1) == 1)
    return tuple(map(int, pairing.argmax(axis=1)))


def vertex(port):
    return pulse(_opposites()[port], -2 * pi / 5) @ pulse(port, 2 * pi / 5)


def lifts():
    """Yield (permutation, chronological vertex word, unitary), twice per map."""
    primitives = [vertex(p) for p in PORTS]
    for perm, words in _entries():
        for word in words:
            u = np.eye(5, dtype=complex)
            for p in word:
                u = primitives[p] @ u
            yield perm, word, u


def _key(m):
    return tuple(x for row in m.to_list() for x in row)


def _exact_certificate():
    """Work in Q(zeta_60). Equality on two generating words propagates by composition."""
    proj, opposite = exact.turns()
    assert tuple(opposite) == _opposites()
    h = [exact.direct_sum(c, -w) for c, w in proj]
    ident = exact.identity(5)
    sign = exact.matrix(np.diag([1, 1, 1, -1, -1]).tolist())
    assert sum(h[1:], h[0]) == exact.matrix(np.diag([4, 4, 4, -6, -6]).tolist())
    brackets = [a * b - b * a for a, b in combinations(h, 2)]
    commuting = [
        (p, q)
        for (p, q), b in zip(combinations(PORTS, 2), brackets, strict=True)
        if b.is_zero_matrix
    ]
    assert commuting == [(p, q) for p, q in enumerate(opposite) if p < q]
    rank = exact.matrix([list(_key(a)) for a in h]).rank()
    bracket_rank = exact.matrix([list(_key(a)) for a in brackets]).rank()
    assert (rank, bracket_rank) == (12, 11)
    assert all(exact.trace(m) == exact.FIELD.zero for m in h + brackets)
    # The matrices have only two diagonal blocks. Their traceless span
    # has dimension at most 3^2+2^2-1. Full rank proves closure.
    blades = [exact.constant_matrix(b) for _, b in probe_blades()]
    slopes = exact.matrix([[exact.trace(b * g) for b in blades] for g in h])
    assert slopes.rank() == rank
    assert (
        exact.matrix([[exact.trace(b * exact.zero_flux(g)) for b in blades] for g in h]).rank()
        == 10
    )

    proper = proper_actions()
    assert len(_entries()) == len(proper) == 60
    assert proper == {p for p, _ in _entries()}
    lookup = {_key(m): p for p, m in enumerate(h)}
    turns, maps = [], []
    for p, q in enumerate(opposite):
        turn = exact.pulse(proj[q], -12) * exact.pulse(proj[p], 12)
        back = exact.pulse(proj[p], -12) * exact.pulse(proj[q], 12)
        assert turn * back == ident
        perm = tuple(lookup[_key(turn * m * back)] for m in h)
        assert perm in proper
        turns.append(turn)
        maps.append(perm)

    @cache
    def compile_word(word):
        if not word:
            return tuple(PORTS), ident
        previous, u = compile_word(word[:-1])
        p = word[-1]
        return mul(maps[p], previous), turns[p] * u

    reached = set()
    detector_slots = set()
    fixed = 0
    for perm, words in _entries():
        first, second = words
        assert set(first + second) <= {2, 6}
        g, u = compile_word(first)
        f, v = compile_word(second)
        assert g == f == perm and sign * u == v
        reached.update((_key(u), _key(v)))
        fixed += 2 * int(exact.zero_flux(u) == u)
        # The deposited detector chose a shortest word and its inverse.
        chosen = min(words, key=lambda w: (len(w), w))
        _, forward = compile_word(chosen)
        _, backward = compile_word(tuple(opposite[p] for p in reversed(chosen)))
        detector_slots.update((_key(forward), _key(backward)))
    assert len(reached) == 120 and detector_slots <= reached
    assert all(_key(m) in reached for m in turns)
    # Close under the two generating turns to rule out any further lifts.
    for _, words in _entries():
        for word in words:
            for p in (2, 6):
                assert _key(compile_word(word + (p,))[1]) in reached
    return dict(
        generator_rank=rank,
        response_rank=slopes.rank(),
        brackets=len(brackets),
        commuting_pairs=len(commuting),
        bracket_rank=bracket_rank,
        primitive_conjugations=len(turns) * len(h),
        proper_maps=len(proper),
        signed_lifts=len(reached),
        lifts_commuting_with_charge=fixed,
        distinct_detector_lifts=len(detector_slots),
        longest_word=max(len(w) for _, words in _entries() for w in words),
    )


def _plus(operators, blades):
    # Born plus probabilities on held references, with one unitary per row.
    overlap = np.trace(operators, axis1=-2, axis2=-1).conj()
    crossed = np.einsum("bij,...ji->...b", blades, operators)
    return 0.5 + (overlap[..., None] * crossed).imag / 25


def _panel():
    """Compare both arms of the detector on its 157 trials."""
    if archive.contract()["tables_sha256"] != TABLE:
        raise ValueError("The detector table changed")
    target = archive.table()["code"]
    h = booked_generators()
    blades = np.array([np.array(b, complex) for _, b in probe_blades()])
    turns = [pulse(p, pi / 6) for p in PORTS]
    trials = np.array(
        [np.eye(5)]
        + [x for t in turns for x in (t, t.conj().T)]
        + [turns[b] @ turns[a] for a, b in permutations(PORTS, 2)]
    )
    source = {(p, w): u for p, w, u in lifts()}
    charts = []
    for p, words in _entries():
        u = source[p, min(words, key=lambda w: (len(w), w))]
        charts.extend([u, u.conj().T])
    charts = np.asarray(charts)[:, None]
    outward = trials[None] @ charts
    returned = charts.conj().swapaxes(-1, -2) @ outward
    bank = np.stack([_plus(arm, blades) for arm in (outward, returned)], axis=-1)
    err = float(np.max(abs(bank - target)))
    assert err < TOL and bank.min() >= 0 and bank.max() <= 1
    assert np.max(abs(bank[:, 0, :, 1] - 0.5)) < TOL
    # Every corrected comparison on the supplied joint instrument.
    signed = bank[:, 1:25:2, :, 1] - bank[:, 2:25:2, :, 1]
    assert np.all(np.linalg.matrix_rank(signed, tol=TOL) == 12)
    averaged = h.mean(axis=0)
    traceless = np.einsum("bij,pji->pb", blades, h - averaged)
    assert np.linalg.matrix_rank(traceless, tol=TOL) == 11
    # Discard the electric mark of the complete operation, once at the end.
    # This is a comparison model, separate from the source probability table.
    pinch = Q[:, None] == Q[None, :]
    masked = []
    for arm in (outward, returned):
        plus = _plus(arm[:, 1:25] * pinch, blades)
        masked.append(plus[:, ::2] - plus[:, 1::2])
    corrected = np.linalg.matrix_rank(masked[1], tol=TOL)
    both = np.linalg.matrix_rank(np.concatenate(masked, axis=2), tol=TOL)
    assert np.all(corrected == 10)
    assert np.min(both) == 10 and np.max(both) == 12
    return dict(
        detector_slots=len(charts),
        trials_per_slot=len(trials),
        detector_probabilities=bank.size,
        maximum_error=err,
        corrected_joint_rank=12,
        centre_removed_rank=11,
        corrected_mark_discarded_rank=10,
        slots_at_rank_12_with_both_arms=int(np.sum(both == 12)),
        rank_11_slots=np.where(both == 11)[0].tolist(),
        rank_10_slots=np.where(both == 10)[0].tolist(),
    )


def run():
    return dict(
        words_sha256=WORDS,
        table_sha256=TABLE,
        algebra=_exact_certificate(),
        readings=_panel(),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
