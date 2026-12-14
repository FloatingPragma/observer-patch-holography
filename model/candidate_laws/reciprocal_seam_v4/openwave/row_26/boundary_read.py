"""Read the central source from the two ends of the six-holder colour guide."""

from itertools import product
from fractions import Fraction as R
from math import log
from pathlib import Path
import json
import numpy as np

from . import one_visit as guide, six_radii as s

OUT = Path(__file__).with_suffix(".json")
EYE = np.eye(3)
SWAP = np.eye(9)[np.arange(9).reshape(3, 3).T.ravel()]
TURN = (np.eye(9) + 1j * SWAP) / (1 + 1j)
BITS = np.array(list(product((0, 1), repeat=3)))
REF = np.prod(np.where(BITS, 1 / 3, 2 / 3), axis=1)


def receiver(first, last, correct=True):
    """Conditional effects for y,z on the neighbour and inward colour.

    Columns enumerate both old inputs. Average x, project the first read,
    trace the complement blank, propagate all three contacts. Do not
    condition on a particular x, second blank or final answer.
    """
    out = np.zeros((3, 3, 9, 9), complex)
    for x, tag in enumerate(first.T):
        xx = np.outer(tag, tag.conj())
        send = np.kron(tag[:, None], np.eye(9))
        v = np.kron(TURN, EYE) @ send
        for y, read in enumerate(first.T):
            if y == x:
                continue
            rest = np.kron(read[None, :].conj(), np.eye(9)) @ v
            for k, blank in enumerate(first.T):
                if k == x:
                    continue
                w = np.kron(TURN, EYE) @ np.kron(blank[:, None], TURN) @ rest
                for phase, weight in (
                    [(1, 0.7), (-1, 0.1), (1j, 0.2)] if correct else [(1, 1)]
                ):
                    u = (EYE + (phase - 1) * xx) @ w.reshape(3, -1)
                    a = (last.conj().T @ u).reshape(3, 9, 9)
                    # 1/3 per tag divided by 1/3 success. Two equally likely blanks.
                    out[y] += weight / 2 * (a.conj().transpose(0, 2, 1) @ a)
    return out


def controls():
    active = dict(guide.tables())
    for label in ("inner", "even_inner", "dephased", "outer", "middle", "three"):
        yield label, active[label]
    for sign in (1, -1):
        for a, b, name in [(2, 3, "core"), (1, 3, "phase")]:
            v = np.zeros(729, complex)
            v[3 ** (5 - a)] = 1
            v[3 ** (5 - b)] = sign * (1 if name == "core" else 1j)
            yield name + ("+" if sign == 1 else "-"), v[:, None] / np.sqrt(2)


def flags(rates):
    # Classical readout on the four terminal colours, ordered y,z,z,y.
    y, z, t, x = np.indices((3,) * 4).reshape(4, -1)
    return np.bincount(
        4 * (y == z) + 2 * (z == t) + (t == x), weights=rates.ravel(), minlength=8
    )


def record(z, tables):
    # First central exchange, with no intervention on that link.
    v = (z + 1j * z[s.SWAP[2]]) / (1 + 1j)
    w = v.reshape(3, 9, 3, 3, 3, -1).swapaxes(2, 3).reshape(3, 9, 9, -1)
    u = w.transpose(1, 2, 0, 3).reshape(81, -1)
    rho = (u @ u.conj().T).T.reshape(9, 9, 9, 9).transpose(0, 2, 1, 3).reshape(81, 81)
    joint = []
    for table in tables:
        both = (table @ rho @ table.T).real.reshape(3, 3, 3, 3).swapaxes(2, 3)
        assert abs(both.sum() - 1) < 1e-12 and both.min() > -1e-13
        joint.append(both)
    raw = np.mean([flags(x) for x in joint], axis=0) @ BITS
    # Common 1/4 visibility on all four letters (no change to either z).
    noisy = (EYE + np.ones((3, 3))) / 4
    rows = np.array(
        [flags((noisy @ x.reshape(3, 27)).reshape(27, 3) @ noisy) for x in joint]
    )
    local = rows.mean(axis=0) @ BITS
    p = 1 / 3 - 32 * (local - 1 / 3)
    a, b, c = raw
    score = 2 * (p.sum())
    assert abs(score - 2 + 16 * ((a - 1 / 3) + 4 * (b - 1 / 3) + (c - 1 / 3))) < 1e-11
    return raw, p, rows


def exact(x):
    y = R(float(x)).limit_denominator(1000000)
    assert abs(float(y) - x) < 1e-12
    return str(y)


def one_end_step(z):
    # Original reports at 0 and 5, and the effective report of 1 at 0.
    # Compute the entire probability row, including no mismatch.
    data = np.zeros((4, 3, 3))
    for j, basis in enumerate(guide.bases()):
        # Simulate the local decision as an instrument on the old neighbour.
        effects = np.zeros((3, 3, 3), complex)
        for a, tag in enumerate(basis.T):
            start = TURN @ np.kron(tag[:, None], EYE)
            for b, ray in enumerate(basis.T):
                if a != b:
                    op = np.kron(ray[None, :].conj(), EYE) @ start
                    effects[b] += op.conj().T @ op / 3
        x = z.reshape(3, 3, 27, 3, -1)
        y = np.einsum(
            "ai,bj,ikljr->aklbr", basis.conj().T, basis.conj().T, x, optimize=True
        )
        p = np.einsum("ailbr,kij,ajlbr->akb", y.conj(), effects, y, optimize=True).real
        assert abs(p.sum() - 1 / 3) < 1e-13
        for link, (i, k) in enumerate([(0, 1), (1, 2), (0, 2)]):
            hit = np.trace(p, axis1=i, axis2=k).sum()
            data[j, link] = [2 / 3, hit, 1 / 3 - hit]
    rates = 1 - 6 * data[:, :, 1].mean(0)
    return rates, data


def stationary(z):
    rates, rows = one_end_step(z)
    o, m, i = rates
    q = np.array([2 * o, 2 * o + m, o + m + i])
    D = s.RADII * (s.COUNTS[:, :3] @ q) / 2
    weights = np.array([[9, 9, 9], [87, 66, 45], [333, 186, 105]])
    assert np.allclose(D, weights @ rates)
    # Keep which question was asked. The private launch tag is not retained.
    tangent = rows - np.array([2 / 3, 1 / 9, 2 / 9])
    slope = -np.log([2 / 3, 1 / 9, 2 / 9]) @ tangent.mean(0).T
    # Each used slot contributes ln(2) * delta p / 4 in the bulk.
    # D includes the 1/4, while the actual slot counts do not.
    slots = 4 * weights / s.RADII[:, None]
    assert np.all(slots == np.floor(slots)) and max(slots.sum(axis=1)) <= 2400
    boundary = (slots @ slope) / (2400 * np.log(2))
    bulk = (D - weights.sum(1) / 3) / (2400 * s.RADII)
    assert abs(3 * boundary + 2 * bulk).max() < 1e-14
    return dict(
        apparent_omi=list(map(exact, rates)),
        bulk_per_ln2=list(map(exact, bulk)),
        end_per_ln2=list(map(exact, boundary)),
    )


def read():
    tables = [receiver(b, b, False).reshape(9, 81) for b in guide.bases()]
    cases = {}
    detector = guide.effects()
    for label, z in controls():
        raw, p, rows = record(z, tables)
        score = 2 * p.sum()
        direct = guide.trial(z, detector)["direct_sites"][1]
        assert abs(score - sum(direct[2:4]) / guide.UNIT) < 1e-11
        cases[label] = dict(
            stationary_only=stationary(z)
            if label in ("inner", "even_inner", "outer", "middle", "dephased", "three")
            else None,
            raw_v_u_w=list(map(exact, raw)),
            odd_l_c_r=list(map(exact, p)),
            Q_pair=exact(score),
            mask_per_basis=[[exact(y) for y in row] for row in rows],
        )

    # Weak change on the entire tracial reference. Include all failures.
    def rows(name):
        return np.array(
            [[float(R(x)) for x in row] for row in cases[name]["mask_per_basis"]]
        )

    delta = rows("inner") - rows("dephased")

    def entropy(x):
        return -np.mean(np.sum(x * np.log(x), axis=1)) / 9

    h = 1 / 128
    slope = -np.mean(np.sum(delta * np.log(REF), axis=1)) / 9
    assert abs(slope + log(2) / 1728) < 1e-13
    return dict(
        chart=s.chart(),
        clock_order="BAB",
        both_mismatches="1/9",
        profile_weights=[1, 4, 1],
        equal_visibility="1/4",
        cases=cases,
        weak=dict(
            step="1/128",
            boundary_slope_over_ln2="-1/1728",
            bulk_slope_over_ln2="1/1600",
            balance_factor="27/25",
            boundary_secant_1e15=round(
                1e15 * (entropy(REF + h * delta) - entropy(REF - h * delta)) / (2 * h)
            ),
        ),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
