"""Conditional map from neutral replies. Keep the electric price of all 17 links."""

import json
from pathlib import Path

import numpy as np

from .. import charge as c
from .. import replay

WAIT = 7963
HERE = Path(__file__).parent
NEUTRAL = 4


def table_data():
    data = replay.stored()
    new = json.loads((HERE / "neutral.json").read_bytes())
    for key in ("unit", "commit", "charges"):
        assert data[key] == new[key]
    data["table"] = sorted(data["table"]+new["table"])
    return data


def table():
    data = table_data()
    turns = replay.columns(data)
    assert len(data["table"]) == 19*25
    np.testing.assert_allclose((abs(turns[:, 1:, 1:])**2).sum(axis=-1), 1,
                               rtol=0, atol=3e-14)
    # No route decision or neutral amplitude can read the colour of an upper.
    for i in (2, 3):
        np.testing.assert_array_equal(turns[:, i, 4], turns[:, 1, 4])
        np.testing.assert_array_equal(turns[:, 4, i], turns[:, 4, 1])
    return turns


def crossing(turns, field, a):
    """Two releases before the question. The intermediate stay and move interfere."""
    change = np.where(a == 5, 3, -1)
    stay, move = turns[9+field, a, NEUTRAL].T
    again, back = turns[9+field+change, NEUTRAL, a].T
    yes = move*(stay+again)
    no = stay**2+move*back
    np.testing.assert_allclose(abs(yes)**2+abs(no)**2, 1, rtol=0, atol=1e-13)
    return yes, no


def replay_path(offset, wait=WAIT):
    """Apply the Collider columns to each possible incoming layout, retaining all stops."""
    assert isinstance(wait, int) and wait >= 0
    turns = table()
    stock = np.full((84, 18), NEUTRAL)
    stock[:, :9] = np.where(c.LOWER, 5, 1)
    charge = np.asarray(replay.stored()["charges"])

    def fields():
        return offset+np.cumsum(charge[stock], axis=1)[:, :-1]

    f = fields()
    held = turns[9+f, 4, 4, 0].prod(axis=1)**wait
    through = [held]
    stopped = []
    for j in range(9):
        for edge in reversed(range(j, j+9)):
            assert np.all(stock[:, edge+1] == NEUTRAL)
            a = stock[:, edge]
            assert np.all((a == 5) | (a == 1))
            move, stay = crossing(turns, f[:, edge], a)
            other = np.delete(f, edge, axis=1)
            prefix = through[-1]*turns[9+other, 1, 1, 0].prod(axis=1)**2
            stopped.append(abs(prefix*stay)**2)
            through.append(prefix*move)
            stock[:, [edge, edge+1]] = stock[:, [edge+1, edge]]
            updated = fields()
            np.testing.assert_array_equal(np.delete(updated, edge, axis=1), other)
            f = updated
    np.testing.assert_array_equal(stock[:, 9:] == 5, c.LOWER)
    np.testing.assert_array_equal(f[:, 9:], c.fields(offset))
    np.testing.assert_allclose(sum(stopped)+abs(through[-1])**2, 1, rtol=0, atol=2e-9)
    return np.array(through), np.array(stopped)


def levels(offset):
    return np.column_stack((np.full(84, offset), c.fields(offset), np.full(84, offset-3)))


def exact(offset, wait=WAIT):
    """Product formula for the successful branch, including its constant boundary phase."""
    price = levels(offset)**2 / c.release.PHASE_DENOMINATOR
    g = c.release.RATE
    w = np.hypot(g, np.diff(price, axis=1)/2)
    envelope = (g*np.sin(2*w)/w).prod(axis=1)**9
    angle = ((wait+180)*price[:, 1:-1].sum(axis=1)
             + 657*price[:, 0]+(657+9*wait)*price[:, -1])
    return envelope*np.exp(-1j*angle)


def fidelity_bound(offset):
    """A lower bound for every pure input, including a reference."""
    z = exact(offset)
    magnitude = abs(z)
    # Unwrap with integer price numerators and the chosen multiple of 2 pi.
    residual = (WAIT+180)/108-24*np.pi
    span = abs(residual)*np.ptp(np.sum(c.fields(offset)**2, axis=1))
    assert span < np.pi
    a, b = magnitude.min(), magnitude.max()
    return np.cos(span/2)**2 * 4*a*b/(a+b)**2


if __name__ == "__main__":
    from .. import records

    data = replay.collider(neutral=True)
    data["table"] = [row for row in data["table"] if NEUTRAL in row[1:3]]
    records.save("passage/neutral.json", data)
    for o in (0, 1):
        for n in (WAIT, 0):
            path, failures = replay_path(o, n)
            print(o, n, abs(path[-1]-exact(o, n)).max(), fidelity_bound(o))
