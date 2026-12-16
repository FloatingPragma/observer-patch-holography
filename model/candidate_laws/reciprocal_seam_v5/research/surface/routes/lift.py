"""First receipts plus three signed transfers. A finite dimension witness and its converse."""

from itertools import combinations

import numpy as np

from . import chart
from ...holography.receivers import stream
from ...holography.receivers.assess import HASH


def panel():
    """Both observations are prescribed in the archive. No fitted observer slots."""
    _, d, _ = stream.inputs()
    evidence = stream.read_verified("four.json", chart.FOUR, stream.HERE)
    if (evidence["manifest_sha256"] != stream.PIN or evidence["joined_sha256"] != HASH
            or tuple(evidence["receivers"]) != stream.PANEL):
        raise ValueError("Unbound witness")
    row = evidence["witness"]["1"]
    keys = stream.PANEL+(row["key"],)
    delay = np.zeros((8, 8), dtype=int)
    delay[:7, :7] = d
    delay[7, :7] = delay[:7, 7] = row["versions"]
    n = np.array([chart.displacement(k) for k in keys])
    # Each entry has a shortest contact route. Its steps cannot escape this chart.
    margin = (2**chart.DEPTH-1)-max(max(chart.mark(k).q) for k in keys)
    if margin <= 2*delay.max():
        raise ValueError("Possible exit and return")
    contacts = np.abs(n[:, None]-n[None, :]).sum(axis=2)
    if np.any(delay < contacts) or np.any((delay-contacts) % 2):
        raise ArithmeticError("Path inequality or parity")
    return keys, delay, n, margin


def exclusion(d, n):
    """Expose the one-dimensional kernel by a support at B, then use a triangle bound."""
    if not np.array_equal(n[:4], np.vstack((np.zeros(3), np.eye(3)))):
        raise ValueError("The home basis is not calibrated")
    if not np.array_equal(n[5]-n[4], n[1]):
        raise ValueError("Wrong orientation at the distant observer")
    if not np.all(d[0, 1:4] == 1) or not np.all(d[4, 1:4] == d[0, 4]-1):
        raise ValueError("Missing simultaneous support")
    if d[4, 5] != 1 or d[0, 5] != d[0, 4]-1:
        raise ValueError("Missing far support")
    multiplier, rem = divmod(int(d[0, 5]-n[5].sum()), 2)
    if rem:
        raise ValueError("Unexpected half step")
    a, b, c = n[5]+multiplier*n[1]
    if min(a, b-1, -c, multiplier) < 0:
        raise ValueError("Wrong signs for the certificate")
    lower = b*d[7, 2]-(b-1)*d[7, 0]-a*d[0, 1]+c*d[0, 3]-multiplier*d[4, 5]
    # The complementary support at X-A1 gives the same inequality directly.
    g_b = d[0, 7]-d[7, 2]
    if g_b != -d[0, 2]:
        raise ValueError("Missing second support")
    cap = a*d[0, 1]+b*g_b-c*d[0, 3]+multiplier*d[4, 5]
    if d[0, 7]-cap != lower:
        raise ArithmeticError("Primal and dual bounds disagree")
    return int(lower)


def five(d, n):
    """Keep the original three signed directions plus two measured distance columns."""
    rows = np.column_stack((n, d[:, 0], d[:, 7]-d[0, 7]))
    gap = rows[:, None, :]-rows[None, :, :]
    # Take the maximum of the two absolute count differences and all signed
    # axis differences, including zero as a fourth entry in the latter range.
    q = np.concatenate((gap[:, :, :3], np.zeros((8, 8, 1), dtype=int)), axis=2)
    distances = np.maximum(np.ptp(q, axis=2), np.max(abs(gap[:, :, 3:]), axis=2))
    if not np.array_equal(distances, d):
        raise ArithmeticError("Five-coordinate comparison failed")
    return rows


def hidden(d, n):
    """Withhold X to B- completely. Compute the compatible interval from the remaining data."""
    x, j = 7, 5
    middle = [i for i in range(len(n)) if i not in (x, j)]
    low = max(abs(d[x, i]-d[i, j]) for i in middle)
    high = min(d[x, i]+d[i, j] for i in middle)
    withheld = d.copy()
    withheld[x, j] = withheld[j, x] = -1
    lower = exclusion(withheld, n)
    return int(low), int(high), lower


def report():
    keys, d, n, margin = panel()
    low, high, prediction = hidden(d, n)
    measured = int(d[7, 5])
    if not low <= measured <= high or measured >= prediction:
        raise ArithmeticError("No separation")
    rows = five(d, n)
    # Check every forward and reverse comparison, independently of the maximum above.
    for i, j in combinations(range(len(keys)), 2):
        a, b, c, r, s = rows[i]-rows[j]
        if max(map(abs, (a, b, c, a-b, a-c, b-c, r, s))) != d[i, j]:
            raise ArithmeticError("Pair disagreement")
    return dict(keys=keys, counts=n.tolist(), margin=margin, triangle=(low, high),
                predicted_minimum=prediction, observed=measured, recovered=28)


if __name__ == "__main__":
    print(report())
