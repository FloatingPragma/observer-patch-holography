"""Five-edge and whole-screen readings at receiver 0, independently delivered to 79."""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import brentq
from scipy.stats import chi2, ncx2, norm

from .. import records
from ..balance import work
from ..cycles import prices

HERE = Path(__file__).parent
TAIL = 0.01 / (4 * 25)


def kinetic(norm2, edges, tail=TAIL):
    """Invert ||Y||² / 3 ~ noncentral chi-square(edges, 4 K)."""
    x = norm2 / 3

    def limit(p):
        def residual(k):
            return ncx2.cdf(x, edges, 4 * k) - p

        if residual(0.0) <= 0:
            return 0.0
        hi = max(x, 1.0)
        while residual(hi) > 0:
            hi *= 2
        return brentq(residual, 0, hi)

    return [limit(1 - tail), limit(tail)]


def score(residual, path_var, kick_var):
    # Distinct opening errors, reused with opposite signs on adjacent differences.
    T = len(residual)
    bands = np.full((3, T), -path_var, dtype=float)
    bands[1] = 2 * path_var + kick_var
    bands[1, 0] -= path_var
    statistic = float(residual @ solve_banded((1, 1), bands, residual))
    upper = float(chi2.sf(statistic, T))
    two_sided = 2 * min(upper, float(chi2.cdf(statistic, T)))
    return dict(chi2=statistic, df=T, upper=upper, two_sided=two_sided)


def cut(y, meter):
    norm2 = float(y @ y)
    width = norm.isf(TAIL) * np.sqrt(15)
    return dict(norm2=norm2, K=kinetic(norm2, len(y)), S=[meter - width, meter + width])


def difference(after, before):
    return [after[0] - before[1], after[1] - before[0]]


def read(info, tape, controlled):
    loss, f, mesh = work.currents(info, tape)
    y, z = prices.instruments(tape)
    edges = records.memory.chart(info)[0]
    w = np.zeros(len(edges), int)
    w[[67, 68, 77, 81, 107]] = [1, -1, 1, -1, 1]
    b = prices.kick_matrix(mesh).T @ w
    np.testing.assert_array_equal(np.flatnonzero(b), [15, 29])
    np.testing.assert_allclose(b[[15, 29]], 1 / 3)
    flux, meter, loop = f @ w, y @ w, z @ b
    change = np.diff(meter, prepend=0)
    v = prices.LOOP_VAR * (b @ b)
    T = len(flux)
    times = [36, 84, 132, 180, 228, T] if controlled else [T]
    cuts = {str(t): cut(y[t - 1], meter[t - 1]) for t in times}
    out = dict(
        writes=T,
        path_flux=flux.tolist(),
        path_meter=meter.tolist(),
        loop=loop.tolist(),
        cuts=cuts,
        balance=score(change - flux + loop, 15, v),
        omit_transfers=score(change + loop, 15, v),
        omit_loops=score(change - flux, 15, 0),
    )
    if controlled:
        if T <= 228 or loss[:228].any():
            raise ValueError("incomplete preparation")
        out["moves"] = int(np.count_nonzero(f[36:228]))
        out["path_change"] = difference(cuts["228"]["S"], cuts["36"]["S"])
        out["terminal_change"] = difference(cuts[str(T)]["K"], cuts["36"]["K"])
    return out


def survey(root):
    cases = {
        key: read(info, tape, not key.endswith("/quiet"))
        for key, info, tape in records.cases(root)
    }
    if sum(len(c["cuts"]) for c in cases.values()) != 25:
        raise ValueError("changed comparison family")
    return dict(tail=TAIL, cases=cases)


if __name__ == "__main__":
    result = survey(Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "sample")
    print(json.dumps(result, indent=1, allow_nan=False))
