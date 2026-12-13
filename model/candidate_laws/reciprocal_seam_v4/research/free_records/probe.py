"""External charge comparison. Distinguish nonlocal response from a change of the bare term."""

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import cg, LinearOperator, eigsh

from ..tie_code.path import prefix
from .box import DEN, cli, hamiltonian, minimum, quartets, receipt


def links(sites, w, n):
    ranks = np.cumsum((sites[:, :, None] == np.arange(n - 1)).sum(axis=1), axis=1)
    return np.asarray(prefix(w), dtype=float)[ranks]


def susceptibility(h, e, z, f):
    # Columns are the individual cut readings times the source with the mean removed.
    y = (f - z**2 @ f) * z[:, None]
    regular = LinearOperator(
        h.shape, matvec=lambda v: h @ v - e * v + z * (z @ v), dtype=float
    )
    response = []
    for col in y.T:
        solve, flag = cg(regular, col, rtol=5e-12, atol=1e-14)
        assert flag == 0 and np.linalg.norm(regular @ solve - col) < 1e-10
        response.append(solve)
    chi = (4 / DEN) * (y.T @ np.array(response).T)
    np.testing.assert_allclose(chi, chi.T, atol=2e-11, rtol=0)
    assert np.linalg.eigvalsh(chi)[0] > -1e-10
    return chi, y.T @ y


def symmetric(h, e, z, f, load):
    change = 2 * f @ load / DEN

    # The same constant shift ||load||²/DEN occurs for both signs.
    def one(sign):
        return minimum(h + diags(sign * change), z)[0] - e

    return 1 + DEN * (one(1) + one(-1)) / (2 * (load @ load))


def voltage(h, z, f, window, epsilon):
    # An independently observable differential. Avoid cancellation of nearly
    # equal minimum energies by reading the induced field on the test links.
    field = f @ window

    def one(sign):
        _, u = minimum(h + diags((2 * epsilon * sign / DEN) * field), z)
        return float(u**2 @ field)

    return float(1 + (one(1) - one(-1)) / (2 * epsilon * (window @ window)))


def first_line(h, z, f, sites):
    # Locate a possible soft translation independently of the applied windows.
    values, basis = eigsh(h, k=3, which="SA", v0=np.ones(len(z)), tol=1e-13)
    gap = values[1] - values[0]
    v = basis[:, 1]
    assert abs(z @ basis[:, 0]) > 1 - 1e-10
    element = (z * v) @ f
    term = (4 / DEN) * np.outer(element, element) / gap
    x = sites.mean(axis=1)
    arms = sorted(float(((z + d * v) ** 2 @ x) / 2) for d in (-1, 1))
    return term, dict(
        gap=float(gap),
        next_gap=float(values[2] - values[0]),
        arm_centres=arms,
        weight=float(np.trace(term)),
    )


def scan(n, w, validate=True):
    sites, h = hamiltonian(n, w)
    e, z = minimum(h)
    f = links(sites, w, n)
    chi, cov = susceptibility(h, e, z, f)
    line, detail = first_line(h, z, f, sites)
    detail["fraction"] = float(np.trace(line) / np.trace(chi))
    # A one-gap model uses all static covariances, calibrated once to the trace.
    single = cov * np.trace(chi) / np.trace(cov)
    lower = w.index(5)
    dist = abs(sites - sites[:, lower, None])
    extent = np.sqrt(z**2 @ (dist**2).sum(axis=1) / 3)
    widths = []
    for width in range(1, n):
        windows = np.arange(n - 1)[None, :] - np.arange(n - width)[:, None]
        loads = ((windows >= 0) & (windows < width)).astype(float)

        def avg(chi):
            return float(1 - (loads @ chi * loads).sum() / loads.sum())

        result = dict(
            links=width,
            linear=avg(chi),
            without_lowest=avg(chi - line),
            separate=avg(np.diag(np.diag(chi))),
            one_gap=avg(single),
        )
        if validate and width in (1, 2, 4, 8, 16, n - 1):
            middle = loads[(len(loads) - 1) // 2]
            result["middle_linear"] = float(1 - middle @ chi @ middle / width)
            result["middle_unit"] = float(symmetric(h, e, z, f, middle))
            # Formal differential control. External real offsets are an extra instrument.
            result["middle_small"] = float(symmetric(h, e, z, f, middle * 0.01))
            result["middle_voltage"] = round(voltage(h, z, f, middle, 1e-6), 4)
        widths.append(result)
    return dict(
        lower=lower + 1,
        energy=e,
        first=detail,
        rms_colour_distance=float(extent),
        mean_diameter=float(z**2 @ (sites[:, -1] - sites[:, 0])),
        widths=widths,
    )


def run(mounted=False):
    boxes = []
    for n in (14, 18, 20):
        for w in list(quartets())[:2]:
            row = scan(n, w, False)
            peak = min(row["widths"], key=lambda v: v["without_lowest"])
            boxes.append(
                dict(
                    size=n,
                    lower=row["lower"],
                    rms_colour_distance=row["rms_colour_distance"],
                    peak_after_subtraction=peak["links"],
                    minimum_after_subtraction=peak["without_lowest"],
                    **row["first"],
                )
            )

    def rounded(x):
        if isinstance(x, dict):
            return {k: rounded(a) for k, a in x.items()}
        if isinstance(x, list):
            return [rounded(a) for a in x]
        return round(x, 6) if isinstance(x, float) else x

    return rounded(
        dict(
            path=receipt(mounted, 208, 24),
            shorter=boxes,
            orders=[scan(24, w) for w in quartets()],
        )
    )


if __name__ == "__main__":
    cli(run, __file__)
