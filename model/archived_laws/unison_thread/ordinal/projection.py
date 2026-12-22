"""Exact checks of every strict ranking, including mixed comparisons across two rows."""

import json
import numpy as np

from . import read, flat

C = np.array([4, -3, 1, 1, -3], dtype="i8")
SITES = np.array([[1, 0, 0], [0, 0, 1], [0, 1, 0], [-4, -1, 3], [0, 0, 0]], dtype="i8")


def covers(rows, homes, subset):
    """Witness that no split with negative support {i,j} can have nonnegative moment."""
    others = sorted(set(range(5)) - set(subset))

    def side(i, j):
        result = {}
        mask = (rows[:, j] > rows[:, i]) & (rows[:, j] > rows[:, others].max(axis=1))
        for h in np.flatnonzero(mask):
            part = tuple(t for t in others if rows[h, t] < rows[h, i])
            if part and part not in result:
                result[part] = dict(
                    first=i,
                    last=j,
                    before=list(part),
                    source=int(homes[h]),
                    readings=rows[h].tolist(),
                )
        return result

    i, j = subset
    first = side(i, j)
    second = side(j, i)
    for a, x in first.items():
        for b, y in second.items():
            if set(a) | set(b) == set(others):
                return [x, y]
    return None


def exclusions(rows, homes):
    plain = flat.splits(rows, homes)
    nearest = {tuple(r["subset"]) for r in plain if r["which"] == "near"}
    far = {tuple(r["subset"]) for r in plain if r["which"] == "far"}
    if not (set(flat.SPLITS) <= nearest and all((i,) in far for i in range(5))):
        raise ValueError("singleton or pair missing")
    mixed = []
    for subset in read.PAIRS:
        if subset not in far:
            pair = covers(rows, homes, subset)
            if pair is None:
                return None
            mixed.append(dict(negative=list(subset), checks=pair))
    return mixed


def project(rows):
    """Supply five fixed sites and construct one rational point per source, if possible."""
    if not (np.all(C @ SITES == 0) and C.sum() == 0):
        raise ValueError("bad dependence")
    norms = (SITES * SITES).sum(axis=1)
    Q = int(C @ norms)
    ranks = np.lexsort((np.broadcast_to(C, rows.shape), rows), axis=1)
    csum = np.cumsum(C[ranks], axis=1)
    if np.any(csum.min(axis=1) >= 0):
        return None
    # Select an initial segment carrying negative total coefficient.
    first = csum.argmin(axis=1)
    high = np.argsort(ranks, axis=1) > first[:, None]
    report = rows.astype("i8") - rows.min(axis=1, keepdims=True)
    z = report + np.maximum(0, 1 - report @ C)[:, None] * high
    factor = z @ C
    if np.any(factor <= 0) or Q <= 0 or abs(z).max() > 10000:
        raise ValueError("positive bounded scale required")
    score = factor[:, None] * norms - Q * z
    numerator = score[:, [0, 2, 1]] - score[:, 4:5]
    denominator = 2 * factor
    # Verify all inequalities on integer squared distances.
    delta = numerator[:, None, :] - denominator[:, None, None] * SITES
    if abs(delta).max() > 10**8:
        raise ValueError("integer safety")
    distances = (delta**2).sum(axis=2)
    if np.any(
        (rows[:, :, None] < rows[:, None, :])
        & (distances[:, :, None] >= distances[:, None, :])
    ):
        raise ArithmeticError("wrong ordering")
    return numerator, denominator


def table(case, rows, homes):
    mixed = exclusions(rows, homes)
    fit = project(rows)
    if (mixed is None) == (fit is None):
        raise ValueError("inconclusive or contradictory answer")
    out = dict(
        table=case["table"],
        label=case["label"],
        centers=case["centers"],
        rows=len(rows),
        strict_comparisons=int((rows[:, :, None] < rows[:, None, :]).sum()),
        mixed=mixed,
    )
    if fit is not None:
        num, den = fit
        out["fit"] = dict(
            denominator_max=int(den.max()),
            example_source=int(homes[0]),
            example_row=rows[0].tolist(),
            numerator=num[0].tolist(),
            denominator=int(den[0]),
        )
    return out


def report():
    archive = read.HERE / "flat.json"
    cases = json.loads(archive.read_bytes())["cases"]
    info, tape, _, _ = read.run.receive(read.KEY, 0, read.ROOT)
    centers, groups = read.selection(info)
    out, back = read.sweep(*read.order.links(info, tape["lab"]), centers)
    checks = []
    for case in cases:
        targets = np.array(case["centers"])
        group = groups[case["corner"]]
        if not np.array_equal(centers[group], targets):
            raise ValueError("case names")
        rows = read.replies(
            out[:, :, group], back[:, :, group], int(case["table"] == "one_later")
        )[case["label"]]
        homes = np.flatnonzero(
            (rows.max(axis=1) <= info["passes"])
            & ~np.isin(np.arange(len(rows)), targets)
        )
        checks.append(table(case, rows[homes], homes))
    return dict(
        base=read.run.booking.digest(archive),
        sites=SITES.tolist(),
        coefficients=C.tolist(),
        checks=checks,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
