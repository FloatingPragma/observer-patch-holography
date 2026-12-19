"""A fixed home reader. Only the evaluator constructs and matches trials."""

import numpy as np
from scipy.linalg import solve

from ....observer import memory
from . import response, windows

GAPS = np.arange(1, 33)
RIDGE = .03


def extract(faces, tape, home):
    """Check sorted addresses against the three slots sent by this origin."""
    edges, _, slots, directions = memory.chart(dict(faces=faces))
    face = np.asarray(faces[home])
    corners = np.sort(face)
    a, b, c = corners
    sides = [(a, b), (b, c), (a, c)]
    lookup = {tuple(edge): i for i, edge in enumerate(response.sides(faces))}
    sites = [lookup[p] for p in sides]
    sent = {}
    for i, slot in enumerate(slots[home]):
        pair = tuple(edges[slot][::directions[home, i]])
        if pair != (face[i], face[(i+1) % 3]):
            raise ValueError("side orientation")
        sent[tuple(sorted(pair))] = tape["close"][:, slot]
    packet = tape["rate"][:, face][:, face.argsort()]
    local = np.column_stack([packet[:, :, 1], packet[:, :, 2], *(sent[p] for p in sides)])
    direct = np.column_stack([tape["rate"][:, corners, k] for k in (1, 2)]
                             + [tape["close"][:, sites]])
    if not np.array_equal(local, direct):
        raise ValueError("wrong address")
    return local


def samples(data):
    n = max(0, len(data) - 32)
    return data[:n], data[np.arange(n)[:, None] + GAPS, :3]


def train(data, *, independent=False, terminal=False):
    x, ends = samples(data)
    n = len(x)
    if not n or not np.isfinite(data).all():
        raise ValueError("invalid calibration")
    scale = np.sqrt(np.mean(x*x, axis=0))
    if not np.all(np.isfinite(scale) & (scale > 0)):
        raise ValueError("invalid scale")
    z = x / scale
    model = []
    for y in ends.transpose(1, 0, 2):
        if terminal:
            beta = np.zeros((9, 3))
        elif independent:
            design = np.vstack([z, np.sqrt(n*RIDGE)*np.eye(9)])
            beta = np.linalg.lstsq(design, np.vstack([y, np.zeros((9, 3))]),
                                   rcond=None)[0] / scale[:, None]
        else:
            beta = solve(z.T @ z/n + RIDGE*np.eye(9), z.T @ y/n,
                         assume_a="pos") / scale[:, None]
        error = y - x @ beta
        v = error.T @ error/n
        cov = v + RIDGE*v.trace()/3*np.eye(3)
        if not np.isfinite(cov).all() or cov.trace() <= 0:
            raise ValueError("invalid covariance")
        if independent:
            factor = np.linalg.cholesky(cov)
            logdet = 2*np.log(factor.diagonal()).sum()
        else:
            factor = solve(cov, np.eye(3), assume_a="pos")
            logdet = np.linalg.slogdet(cov)[1]
        model.append((beta, factor, logdet))
    return model


def scores(model, x, y, *, independent=False):
    out = []
    for beta, factor, logdet in model:
        residual = y - x @ beta
        if independent:
            white = np.linalg.solve(factor, residual.T)
            square = (white**2).sum(axis=0)
        else:
            square = ((residual @ factor)*residual).sum(axis=1)
        out.append(-.5*(square + logdet))
    result = np.column_stack(out)
    if not np.isfinite(result).all():
        raise ValueError("invalid scores")
    return result


def trials(models, data):
    regular, terminal, check = models
    opening, ends = samples(data)
    n = len(opening)
    order = np.random.default_rng(42).permutation(n*32)
    y = ends.reshape(-1, 3)[order]
    x = opening[order//32]
    banks = {}
    for name, fit, start, end in [
        ("home", regular, x, y),
        ("rotated", regular, np.roll(opening, n//2, axis=0)[order//32], y),
        ("cycled", regular, x, np.roll(y, 1, axis=1)),
        ("zero", regular, np.zeros_like(x), y),
        ("terminal", terminal, x, y),
    ]:
        result = scores(fit, start, end)
        if name == "home":
            subset = order < 32
            other = scores(check, start[subset], end[subset], independent=True)
            np.testing.assert_allclose(result[subset], other, atol=1e-8, rtol=1e-10)
            np.testing.assert_array_equal(result[subset].argmax(1), other.argmax(1))
        result = result[order.argsort()].reshape(n, 32, 32)
        result.flags.writeable = False
        banks[name] = result
    return banks


def published(model, tape, corners, reference):
    audit = windows.audit_bank(model, tape, corners, 0)
    if reference is not None and dict(reference, home=None) != dict(audit, home=None):
        raise ValueError("published counts changed")
    bank, keep = windows.restrict(model, corners)
    n = len(tape["rate"]) - 32
    rate = tape["rate"][:, corners, 1]
    pred = np.stack(list(windows.templates(
        bank, rate[:n].T, tape["close"][:n, keep].T,
        tape["rate"][:n, corners, 2].T)), axis=1)
    end = rate[np.arange(n)[:, None] + GAPS]
    answer = windows.classify(pred, end)
    np.testing.assert_array_equal((answer == GAPS-1).sum(0), audit["exact"])
    long = windows.classify(pred[:, 8:], end[:, 8:])
    return [int(sum(audit["exact"])), int((long == GAPS[8:]-9).sum())]


def measure(bank, low=0):
    values = bank[:, low:, low:]
    n, width, _ = values.shape
    answer = values.argmax(2)
    truth = np.arange(width)
    counts = np.bincount((truth*width + answer).ravel(),
                         minlength=width**2).reshape(width, width)
    if not np.all(counts.sum(1) == n):
        raise ValueError("lost trials")
    errors = abs(answer - truth)
    top = np.sort(values, axis=2)[:, :, -2:]
    margin = top[:, :, 1] - top[:, :, 0]
    uncertain = margin <= 2e-8 + 1e-10*abs(top).sum(2)
    wrong = counts.copy()
    np.fill_diagonal(wrong, 0)
    i, j = np.unravel_index(wrong.argmax(), wrong.shape)
    return dict(total=n*width, exact=int(counts.trace()), within=int((errors <= 1).sum()),
                absolute_sum=int(errors.sum()), recall_hits=counts.diagonal().tolist(),
                confusion=counts.tolist(), largest=[int(i+low+1), int(j+low+1), int(wrong.max())],
                margin=float(margin.min()), uncertain=int(uncertain.sum()),
                lower=int(((errors == 0) & ~uncertain).sum()),
                upper=int(((errors == 0) | uncertain).sum()))


def evaluate(models, baseline, faces, tape, refs):
    homes = [0, len(faces)-1]
    banks = [trials(m, extract(faces, tape, h)) for h, m in zip(homes, models, strict=True)]
    original = [published(baseline, tape, np.sort(faces[h]), refs.get(h)) for h in homes]
    rows = []
    for index, low in enumerate((0, 8)):
        a, b = [bank["home"] for bank in banks]
        local = [measure(s, low) for s in (a, b)]
        paired = measure(a+b, low)
        broken = measure(a+np.roll(b, 1, axis=1), low)
        checks = {key: [measure(bank[key], low) for bank in banks]
                    for key in banks[0] if key != "home"}
        controls = {k: [m["exact"] for m in pair] for k, pair in checks.items()}
        diagnostics = {k: [[m["margin"], m["lower"], m["upper"]] for m in pair]
                       for k, pair in checks.items()}
        diagnostics["broken"] = [broken["margin"], broken["lower"], broken["upper"]]
        controls["published"] = [p[index] for p in original]
        hits = [m["exact"] for m in local]
        total = paired["total"]
        singles = sum(hits)/(2*total)
        effects = {k: singles - sum(v)/(2*total) for k, v in controls.items()}
        effects["chance"] = singles - 1/(32-low)
        effects["delta"] = min(effects.values())
        for key, count in zip(("first", "last", "better", "broken"),
                              [*hits, max(hits), broken["exact"]], strict=True):
            effects[key] = (paired["exact"]-count)/total
        rows.append(dict(local=local, paired=paired, broken=broken["exact"],
                         controls=controls, diagnostics=diagnostics, effects=effects))
    return rows
