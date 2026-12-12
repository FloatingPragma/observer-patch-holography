"""Terminal alternating tests using six actual dressed permutations on each triple."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse import diags

from .lines import Target, WORDS, CHARGE_THIRDS, receiver
from .pulses import chamber, run, singlet

HERE = Path(__file__).resolve().parent
OUT = HERE / "projection.json"
ROUTES = [[], [0], [1], [0, 1], [1, 0], [0, 1, 0]]


def apply(words, index, b, wave):
    """Each comparison controls the six routes and recombines with their signs."""
    counts = []
    for start in (0, 3, 6):
        out = np.zeros_like(wave)
        n = 0
        for i in np.flatnonzero(wave):
            s = words[i]
            for route in ROUTES:
                new, flux = run(s, b, [start + t for t in route])
                # No hidden path record can remain in the seam values.
                assert flux == run(new, b, [])[1]
                j = index[new]
                out[j] += (-1) ** len(route) * wave[i] / 6
                n += 1
        counts.append(n)
        wave = out
    return wave, counts


def profile(s, p):
    assert abs(sum(p) - 1) < 1e-9
    mean = (p @ np.array(CHARGE_THIRDS)[s]) / 3
    shells = [mean[4], *(mean[4 - t] + mean[4 + t] for t in range(1, 5))]
    return dict(
        groups=mean.reshape(3, 3).sum(axis=1).tolist(),
        shells=shells,
        signed_moment=float(np.dot(shells, [0, 1, 4, 9, 16])),
    )


def frame_matrix(target):
    """Columns of norm 36. Column j has the minority weak value in triple j."""
    p = target.p
    s = np.array(target.sites)
    keep = np.all((s != 1).reshape(-1, 3, 3).sum(axis=2) == 1, axis=1)
    colour = singlet(((0, 1), (2, 3), (4, 5)))
    z = np.array([colour.get(c, 0) for c in WORDS])
    frame = np.zeros((len(s), len(WORDS), 3), dtype=int)
    for j in np.flatnonzero(keep):
        w = np.flatnonzero(s[j] != 1)
        g = int(np.flatnonzero(s[j] == 4 + p)[0] // 3)
        frame[j, :, g] = z * (-1) ** int(sum(w))
    f = frame.reshape(-1, 3)
    assert np.array_equal(f.T @ f, 1296 * np.eye(3))
    return f


def check(p, held):
    target = Target(9, p)
    b = -p
    _, e, grid = target.lowest(b, held=held)
    e += receiver(9, p, b)[1]
    s = np.array(target.sites)
    words, idx, h = chamber(target, b)
    if held:
        h += diags(np.repeat(target.boundary() / 2, len(WORDS)))
    assert np.linalg.norm(h @ grid.ravel() - e * grid.ravel()) < 1e-10
    keep = np.all((s != 1).reshape(-1, 3, 3).sum(axis=2) == 1, axis=1)
    out, counts = apply(words, idx, b, (grid * keep[:, None]).ravel())

    # Independent construction. The odd pair in each triple leaves
    # the invariant singlet of three antitriplets. Each weak order
    # contributes a sign determined by the three positions.
    f = frame_matrix(target)
    frame = f.reshape(len(s), len(WORDS), 3)
    z = frame[np.flatnonzero(keep)[0]].sum(axis=1)
    c = f.T @ grid.ravel() / 36
    assert np.linalg.norm(out - f @ c / 36) < 1e-13
    success = float(c @ c)
    assert success > 1e-14
    normalized = out / np.sqrt(success)
    again = float((normalized @ grid.ravel()) ** 2)
    assert abs(again - success) < 1e-12
    weights = (normalized.reshape(-1, len(WORDS)) ** 2).sum(axis=1)

    # If positions leaked first, sum the accepted probabilities of
    # distinct positions. The 27 locations in each final triple pattern
    # become equally likely after the alternating measurements.
    early = ((frame * grid[:, :, None]).sum(axis=1) / 36) ** 2
    early_norm = float(early.sum())
    early_weight = (frame**2).sum(axis=1) @ early.sum(axis=0) / (1296 * early_norm)
    assert abs(27 * early_norm - float(np.sum((grid[keep] @ z) ** 2)) / 48) < 1e-13

    # Measure the mean after success, then re-solve in the continually
    # restricted three-dimensional space over all integer windings.
    u = np.array(CHARGE_THIRDS)[words]
    prefixes = np.cumsum(u, axis=1)
    projected = f.T @ (h @ f) / 1296
    assert abs(normalized @ (h @ normalized) - c @ projected @ c / success) < 1e-9
    entries = []
    for j in range(-14, 15):
        delta = ((prefixes + j) ** 2 - (prefixes + b) ** 2).sum(axis=1)
        # No off-diagonal correction as the three supports are disjoint.
        small = projected + np.diag(delta @ (f**2) / (18 * 1296))
        vals, v = np.linalg.eigh(small)
        q = (f**2 @ (v[:, 0] ** 2) / 1296).reshape(len(s), -1).sum(axis=1)
        entries.append((float(vals[0]), j, profile(s, q)))
    low = min(r[0] for r in entries)
    # Outside this range the two crossing prices alone exceed this value.
    assert (15**2 + 12**2) / 18 > low
    return dict(
        routes=counts,
        initial=e,
        success=success,
        projected=profile(s, weights),
        after_mean=float(normalized @ (h @ normalized)),
        repeat_line=again,
        reveal_first=dict(success=early_norm, profile=profile(s, early_weight)),
        continuous=[r for r in entries if r[0] <= low + 1e-9],
    )


def rounded(x):
    if isinstance(x, dict):
        return {k: rounded(v) for k, v in x.items()}
    if isinstance(x, (tuple, list)):
        return [rounded(v) for v in x]
    return float(f"{x:.9g}") if isinstance(x, float) else x


def compare():
    primary = json.loads((HERE / "readings.json").read_bytes())
    data = dict(
        plan=sha256((HERE / "PROJECTION.md").read_bytes()).hexdigest(),
        manifest_sha256=primary["manifest_sha256"],
    )
    for k, held in [("station", False), ("held", True)]:
        data[k] = {}
        for p, name in enumerate(["neutral", "positive"]):
            info = check(p, held)
            if not held:
                info["pickup_and_success"] = (
                    info["success"] * primary["pointer"]["selected"]
                )
            data[k][name] = info
    return rounded(data)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--write", action="store_true")
    if not __debug__:
        raise SystemExit("Enable assertions")
    data = compare()
    if cli.parse_args().write:
        with OUT.open("x") as f:
            f.write(json.dumps(data, indent=2) + "\n")
    else:
        assert data == json.loads(OUT.read_bytes())
    for k in ["station", "held"]:
        for name, r in data[k].items():
            print(
                k,
                name,
                r["success"],
                r["projected"],
                r["reveal_first"],
                r["after_mean"],
                r["continuous"],
            )
