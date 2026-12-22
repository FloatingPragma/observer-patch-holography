"""Reconstruct home 0's three contacts from receiver 1279 and check window overlap.

Use three roots (717002, 818010, 919006) for the retrospective comparison,
or only the 1020040 root for the reserved four-write experiment.
"""

from hashlib import sha256
from itertools import product
import json
from math import fsum, sqrt
from pathlib import Path
from statistics import NormalDist
import sys

import numpy as np

from . import audit_local, held
from .. import records
from ..circulation import audit_l3, audit_repeat
from ...chime import memory, sphere

HERE = Path(__file__).parent
Z = NormalDist().inv_cdf(1 - 0.01 / 192)


def own(info, tape):
    """Cross-check against the peer copies, then restrict to 0's packet."""
    _, impulse, other_gains, _, _ = audit_local.geometry(info, tape)
    sides = memory.chart(info)[2][0]
    corners = np.array(info["faces"][0])
    # A ring that does not touch this home has exactly zero coefficient.
    subset = impulse[:, sides].toarray()
    np.testing.assert_array_equal(np.flatnonzero(subset.any(1)), np.sort(corners))
    B = subset[corners]
    assert (np.count_nonzero(B, axis=0) == 2).all()
    T = info["passes"]
    words = sphere._codes(info).reshape(1280, T, 3)[0].astype(int)
    # Decode observed order into fixed side order using only home 0's partners.
    partner = tape["lab"][:, 0]
    hit = partner[:, :, None] == np.asarray(info["neighbors"][0])
    assert (hit.sum(1) == 1).all() and (hit.sum(2) == 1).all()
    w = np.take_along_axis(words, hit.argmax(1), axis=1)
    gains = w // 3 % 3 - w // 27
    np.testing.assert_array_equal(gains, other_gains[:, sides])
    quiet = np.all(w == 40, axis=1)  # 1111 in base three, at each of the three contacts
    readings = tape["rate"][:, corners]
    z = (2 * readings[:, :, 1] - 3 * readings[:, :, 3]) / 5
    opening = (tape["lo"][:, sides] + tape["hi"][:, sides]) / 2
    return gains, quiet, tape["close"][:, sides], opening, z, B


def estimates(f, quiet, close, opening, z, B, *, single=False):
    """No archive or other home is in scope below this point."""
    N = len(f)
    # The j-th transfer in an n-label window (j=0,...,n-1) corrects
    # precisely the j earlier closes. t is zero based throughout.
    t = np.arange(64, N - 1)

    def average(length):
        j = np.arange(length)
        ix = t[:, None] - length + j
        return (close[ix] + j[:, None] * f[ix]).mean(1)

    short = average(4)
    forecasts = [-short]
    if not single:
        forecasts.append(average(64) - short)
    for h in (4,) if single else (1, 4, 16, 64):
        starts = np.arange(64, N - h)
        span = starts[:, None] + np.arange(h)
        n = len(starts)
        assert n == N - h - 64
        eligible = quiet[span].all(1)
        magnetic = z[span].sum(1) @ B
        electric = opening[starts + h] - opening[starts] - f[span].sum(1)
        for raw, restrict in product(forecasts, (False, True)):
            weights = np.where(eligible[:, None], raw[:n], 0.0) if restrict else raw[:n]
            norm = audit_local.dot(weights, weights)
            # Overlap between two magnetic windows k apart is h-k labels.
            # Project back to three independent loop meters before pairing.
            loop = weights @ B.T
            vm = (
                39
                / 25
                * fsum(
                    (h - k)
                    * (1 if k == 0 else 2)
                    * audit_local.dot(loop[k:], loop[: n - k])
                    for k in range(min(h, n))
                )
            )
            # The electric outcomes share an endpoint only at separation h.
            ve = 6 * (norm - audit_local.dot(weights[h:], weights[:-h]))

            def measure(outcome, variance):
                err = outcome - weights / 64
                return dict(
                    contrast=audit_local.dot(weights, outcome),
                    se=sqrt(variance),
                    gain=np.sum(outcome**2 - err**2),
                )

            yield dict(
                count=int(eligible.sum()) if restrict else n,
                norm=norm,
                magnetic=measure(magnetic, vm),
                electric=measure(electric, ve),
            )


def check(info, tape, rows, *, single=False):
    keys = (
        product((4,), ("raw",), (False, True))
        if single
        else product((1, 4, 16, 64), ("raw", "centred"), (False, True))
    )
    critical = NormalDist().inv_cdf(1 - 0.01 / 8) if single else Z
    errors = []
    for key, x, y in zip(
        keys, estimates(*own(info, tape), single=single), rows, strict=True
    ):
        assert key == (y["h"], y["weight"], y["quiet"]) and x["count"] == y["count"]
        for m in ("magnetic", "electric"):
            a = np.array([x["norm"], x[m]["contrast"], x[m]["se"]])
            b = np.array([y["norm"], y[m]["contrast"], y[m]["se"]])
            np.testing.assert_allclose(a, b, atol=1e-9, rtol=1e-10)
            if single:
                np.testing.assert_allclose(
                    [x[m]["gain"], critical * a[2] / 32],
                    [y[m]["gain"], y[m]["width"]],
                    atol=1e-9,
                    rtol=1e-10,
                )
            for sign in (-1, 1):
                # Check both signs of contrast and preference for w/64.
                for base in (0, 1 / 128):
                    assert np.sign(
                        a[1] + sign * critical * a[2] - base * a[0]
                    ) == np.sign(b[1] + sign * critical * b[2] - base * b[0])
            errors.append(abs(a - b))
    print(
        info["passes"],
        len(errors),
        "checks, maximum norm, contrast, se errors",
        np.max(errors, axis=0),
        flush=True,
    )


def prospective(root):
    key = "shuttle/L3-1020040/quiet"
    result = json.loads((HERE / "before.json").read_bytes())
    assert (
        result["gain"] == 1 / 64
        and abs(result["cutoff"] - NormalDist().inv_cdf(1 - 0.01 / 8)) < 1e-12
    )
    for name in ("manifest.json", "receipts.json"):
        assert (root / name).read_bytes() == (HERE / "before_l3" / name).read_bytes()
    raw = (root / "manifest.json").read_bytes()
    assert result["manifest"] == sha256(raw).hexdigest()
    spec = json.loads(raw)
    assert spec["frozen"] == {
        name: sha256((HERE / name).read_bytes()).hexdigest()
        for name in ("BEFORE_PLAN.md", "HOME_PLAN.md", "home.py", "before.py")
    }
    pin = spec["cases"][key]
    folder = root / key
    for name, digest in pin["files"].items():
        assert digest == sha256((folder / name).read_bytes()).hexdigest()
    log = json.loads((folder / "home.json").read_bytes())
    with (
        np.load(folder / "pass.npz") as data,
        np.load(folder / "versions.npz") as versions,
    ):
        info, tape, _, seal = records.deliver(log, dict(data), dict(versions), 1279)
    seals = json.loads((root / "receipts.json").read_bytes())[key]
    assert seals[0]["receiver"] == 0 and seals[1] == seal
    assert seals[0]["active_sha256"] == seal["active_sha256"]
    assert info["passes"] == result["writes"] == pin["writes"]
    assert info["strict_repairs"] == 188
    # Verify the reservation and initial loads, separately from estimation.
    for seed in range(1020001, 1020041):
        raw = np.random.default_rng(seed).integers(7, size=1280)
        assert ((raw == 0).sum() == (raw == 6).sum() > 0) == (seed == 1020040)
    np.testing.assert_equal(
        info["initial_loads"], np.select([raw == 0, raw == 6], [0, 2], 1)
    )
    if result["writes"] < 69:
        assert not result["rows"]
        return
    check(info, tape, result["rows"], single=True)


def run(*roots):
    if len(roots) == 1:
        return prospective(roots[0])
    first, second, third = roots
    result = json.loads((HERE / "home.json").read_bytes())
    assert result["plan"] == sha256((HERE / "HOME_PLAN.md").read_bytes()).hexdigest()
    assert abs(result["cutoff"] - Z) < 1e-12
    repeat = json.loads((audit_repeat.HERE / "replicate.json").read_bytes())
    for name, root, reader in (
        ("long", first, audit_l3.delivered),
        ("short", second, lambda d: audit_repeat.inbox(d, repeat)),
        ("held", third, lambda d: held.inbox(d, 1279)),
    ):
        assert (
            result[name + "_digest"]
            == sha256((root / "manifest.json").read_bytes()).hexdigest()
        )
        check(*reader(root)[:2], result[name])


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
