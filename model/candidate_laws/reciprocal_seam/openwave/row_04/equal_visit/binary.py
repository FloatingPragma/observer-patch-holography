"""Compare the calibrated packet against a single retained-port click."""

from math import ceil, exp, factorial, log, sqrt
import argparse
import json
import numpy as np
from scipy.linalg import eigh
from .acquire import HERE, PINS, UNIT, WAITS, chart, digest

ETA = 15 / 16
POWERS = (0, 0.5, 1)
ONE = sqrt(2)
PHASES = 12
ALIAS = 1e-4
PRECISION = 1e-4
LOSS = 2 * (1 - ETA)
DETECT = np.array([-3.0, 4 * exp(0.5), -exp(1)])


def leakage(t):
    first = t ** (PHASES / 2) / sqrt(factorial(PHASES))
    return 2 * max(1, t) * first / (1 - first)


def lower(dark, precision=PRECISION):
    score = np.asarray(dark) @ DETECT
    penalty = ALIAS + precision * sum(abs(DETECT))
    return ((score - penalty) / ETA - LOSS) / (1 - LOSS)


def upper(dark, precision=PRECISION):
    p = np.asarray(dark)
    return (
        2
        * (exp(0.5) * (p[..., 1] + precision) - p[..., 0] + precision + leakage(0.5))
        / ETA
    )


def two(dark, precision=PRECISION):
    p = np.asarray(dark)
    q = exp(0.5) * (p[..., 1] - precision) - leakage(0.5)
    d = (q - (7 * (p[..., 0] + precision) + 1) / 8) * 8 / 3
    return (d / ETA - LOSS) / (1 - LOSS)


def single(dark, precision=PRECISION):
    d = (exp(ONE) * (dark - precision) - leakage(ONE) - 1) / (ONE - 1)
    return (d / ETA - LOSS) / (1 - LOSS)


def single_upper(dark, precision=PRECISION):
    return (exp(ONE) * (dark + precision) + leakage(ONE)) / (ONE * ETA)


def no_click(s, L, a, b, marked=False, powers=POWERS):
    """s = total intensity per history, L = inner product of classical amplitudes.
    The last two arguments are projections on the calibrated reference.
    """
    phase = np.exp(-2j * np.pi * np.arange(PHASES) / PHASES)
    z = np.sqrt(ETA * np.array(powers))[:, None] * phase
    A = a[..., None, None] * z
    B = b[..., None, None] * z
    stay = -np.expm1(L - s).real
    common = np.exp(-ETA * s[..., None, None] - np.array(powers)[:, None])
    prob = (np.exp(2 * A.real) + np.exp(2 * B.real)) / 2
    if not marked:
        prob -= np.exp((1 - ETA) * (L - s)[..., None, None] + A.conj() + B).real
        prob /= stay[..., None, None]
    out = prob * common
    assert out.min() >= -1e-10 and out.max() <= 1 + 1e-10
    return np.mean(out, axis=-1)


def records(data):
    t, c, area, _, strict, source = chart(data["level"])
    assert (
        data["archive_sha256"] == source
        and data["manifest_sha256"] == PINS[data["level"] - 1]
    )
    rows = np.array(data["rows"])
    assert np.array_equal(rows[:, :2], t.seams)
    assert np.array_equal(rows[:, 2], [strict.get(e, 0) for e in t.seams])
    k, V = eigh((c.T @ c).toarray(), np.diag(area), driver="gvd")
    k, V = k[1:], V[:, 1:]
    R = np.exp(-2j * np.arcsin(np.sqrt(k) / 6))
    # At the agreed appointment a frozen signal is compared to the
    # advancing reference. An advancing signal gives the delay-zero column.
    shifts = R.conj()[:, None] ** np.array(WAITS)
    fa = ((R.conj() - 1) * R)[:, None] * shifts
    fb = (R.conj() - 1)[:, None] * shifts
    live = np.flatnonzero(c.getnnz(axis=1))
    assert np.array_equal(live, np.flatnonzero(rows[:, 3]))
    batches = []
    for start in range(0, len(live), 96):
        ids = live[start : start + 96]
        modes = (c[ids] @ V) ** 2 / (36 * np.sqrt(k * (1 - k / 36)))
        s = modes.sum(axis=1)
        L = modes @ R.conj()
        diff = np.sqrt(2 * (s - L.real))
        A, B = (modes @ f / diff[:, None] for f in (fa, fb))
        np.testing.assert_allclose(
            -np.expm1(L - s).real / 4, rows[ids, 3] / UNIT, atol=5e-12, rtol=0
        )
        lag = no_click(s[:, None], L[:, None], A, B)
        marked = no_click(s, L, A[:, 0], B[:, 0], True)
        wrong = no_click(s, L, 0 * A[:, 0], 0 * B[:, 0])
        exact = np.exp(-s) * (s - L.real) / (-np.expm1(L - s).real)
        np.testing.assert_allclose(exact, rows[ids, 8] / UNIT, atol=8e-12, rtol=0)
        frozen = exact[:, None] * abs((A - B) / diff[:, None]) ** 2
        assert np.all(lower(lag, 0) <= frozen + 1e-11)
        assert np.all(upper(lag, 0) >= frozen - 1e-11)
        extra = no_click(s[:, None], L[:, None], A, B, powers=(ONE,))[..., 0]
        assert np.all(single(extra, 0) <= frozen + 1e-11)
        assert np.all(two(lag, 0) <= frozen + 1e-11)
        assert np.all(single_upper(extra, 0) >= frozen - 1e-11)
        batches.append(
            dict(
                contacts=rows[ids, :3],
                readings=lag[:, 0],
                bound=lower(lag),
                cap=upper(lag),
                marked=upper(marked),
                wrong=upper(wrong),
                fixed=extra[:, 0],
                fixed_cap=single_upper(extra),
            )
        )
    return {
        key: np.concatenate([batch[key] for batch in batches]) for key in batches[0]
    }


def round10(x):
    return round(float(x), 10)


def describe(bank):
    lower_bank = bank["bound"]
    i = np.argmin(lower_bank[:, 0])
    one_power = bank["fixed"]
    return dict(
        contacts=len(one_power),
        worst=bank["contacts"][i, :2].astype(int).tolist(),
        no_click=[round10(x) for x in bank["readings"][i]],
        minimum=round10(min(lower_bank[:, 0])),
        maximum=round10(max(lower_bank[:, 0])),
        marked_upper=round10(max(bank["marked"])),
        orthogonal_upper=round10(max(bank["wrong"])),
        two_min=round10(min(two(bank["readings"]))),
        two_min_relaxed=round10(min(two(bank["readings"], 0.0015))),
        single_min=round10(min(single(one_power))),
        single_dark_min=round10(min(one_power)),
        single_pass=int(sum(single(one_power) > 0.94)),
        stopped=[
            dict(
                wait=n,
                minimum=round10(min(col)),
                maximum=round10(max(col)),
                upper=round10(max(high)),
                over_94=int(sum(col > 0.94)),
                below_94=int(sum(high < 0.94)),
                single_upper=round10(max(fixed)),
                single_below=int(sum(fixed < 0.94)),
            )
            for n, col, high, fixed in zip(
                WAITS, lower_bank.T, bank["cap"].T, bank["fixed_cap"].T, strict=True
            )
        ],
    )


def experiment():
    assert 4 * leakage(0.5) + leakage(1) < ALIAS
    path = HERE / "trials.json"
    trial = json.loads(path.read_bytes())
    assert (
        digest(path) == json.loads((HERE / "result.json").read_bytes())["source_sha256"]
    )
    banks = [records(c) for c in trial["charts"]]
    all_rows = {key: np.concatenate([b[key] for b in banks]) for key in banks[0]}
    selected = all_rows["contacts"][:, 2] != 0
    return dict(
        design_sha256=digest(HERE / "BINARY_DESIGN.md"),
        source_sha256=digest(path),
        release=trial["release"],
        manifests=PINS,
        transmission=ETA,
        powers=POWERS,
        phases=PHASES,
        supplemental_power=ONE,
        single_at_99=ceil(log(200) / (2 * PRECISION**2)),
        relaxed=0.0015,
        two_per_power_at_99=ceil(log(400) / (2 * 0.0015**2)),
        alias=ALIAS,
        precision=PRECISION,
        per_power_at_99=ceil(log(600) / (2 * PRECISION**2)),
        vacuum_upper=round10(upper(np.exp(-np.array(POWERS)))),
        levels=[describe(b) for b in banks],
        native=describe({k: v[selected] for k, v in all_rows.items()}),
        all=describe(all_rows),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write", action="store_true")
    dest = HERE / "binary.json"
    data = experiment()
    output = json.dumps(data, indent=2) + "\n"
    if p.parse_args().write:
        dest.write_text(output)
    assert output == dest.read_text()
    print(data["all"])
