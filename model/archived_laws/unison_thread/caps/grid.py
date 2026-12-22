"""Lock the controlled angles, then run the entire Thread repair on each setting."""

from pathlib import Path
import sys
import json
import numpy as np
from scipy.special import ndtr, ndtri
from . import prepare, read, remote, repeat
from .. import run, law

HERE = prepare.HERE
SEED = 1581001
N = 32
TREATMENTS = {
    f"{arm}-{j}{k}-{i:02d}": (SEED, arm, s, N * (5 * j + k) + i, 0, 21)
    for arm, s in zip(remote.ARMS, (15841, 15842), strict=True)
    for j in range(5)
    for k in range(5)
    for i in range(1, N + 1)
}


def choices():
    center = 0.05 + np.arange(5) * 2 * np.pi / 5
    # Absolute normal conditional on a positive interval. Use the negative
    # tail for numerical stability. The opening contrast has variance one.
    lo, hi = ndtr(-center - 0.02), ndtr(-center + 0.02)
    u = np.random.default_rng([SEED, 15840]).random((2, 5))
    return -ndtri(lo + (hi - lo) * u)


def controls(j, k):
    x, y = choices()
    return {2: (66, x[j]), 20: (64, y[k])}


def meter(tape, j, k):
    out = dict(tape)
    for col in ("lo", "hi"):
        out[col] = tape[col].copy()
    for label, (edge, theta) in controls(j, k).items():
        t = label - 1
        a, b = tape["lo"][t, edge], tape["hi"][t, edge]
        diff = np.copysign(theta * np.sqrt(3), a - b)
        out["lo"][t, edge] = (a + b) / 2 + diff
        out["hi"][t, edge] = (a + b) / 2 - diff
    return out


def base(arm):
    key = f"{SEED}-{arm}"
    meta = json.loads((read.ROOT / "manifest.json").read_bytes())
    return read.verify(read.ROOT / key, meta["cases"][key])[:2]


def forecast():
    groups = {}
    for arm in remote.ARMS:
        head, tape = base(arm)
        group = []
        for j in range(5):
            for k in range(5):
                plan = meter(tape, j, k)
                c, z, p = remote.polynomial(
                    head, {m: plan[m] for m in ("lab", "lo", "hi")}
                )
                v = np.r_[c, z]
                group.append(
                    dict(
                        key=f"{arm}-{j}{k}",
                        real=v.real.tolist(),
                        imag=v.imag.tolist(),
                        p=p,
                    )
                )
        groups[arm] = group
    for a, b in zip(*(remote.model(groups[arm]) for arm in remote.ARMS), strict=True):
        np.testing.assert_allclose(a, b, atol=1e-10, rtol=0)
    return dict(
        plan=prepare.digest(HERE / "GRID_PLAN.md"),
        magnitudes=choices().tolist(),
        groups=groups,
    )


def pin():
    return dict(
        **prepare.pin(),
        settings=prepare.digest(read.ROOT / "manifest.json"),
        selection=prepare.digest(HERE / "GRID_PLAN.md"),
        locked=prepare.digest(HERE / "grid.json"),
    )


def verify_meter(tape, ref, j, k):
    expected = meter(ref, j, k)
    if tape.keys() != expected.keys():
        raise ValueError("changed schema")
    for col, value in tape.items():
        if col in ("lo", "hi"):
            np.testing.assert_allclose(value, expected[col], atol=1e-12, rtol=0)
        else:
            np.testing.assert_array_equal(value, expected[col], strict=True)
    x, y = choices()
    observed = [
        (tape["hi"][t, e] - tape["lo"][t, e]) / np.sqrt(12)
        for t, e in ((1, 66), (19, 64))
    ]
    np.testing.assert_allclose(observed, [x[j], -y[k]], atol=1e-12, rtol=0)


def one(job):
    kernel, root, key, setting = job
    _, arm, _, idx, _, _ = setting
    j, k = divmod((idx - 1) // N, 5)
    angles = controls(j, k)
    sample = repeat.simulate(setting, kernel, angles)
    prepare.check_replay(sample, repeat.simulate(setting, None, angles))
    head, tape, book = sample
    src = read.ROOT / f"{SEED}-{arm}"
    if head != json.loads((src / "home.json").read_bytes()):
        raise ValueError("changed contacts")
    with np.load(src / "pass.npz") as f:
        verify_meter(tape, dict(f), j, k)
    seals = run.check_copies(*sample)
    _, _, answers, s = law.deliver(*sample, 0)
    sign = int(answers[20, 0])
    if s != seals[0] or abs(sign) != 1:
        raise ValueError("unverified release")
    name = root / (key + ".npz")
    np.savez_compressed(name, **book)
    file = root / (key[:5] + "-pass.npz")
    if (idx - 1) % N == 0:
        np.savez_compressed(file, **tape)
    return key, dict(
        sign=sign,
        file=prepare.digest(name),
        active=s["active_sha256"],
        local=[r["local_sha256"] for r in seals],
        end=[r["seal"] for r in seals],
    )


def generate(repo, root):
    frozen = json.loads((HERE / "grid.json").read_bytes())
    if (
        frozen["plan"] != pin()["selection"]
        or frozen["magnitudes"] != choices().tolist()
    ):
        raise ValueError("wrong grid")
    repeat.generate(repo, root, TREATMENTS, pin(), task=one)


if __name__ == "__main__":
    if len(sys.argv) == 1:
        print(json.dumps(forecast(), indent=1, allow_nan=False))
    elif sys.argv[1] == "run":
        generate(Path(sys.argv[2]), Path(sys.argv[3]))
    else:
        raise ValueError("unknown action")
