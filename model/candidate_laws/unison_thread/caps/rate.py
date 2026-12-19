"""Invert the locked sign forecasts on the whole rate interval."""

from math import log, pi
import json
import numpy as np
from scipy.stats import binomtest
from . import probe, remote, prepare, read

LIMIT = log(400)
PAD = read.PAD
HERE = prepare.HERE
N = 64
LEVELS = 16


def union(pairs):
    out = []
    for lo, hi in sorted(pairs):
        if out and lo <= out[-1][1]:
            out[-1][1] = float(max(hi, out[-1][1]))
        else:
            out.append([float(lo), float(hi)])
    return out


def contrast(a, b):
    return union((lo - y, hi - x) for lo, hi in b for x, y in a)


class Clock:
    def __init__(self, rows, counts, free, n=N):
        self.free = free
        self.n = n
        self.c, self.z = remote.model(rows)
        self.freq = remote.OMEGA * np.arange(21)
        self.second = abs(self.c) @ (self.freq**2)
        if not free:
            self.second += abs(self.z) * remote.FREQUENCY**2
        self.k = np.asarray(counts)[:, None]
        self.opt = ((1 + 2 * PAD) * self.k / self.n - PAD).clip(0, 1)
        self.nominal = np.array([s["p"] for s in rows])[:, None]
        np.testing.assert_allclose(
            abs(remote.amplitude(self.c, self.z, 1)) ** 2,
            self.nominal,
            rtol=0,
            atol=1e-10,
        )
        self.base = self.ll(self.nominal, -PAD).sum()

    def ll(self, p, pad=PAD):
        return self.k * np.log(p + pad) + (self.n - self.k) * np.log(1 - p + pad)

    def bounds(self, r, g, dr, dg):
        """Outer rectangle test and an inner witness on its constant-g midline."""
        v = np.exp(-1j * self.freq[:, None] * r)
        z = self.z[:, None] * np.exp(1j * (g if self.free else -remote.FREQUENCY * r))
        amp = abs(self.c @ v + z)
        derivative = (self.c * self.freq) @ v
        if not self.free:
            derivative += remote.FREQUENCY * z
        width = dr * abs(derivative) + 0.5 * dr**2 * self.second[:, None] + 1e-11

        def band(w):
            return (np.maximum(0, amp - w) ** 2, np.minimum(1, amp + w) ** 2)

        lo, hi = band(width + (abs(self.z)[:, None] * dg if self.free else 0))
        best = self.ll(np.clip(self.opt, lo, hi)).sum(axis=0)
        left, right = band(width)
        worst = np.minimum(self.ll(left), self.ll(right)).sum(axis=0)
        return self.base - best - PAD, self.base - worst + PAD

    def project(self):
        r, g = np.ones(1), np.zeros(1)
        dr, dg = 1.0, pi if self.free else 0.0
        seen, inner, unresolved = 0, [], []
        for level in range(LEVELS + 1):
            seen += len(r)
            lower, upper = np.hstack(
                [
                    np.stack(self.bounds(r[i : i + 512], g[i : i + 512], dr, dg))
                    for i in range(0, len(r), 512)
                ]
            )
            if not np.all(lower <= upper):
                raise ArithmeticError("invalid bounds")
            keep = np.unique(r[upper <= LIMIT])
            inner.extend(zip(keep - dr, keep + dr))
            pending = (lower <= LIMIT) & ~np.isin(r, keep)
            if not pending.any():
                break
            r, g = r[pending], g[pending]
            if level == LEVELS:
                unresolved.extend((x - dr, x + dr) for x in np.unique(r))
                break
            dr, dg = dr / 2, dg / 2
            r, g = np.r_[r - dr, r + dr], np.r_[g, g]
            if self.free:
                r, g = np.r_[r, r], np.r_[g - dg, g + dg]
        return dict(inside=union(inner), possible=union(inner + unresolved), boxes=seen)


def report():
    locked = json.loads((HERE / "remote.json").read_bytes())["groups"]
    tallies = probe.counts(HERE / "probe.json")
    details = {}
    for name, rows in locked.items():
        details[name] = [
            dict(
                setting=row["key"],
                plus=k,
                expected=N * row["p"],
                tail=float(binomtest(k, N, row["p"]).pvalue),
            )
            for row, k in zip(rows, tallies[name], strict=True)
        ]
    costs = json.loads((HERE / "results.json").read_bytes())["cases"]
    e = costs[str(prepare.HELD[0])]["controlled"]["pm"]["dipole_cost"]
    for seed in prepare.HELD:
        for arm, val in zip(remote.ARMS, (0, e), strict=True):
            val2 = costs[str(seed)]["controlled"][arm]["dipole_cost"]
            if abs(val2 - val) > 1e-10:
                raise ValueError("different setting")
    models = {}
    for free in (False, True):
        sets = {
            a: Clock(rows, tallies[a], free).project() for a, rows in locked.items()
        }
        if any(not any(x <= 1 <= y for x, y in s["inside"]) for s in sets.values()):
            raise ArithmeticError("lost nominal clock")
        a, b = (sets[arm]["possible"] for arm in remote.ARMS)
        # Sensitivity only. Fix the unperturbed rate at one.
        betas = [
            [(1 / min(1, y) - 1) / e, (1 / x - 1) / e if x > 0 else None]
            for x, y in reversed(b)
            if x <= 1 and y > 0
        ]
        models["unknown" if free else "native"] = dict(
            **sets, pm_minus_pp=contrast(a, b), beta_if_pp_one=betas
        )
    return dict(
        plan=probe.pin(),
        source=prepare.digest(HERE / "probe.json"),
        counts=details,
        dipole=e,
        models=models,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
