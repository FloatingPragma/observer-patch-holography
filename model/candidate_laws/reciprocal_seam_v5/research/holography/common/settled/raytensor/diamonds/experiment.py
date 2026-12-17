"""First common responses on fresh copies of the v5 fork 204 comparison."""

import argparse
from decimal import Decimal
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from . import contacts
from ..coincidence import reader, reference

HERE = Path(__file__).parent
OUTPUT = HERE / "replies.json"
SEED = 202612171811
N = 2**60
BATCH = 2**50
# No-tick probabilities 1/2 and 1/4 on D's separate record clock.
SERVICES = ((1, 512), (2, 32))


def content(s2, services):
    """Mean opportunities per intensity. Integrate both legs of D's comparison."""
    q = 2.0**(-services)
    x = s2 * (1 - q)**2 / (4 * q)
    # Keep cancellation in the small aperture integral independent of libm.
    u = Decimal(1) + Decimal(str(x))
    return float(u.ln() - (u - 1)/u)


def beta():
    data = json.loads((reference.ROOT / "reference.json").read_bytes())
    return reference.interval(data["dwell"])[1]


def reply(p, ref, local):
    """Sum over paid independent pairs, including split retries, before sampling empty intervals."""
    confirmed = p*p / (1 - 2*p*(1-p))
    return ref * local * confirmed + (1 - ref * local) / 2


def empty(rng, mu):
    p = float(round(Decimal(str(-mu)).exp(), 13))
    return int(rng.binomial(BATCH, p, size=N // BATCH).sum())


class RetrySampler:
    """Binomial thinning avoids platform-dependent gamma draws at large retry counts."""
    def __init__(self, seed):
        self.binomial = np.random.default_rng(seed).binomial

    def negative_binomial(self, n, p, size=None):
        left = np.broadcast_to(n, size).copy() if size else np.array(n, copy=True)
        total = np.zeros_like(left)
        while np.any(left):
            left -= self.binomial(left, p)
            total += left
        return total


def tests():
    for k in range(11):
        for j in range(5):
            yield k, j, "sharp", False
    for j in range(5):
        yield 10, j, "shuffle", False
    for full in (False, True):
        for mode in ("sharp", "shuffle"):
            yield 0, 5, mode, full


def literal(rng, p, s2, ref):
    """Moderate intensity control. Explicit proposals, both legs, two masks and every refusal."""
    n = 2**13
    y = contacts.POINTS[5]
    duration = log(2)
    proposals = inside = copied = complete = 0
    counts = [0, 0, 0, 0]

    def answer(size):
        split = rng.negative_binomial(1, p*p + (1-p)**2, size=size)
        admitted = 2 * int(size + split.sum())
        counts[0] += admitted
        counts[1] += int(rng.negative_binomial(admitted, float(reader.uniform.P)))
        counts[2] += int(rng.negative_binomial(admitted, float(reader.uniform.P)))
        ok = (rng.random(size) < ref) & (rng.random(size) < sqrt(s2 / 2))
        counts[3] += int(ok.sum())
        return rng.random(size) < np.where(ok, p*p/(p*p + (1-p)**2), 0.5)

    for _ in range(n // 128):
        m = rng.poisson(512 * duration, size=128)
        k = int(m.sum())
        proposals += k
        index = np.repeat(np.arange(128), m)
        u = rng.normal(size=(k, 3))
        u *= (np.cbrt(rng.random(k))/np.linalg.norm(u, axis=1))[:, None]
        t = rng.uniform(0, duration, k)
        # Compare unsigned return probabilities at the two service separations.
        cross = (1 - u @ y) / 8
        self_u = (1 - np.sum(u**2, axis=1)) / 8
        both = np.sqrt(self_u * s2 / 8)
        keep = (cross <= both * np.cosh(t)) & (cross <= both * np.cosh(duration - t))
        labels = index[keep]
        inside += len(labels)
        a, b = answer(len(labels)), answer(len(labels))
        copied += len(np.unique(labels[a]))
        complete += len(np.unique(labels[a & b]))
    return dict(intervals=n, proposals=proposals, eligible=inside, empty=n-complete,
                copied_empty=n-copied, admissions=counts[0], local_loss=counts[1],
                central_loss=counts[2], coincidences=counts[3])


def run(root=None):
    rng = np.random.default_rng(SEED)
    p = contacts.mixtures()
    returns = p @ contacts.registered().mean(axis=2) @ p.T
    if root is not None:
        tables = contacts.collider(root)
        returns = tables[1]
    widths = np.round(8 * returns.diagonal(), 12)
    settings = reader.panel.settings()
    ref = beta()
    bank = []
    for k, j, mode, full in tests():
        y = contacts.POINTS[j]
        gain = 1 if full else float(reader.equal.D)
        p = reader.source(settings[k], mode, y, gain, central=True)
        s2 = float(widths[j])
        for a in (p, 1-p):
            ticket = reply(a, ref, sqrt(s2 / 2))
            row = []
            for steps, intensity in SERVICES:
                mu = intensity * content(s2, steps)
                row.append(empty(rng, mu*ticket*ticket))
            # A copied answer with half the opportunity intensity matches the fair centre.
            row.append(empty(rng, 256*content(s2, 1)*ticket))
            bank.append(row)
    control = reader.source(settings[0], "sharp", contacts.POINTS[5], 1, central=True)
    literal_bank = literal(rng, control, float(widths[5]), ref)
    held = reader.trial(RetrySampler(SEED+1), settings[0], "sharp",
                        contacts.POINTS[5], 1, ref, central=True)
    return dict(manifest=reference.SHA, seed=SEED, trials=N,
                reference=sha256((reference.ROOT / "reference.json").read_bytes()).hexdigest(),
                literal=literal_bank, held=held, empty=bank)


def render(result):
    info = {k: v for k, v in result.items() if k not in ("empty", "held")}
    rows = ",\n".join("    " + json.dumps(row) for row in result["empty"])
    records = ',\n  "held": ' + json.dumps(result["held"])
    return json.dumps(info, indent=2)[:-2] + records + ',\n  "empty": [\n' + rows + "\n  ]\n}\n"


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("collider", type=Path)
    cmd.add_argument("--write", action="store_true")
    args = cmd.parse_args()
    text = render(run(args.collider))
    if args.write:
        OUTPUT.write_text(text, encoding="utf-8", newline="\n")
    elif text != OUTPUT.read_text(encoding="utf-8"):
        raise ValueError("Check replay of the first shared replies")
