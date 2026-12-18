"""A parked reference and an independent price reader on the same negative launches."""

import argparse
import json
from pathlib import Path

import numpy as np

from . import line, experiment as e

SEED = 202612171820
OUTPUT = line.HERE / "meters.json"
SPARES = {"world": [1600534546, 1600534553], "sphere": [3328, 2560]}


def register():
    reg = line.register()
    s = line.survey
    rows = {r[0]: r for r in json.loads((s.HERE / "sites.json").read_bytes())["rows"]}
    home = reg["world"]["homes"][0]-s.lens.BASE
    for spare in SPARES["world"]:
        i = spare-s.lens.BASE
        rank = s.lens.links(rows[home])[i]
        assert rank and rank == s.lens.links(rows[i])[home]
    g, _ = line.v.sphere(4)
    for spare in SPARES["sphere"]:
        assert spare in g[reg["sphere"]["homes"][0]]
    for key, leaves in SPARES.items():
        assert not set(reg[key]["homes"]).intersection(leaves)
    return dict(lines=reg, spares=SPARES)


def mean(u, x, width):
    """Average u^t x (u^t)* for t from 0 to width-1 by binary doubling."""
    power = np.eye(len(u), dtype=complex)
    total = np.zeros_like(x, dtype=complex)
    for bit in bin(width)[2:]:
        total += power @ total @ power.conj().T
        power = power @ power
        if bit == "1":
            total += power @ x @ power.conj().T
            power = u @ power
    return total/width


def delay(u, x, width):
    for _ in range(e.DELAYS):
        x = mean(u, x, width)
    return x


def reference(u, pulse, phase):
    # The left block is the moving mark. When parked, each line
    # exchange acts on two identical positive singles. The price
    # of the idle spare links is common to both branches.
    n = len(u)
    joined = np.zeros((n+1, n+1), complex)
    joined[:n, :n] = u
    joined[n, n] = phase
    initial = np.zeros_like(joined)
    selected = np.ix_([0, n], [0, n])
    initial[selected] = np.outer(pulse[:, 0], pulse[:, 0].conj())

    def read(x):
        return np.diag(pulse @ x[selected] @ pulse.conj().T).real

    after = delay(joined, initial, n*n)
    copied = np.diag(np.diag(after))
    width = n*n//6
    step = np.linalg.matrix_power(joined, width)
    first = delay(joined, initial, width)
    rows = [read(after), read(copied)]
    for _ in range(e.STOPS):
        rows.append(read(first))
        first = step @ first @ step.conj().T
    return np.array(rows)


def price(u, steps, groups, sign):
    n = len(u)
    answers = []
    effect = sign.conj().T @ sign
    for m in (1, 2):
        cosine = np.cos(m*np.pi*(2*np.arange(n)+1)/n)
        for side in (1, -1):
            # For a launch at j keep the first j outward links at
            # +2. This changes neither the sector nor its exterior.
            rho = delay(u, np.diag((1+side*cosine)/n), n*n)
            odd = np.zeros(n-1)
            for active, step in zip(groups, steps, strict=True):
                for k in active:
                    odd[k] = np.trace(effect @ rho[k:k+2, k:k+2]).real
                rho = step @ rho @ step.conj().T
            answers.append(odd)
    return np.array(answers)


def calibration(sizes, root):
    pulse = np.array([[1-1j, 1+1j], [1+1j, 1-1j]])/2
    sign = 1j*np.array([[1, -1], [-1, 1]])/4
    parked = np.exp(-1j*4*(np.array(sizes)-1)/108)
    if root is not None:
        data = line.run(root, {"sizes": sizes})

        def matrix(key):
            xy = np.array(data[key])
            return (xy[..., 0]+1j*xy[..., 1]).T

        actual = matrix("pulse"), matrix("sign"), matrix("parked")
        for a, b in zip(actual, (pulse*np.exp(-4j/108), sign*np.exp(-48j/108), parked), strict=True):
            np.testing.assert_allclose(a, b, atol=1e-14, rtol=0)
        return actual
    return pulse, sign, parked


def probabilities(root=None):
    names, jobs = zip(*[(k, j) for k, j in line.runs() if "_" not in k], strict=True)
    sizes = [len(j["order"])+1 for j in jobs]
    pulse, sign, parked = calibration(sizes, root)
    stream = line.collider(root, jobs) if root is not None else map(line.oph, jobs)
    for key, job, steps, phase in zip(names, jobs, stream, parked, strict=True):
        u = np.eye(len(steps[0]))
        for step in steps:
            u = step @ u
        edges = job["order"]
        groups = [[edges[k] for k in g] for g in line.sector(job).layers]
        yield key, reference(u, pulse, phase**len(steps)), price(u, steps, groups, sign)


def experiment(root=None):
    opening = register()
    rng = np.random.default_rng(SEED)
    shots = {}
    for key, ref, odd in probabilities(root):
        assert np.min(ref) >= 0 and np.max(ref.sum(axis=1)) <= 1
        counts = [rng.multinomial(e.TRIALS, np.round([a, b, 1-a-b], 10))
                  for a, b in ref]
        prices = rng.binomial(e.TRIALS, np.round(odd, 10))
        shots[key] = dict(reference=np.array(counts).tolist(), signs=prices.tolist())
    return dict(openings=opening, seed=SEED, trials=e.TRIALS, shots=shots)


def render(doc):
    head = json.dumps({k: v for k, v in doc.items() if k != "shots"}, indent=1)
    rows = []
    for key, shot in doc["shots"].items():
        block = []
        for name, table in shot.items():
            lines = ",\n".join("    "+json.dumps(row) for row in table)
            block.append(f'   "{name}": [\n'+lines+"\n   ]")
        rows.append(f'  "{key}": {{\n'+",\n".join(block)+"\n  }")
    return head[:-2]+',\n "shots": {\n'+",\n".join(rows)+"\n }\n}\n"


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    text = render(experiment(args.collider))
    if args.write:
        OUTPUT.write_text(text, encoding="utf-8", newline="\n")
    elif text != OUTPUT.read_text(encoding="utf-8"):
        raise ValueError("Check sign and fringe rates")
    print("Both independent instruments replayed")
