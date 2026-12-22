"""Couple complete native histories of a three-gateway adaptive polarimeter."""

import argparse
from hashlib import sha256
import json
import math
import numpy as np
from native import EDGES, HERE, law, protocol

N = 2048
SHELL = (0, 8, 10)
HANDS = np.array([[1, 0, 0], [0, 1, 0], [1, 1j, 0], [0, 1, 1j]], complex)
HANDS /= np.linalg.norm(HANDS, axis=1)[:, None]
ROT = {e: sum(law.seam_kraus(e, math.sqrt(2))) for e in EDGES}


def run(seed, r, intervention):
    rng = np.random.default_rng(seed)
    z = rng.integers(0, 2, (N, 12), dtype=np.int8)
    u = rng.random(N)
    z[:, 4] = np.where(u < r, z[:, 7], 1 - z[:, 7])
    addressed = set()
    trace = []
    layer = []
    brief = []
    controller = np.arange(N, dtype=np.int64) % 7
    axes = {}
    for age in range(6):
        local = []
        inside = []
        for i in SHELL:
            k = (controller + age + i) % 4
            if intervention and i == 0 and age == 0:
                k = (k + 1) % 4
            z[:, i] = (controller // 2 + i + age) % 2
            axes[i] = HANDS[k].copy()
            local.append((4 * z[:, i] + k).astype(np.uint8))
        events = []
        for a, b in EDGES:

            def first(i):
                return (
                    (z[:, i] == 0).astype(float)
                    if i in addressed or i in SHELL
                    else np.full(N, 0.5)
                )

            x, y = first(a), first(b)
            ka, kb = (1 if i in SHELL else 1 / 3 for i in (a, b))
            ab = (
                np.abs(np.einsum("ij,ij->i", axes[a].conj(), axes[b])) ** 2
                if a in SHELL and b in SHELL
                else 1 / 3
            )
            chances = (
                (1 - ka * (x * x + (1 - x) ** 2)) / 2,
                (1 - kb * (y * y + (1 - y) ** 2)) / 2,
                (1 - ab * (x * y + (1 - x) * (1 - y))) / 2,
            )
            A, B, X = [rng.random(N) < np.clip(p, 0, 1) for p in chances]
            act = X & ~(A & B)
            word = (4 * A + 2 * B + X).astype(np.uint8)
            branches = (2 * z[:, a] + z[:, b]).astype(np.uint8)
            code = 4 * word + branches
            shell = a in SHELL or b in SHELL
            if shell:
                for i in (a, b):
                    if i not in SHELL:
                        continue
                    for sec in (0, 1):
                        q = act & (z[:, i] == sec)
                        op = ROT[a, b][3 * sec : 3 * sec + 3, 3 * sec : 3 * sec + 3]
                        axes[i][q] = axes[i][q] @ op.T
                    # Independent actual local analyzer and native fair tick.
                    yes = rng.random(N) < abs(axes[i][:, 0]) ** 2
                    ticks = rng.random(N) < 0.5
                    local.append((2 * yes + ticks).astype(np.uint8))
                    controller = (
                        3 * controller + code + yes.astype(int) + 2 * ticks
                    ) % 97
                local.append(code)
            else:
                inside.append(code)
            events.append(np.bincount(code, minlength=32).tolist())
            addressed.update((a, b))
        trace.append(np.stack(local, axis=1))
        layer.append(np.stack(inside, axis=1))
        brief.append(events)
    return np.concatenate(trace, axis=1), np.concatenate(layer, axis=1), brief


def collect():
    p = protocol("adaptive-protocol", "ADAPTIVE_DESIGN")
    arms = [run(p["seed"], r, False) for r in (0.625, 0.875)]
    changed = run(p["seed"], 0.625, True)
    s, d, events = arms[0]
    t, f, held = arms[1]
    outside = int(np.any(s != t, axis=1).sum())
    inside = int(np.any(d != f, axis=1).sum())
    control = int(np.any(s != changed[0], axis=1).sum())
    # The publication of a different prepared hand is omitted from this
    # additional check; demand a different downstream native statistic.
    downstream = sum(
        int(np.any(np.array(i) != np.array(j)))
        for sweeps, others in zip(events, changed[2])
        for edge, i, j in zip(EDGES, sweeps, others)
        if 0 in edge
    )
    assert outside == 0 and inside > 0 and control > 0 and downstream > 0
    return dict(
        protocol=p["sha256"],
        seed=p["seed"],
        n=N,
        sweeps=6,
        edges=EDGES,
        external_bytes_per_history=s.shape[1],
        interior_bytes_per_history=d.shape[1],
        changed_shell_histories=outside,
        changed_interior_histories=inside,
        changed_control_histories=control,
        changed_exposed_control_event_histograms=downstream,
        shell_sha256=[sha256(x[0].tobytes()).hexdigest() for x in arms],
        private_sha256=[sha256(x[1].tobytes()).hexdigest() for x in arms],
        event_censuses=[events, held],
        control_censuses=changed[2],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    d = collect()
    buf = json.dumps(d, separators=(",", ":"), allow_nan=False) + "\n"
    dst = HERE / "adaptive.json"
    if cli.parse_args().write:
        dst.write_text(buf)
    else:
        assert json.loads(dst.read_bytes()) == json.loads(buf)
    print(
        "Changed shell/private histories and changed intervention event histograms",
        d["changed_shell_histories"],
        d["changed_interior_histories"],
        d["changed_exposed_control_event_histograms"],
    )
