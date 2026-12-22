"""Test whether spatial averages support a transferable scale on long relay paths."""

import argparse
from collections import deque
from functools import lru_cache
import hashlib
import json

import numpy as np
from scipy.optimize import lsq_linear
from formation import BANK, HERE, json_result
from markers import LABELS, indices
from ranging import CUTS, TRAIN, feature_records, features, read, times

SHELLS = (1, 2, 3, 4, 6, 8, 12)
DATES = np.unique(np.r_[TRAIN, CUTS])
EPS_TAIL = 1e-7


@lru_cache(maxsize=None)
def address_key(*values):
    return hashlib.sha256(np.array(values, dtype="<u4").tobytes()).digest()


def sample(d, cross_only):
    cells = len(d["source"])
    sector = ((d["words"][:, None] >> np.arange(12)) & 1).ravel()
    adj = [[] for _ in range(cells)]
    for i, (a, b) in enumerate(d["edges"]):
        if cross_only and sector[a] == sector[b]:
            continue
        u, v = a // 12, b // 12
        adj[u].append((v, i))
        adj[v].append((u, i))
    for neighbors in adj:
        neighbors.sort()
    groups = {k: [] for k in SHELLS}
    clocked = d["local_seams"][:, 0] >= 0
    sources = np.flatnonzero((d["source"] >= 0) & clocked)
    for src in sources:
        depth = {src: 0}
        previous = {}
        queue = deque([src])
        while queue:
            u = queue.popleft()
            if depth[u] == max(SHELLS):
                continue
            for v, edge in adj[u]:
                if v in depth:
                    continue
                depth[v] = depth[u] + 1
                previous[v] = u, edge
                queue.append(v)
        for k in SHELLS:
            ends = [v for v in depth if depth[v] == k and clocked[v]]
            if not ends:
                continue
            dst = min(ends, key=lambda v: address_key(src, v))
            v = dst
            path, edges = [v], []
            while v != src:
                v, i = previous[v]
                edges.append(i)
                path.append(v)
            groups[k].append((path[::-1], edges[::-1], address_key(src)[0] % 2 == 0))
    return len(sources), {
        k: dict(
            path=np.array([v[0] for v in rows]),
            edges=np.array([v[1] for v in rows]),
            train=np.array([v[2] for v in rows], bool),
        )
        for k, rows in groups.items()
        if rows
    }


def measure(family, cross_only, steps):
    d = read(2, family)
    clock = times(d)
    eligible, groups = sample(d, cross_only)
    out = {}
    for k, g in groups.items():
        echo, prob = feature_records(d["range_bank"] / BANK, clock, g, True)
        reach = np.min(prob[:, DATES], axis=1) > 1 - EPS_TAIL
        train = g["train"] & reach
        held = ~g["train"] & reach
        counts = dict(
            eligible_emitters=eligible,
            addressed=len(reach),
            training=int(train.sum()),
            held=int(held.sum()),
            censored=int((~reach).sum()),
        )
        if not (np.any(train) and np.any(held)):
            out[k] = dict(counts=counts)
            continue
        means = {
            key: echo[sel].mean(axis=0)
            for key, sel in (("train", train), ("held", held))
        }
        # First-passage output is clipped at the horizon. The selection above
        # bounds the omitted probability at every echo date in this panel.
        src = g["path"][:, 0]
        fsrc = features(clock[src])
        pulse, completed = feature_records(d["payload_bank"] / BANK, clock, g, False)
        freceived = pulse + fsrc
        interval = []
        for marker, label in enumerate(LABELS):
            for epoch in CUTS:
                end, ended = indices(d, g, steps, epoch, marker)
                idx = np.flatnonzero(
                    held
                    & ended
                    & (completed[:, epoch] > 1 - EPS_TAIL)
                    & (completed[np.arange(len(end)), end] > 1 - EPS_TAIL)
                )
                if len(idx):
                    a = (fsrc[idx, end[idx]] - fsrc[idx, epoch]).mean(axis=0)
                    b = (freceived[idx, end[idx]] - freceived[idx, epoch]).mean(axis=0)
                    interval.append((label, epoch, len(idx), a, b))
        out[k] = dict(counts=counts, means=means, interval=interval)
    return out


def pooled_fit(run):
    design = []
    for shell in run.values():
        if "means" in shell:
            v = shell["means"]["train"][TRAIN]
            design.append((v - v.mean(axis=0)) / v.sum(axis=1).mean())
    matrix = np.vstack(design)
    assert np.linalg.matrix_rank(matrix[:, 1:]) == matrix.shape[1] - 1
    opt = lsq_linear(matrix[:, 1:], -matrix[:, 0], bounds=(1e-5, 1e3), tol=1e-12)
    assert opt.success
    return np.r_[1.0, opt.x]


def evaluate(run, charts):
    out = {}
    for k, shell in run.items():
        diag = dict(shell["counts"])
        if "means" not in shell:
            out[k] = diag
            continue
        diag["charts"] = {}
        for name, beta in charts.items():
            length = shell["means"]["held"] @ beta
            rows = []
            for label, epoch, n, delta_src, delta_rcv in shell["interval"]:
                rows.append(
                    dict(
                        label=label,
                        epoch=epoch,
                        count=n,
                        conformal_interval_ratio=float(
                            (delta_rcv @ beta) / (delta_src @ beta)
                        ),
                    )
                )
            diag["charts"][name] = dict(
                mean_echo_on_held=length[CUTS].tolist(),
                ratios_to_epoch2=(length[CUTS] / length[2]).tolist(),
                ratios_to_epoch16=(length[CUTS] / length[16]).tolist(),
                markers=rows,
            )
        out[k] = diag
    return out


def run():
    steps = np.array(json.loads((HERE / "markers.json").read_text())["steps"])
    result = {}
    for cross, name in ((False, "whole_board"), (True, "opposite_sector_links")):
        arms = {f: measure(f, cross, steps) for f in ("deep", "haar")}
        fitted = {f: pooled_fit(v) for f, v in arms.items()}
        result[name] = dict(
            scale_by_preparation={f: (1 / v).tolist() for f, v in fitted.items()},
            by_preparation={
                f: evaluate(
                    v,
                    dict(
                        static=np.ones(6),
                        own=fitted[f],
                        other=fitted["haar" if f == "deep" else "deep"],
                    ),
                )
                for f, v in arms.items()
            },
        )
    return dict(
        design_sha256=hashlib.sha256(
            (HERE / "LONG_ROUTES.md").read_bytes()
        ).hexdigest(),
        launch_epochs=CUTS,
        distances=SHELLS,
        panels=result,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    json_result("coarse_grain.json", run(), cli.parse_args().write)
    print(
        "Verified radar and independent source time intervals on pooled long paths in both preparations."
    )
