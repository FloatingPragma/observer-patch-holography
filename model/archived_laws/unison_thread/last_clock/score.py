"""Read each owner's one outcome after validating the frozen conditional forecasts."""

import json
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np
from scipy.sparse.csgraph import shortest_path


from ..compass import archive, late, orbit
from .delivery import HERE, PLAN, STARTS
from .forecast import GRID, ROBUST, VIEW

LABELS = ("local", "spatial_mean")
SIGNS = HERE / "owners.json"


def read(view=VIEW):
    meta = json.loads((view / "hashes.json").read_bytes())
    if (
        archive.digest(HERE / "PLAN.md") != meta["plan"]
        or meta["plan"] != PLAN
        or archive.digest(archive.ROOT / "manifest.json") != meta["sample"]
    ):
        raise ValueError("changed plan or sample")
    for key in STARTS:
        filename = key + ".npz"
        if archive.digest(view / filename) != meta["files"][filename]:
            raise ValueError("changed forecast")
        with np.load(view / filename) as data:
            yield key, dict(data)


def collect(root, view=VIEW, dest=SIGNS):
    if dest.exists():
        raise FileExistsError(dest)
    packet = {"forecast": archive.digest(view / "hashes.json"), "signs": {}}
    proofs = {}
    for key, f in read(view):
        with np.load(root / (key + "-owners.npz")) as src:
            signs = src["signs"]
            for field in ("active", "local"):
                proofs[key + "-" + field] = src[field]
        if signs.shape != f["homes"].shape or not np.all(abs(signs) == 1):
            raise ValueError("wrong sign stream")
        packet["signs"][key] = dict(
            zip(f["homes"].tolist(), signs.tolist(), strict=True)
        )
    np.savez(dest.with_suffix(".npz"), **proofs)
    packet["proofs"] = archive.digest(dest.with_suffix(".npz"))
    dest.write_text(json.dumps(packet, indent=1) + "\n")


def checks(key, f, signs, proofs):
    """Recompute the private commitments from the measured delivery lengths."""
    record = archive.cases()[key]
    info, _ = archive.inputs(key)
    links = np.asarray(info["neighbors"])
    n = len(links)
    graph = np.zeros((n, n))
    graph[np.arange(n)[:, None], links] = 1
    steps = shortest_path(graph, unweighted=True, method="D").astype(int)
    digest = record["seals"][0]["active_sha256"]
    active = proofs[key + "-active"]
    if sha256(active.tobytes()).hexdigest() != digest:
        raise ValueError("wrong active commitment")
    local = proofs[key + "-local"]
    if f["stop"] != record["writes"]:
        raise ValueError("wrong stop")
    size = (n + 7) // 8
    mask = np.zeros((steps.max() + 1, size), dtype="u1")
    addrs = np.arange(n)
    for h, time, sign, root in zip(f["homes"], f["seal"], signs, local, strict=True):
        delay = steps[h].max() + 1
        if time != f["stop"] + delay:
            raise ValueError("wrong terminal label")
        # Each bit of each import agrees with the delivery recurrence at
        # distance d. No entry at d=0 belongs to an import.
        mask.fill(0)
        np.bitwise_or.at(mask, (steps[h], addrs // 8), (1 << (addrs % 8)).astype("u1"))
        chain = active[h].tobytes()
        for fresh in mask[1:delay]:
            chain = sha256(chain + fresh.tobytes() + bytes(33)).digest()
        sealed = sha256(
            chain + bytes(size) + bytes([int(sign) % 256]) + bytes.fromhex(digest)
        ).digest()
        if sealed != root.tobytes():
            raise ValueError("wrong owner commitment")


def fixed(p, answers, skip):
    def gain(q):
        return float(np.log((observed[:, 0] - orbit.PAD) / (q + orbit.PAD)).sum())

    observed = np.where(answers[:, None] == 1, p, 1 - p)
    if observed[:, 0].min() <= orbit.PAD:
        raise ValueError("nominal below padding")
    grid = [gain(q) for q in observed[:, 1:].T]
    return dict(
        rows=len(p),
        plus=int((answers == 1).sum()),
        predicted=float(p[:, 0].sum()),
        sd=float(np.sqrt((p[:, 0] * (1 - p[:, 0])).sum())),
        stopped_delivery=gain(np.where(answers == 1, skip, 1 - skip)),
        local=grid[: len(GRID)],
        spatial_mean=grid[len(GRID) :],
    )


def sensitivity(p, dp, answers):
    """Local score, projecting specified nuisance tangent columns at unit rate."""
    root = np.sqrt(p * (1 - p))
    x = dp / root[:, None]
    z = ((answers == 1) - p) / root

    def reduced(i, nuisance):
        v = x[:, i]
        if nuisance:
            design = x[:, nuisance]
            v = v - design @ np.linalg.lstsq(design, v, rcond=None)[0]
        norm = float(np.linalg.norm(v))
        return dict(fisher=norm**2, resolution=1 / norm, z=float(v @ z / norm))

    return dict(
        local=reduced(0, []),
        spatial_mean=reduced(1, []),
        local_adjusted=reduced(0, [2, 3, 4]),
        mean_adjusted=reduced(1, [2, 3, 4]),
        local_differential=reduced(0, [1, 2, 3, 4]),
    )


def phase_weights(tables):
    """No access to assignment indices or signs. Normalize against the disk."""
    weights, means = [], []
    for table in tables:
        p = orbit.reference(table[0])
        row, expected = [], []
        for rival in table[1:]:
            w, value, _, _ = orbit.factors(p, rival)
            # The final arithmetic padding already entered the denominator.
            if orbit.normalize(w, rival) - orbit.PAD > 1:
                raise ValueError("invalid phase bound")
            row.append(w)
            expected.append(value)
        weights.append(row)
        means.append(expected)
    return np.array(weights), np.sum(means, axis=0)


def phases(f, answers):
    w, expected = phase_weights(f["tables"])
    pos, selected = f["position"], f["choose"]
    i = np.arange(len(pos))
    y = (answers[selected] == 1).astype(int)
    log_weight = np.log(w[i, :, pos, y]).sum(axis=0)

    def split(values):
        return dict(zip(LABELS, [x.tolist() for x in np.split(values, 2)], strict=True))

    return dict(rows=len(pos), logs=split(log_weight), expected=split(expected))


def start(f, answers):
    homes = f["homes"]
    if homes[0] != 0 or not np.all(np.diff(homes) > 0):
        raise ValueError("wrong owner order")
    T = int(f["stop"])
    active = T - f["reset"]
    late_size = T - np.maximum(f["reset"], late.FIRST)
    return dict(
        writes=T,
        population=int(f["population"]),
        active_ticks=int(active.sum()),
        late_ticks=int(late_size.sum()),
        with_late=int((late_size > 0).sum()),
        gain=float(f["gain"]),
        se=float(f["se"]),
        home_zero=dict(
            last=int(f["reset"][0]),
            seal=int(f["seal"][0]),
            sign=int(answers[0]),
            p=float(f["prob"][0, 0]),
            local_cost=float(f["accumulated"][0, 0]),
            mean_cost=float(f["accumulated"][0, 1]),
            local_beta_001=float(f["prob"][0, 1 + GRID.index(0.001)]),
        ),
        fixed=fixed(f["prob"], answers, f["skip"]),
        tangent=sensitivity(f["prob"][:, 0], f["dp"], answers),
        phases=phases(f, answers),
    )


def report(view=VIEW, outcomes=SIGNS):
    panel = dict(read(view))
    owners = json.loads(outcomes.read_bytes())
    if owners["forecast"] != archive.digest(view / "hashes.json"):
        raise ValueError("unexpected forecast digest")
    if archive.digest(outcomes.with_suffix(".npz")) != owners["proofs"]:
        raise ValueError("changed owner commitments")
    with np.load(outcomes.with_suffix(".npz")) as src:
        proofs = dict(src)
    runs, signs = {}, []
    for k, f in panel.items():
        rows = owners["signs"][k]
        np.testing.assert_array_equal([int(x) for x in rows], f["homes"])
        obs = np.array(list(rows.values()))
        if not np.all(abs(obs) == 1):
            raise ValueError("missing owner measurement")
        checks(k, f, obs, proofs)
        runs[k] = start(f, obs)
        signs.append(obs)

    def concat(name):
        return np.concatenate([s[name] for s in panel.values()])

    def total(name):
        return {
            a: np.sum([s["phases"][name][a] for s in runs.values()], axis=0).tolist()
            for a in LABELS
        }

    p, y = concat("prob"), np.concatenate(signs)
    return dict(
        grid=GRID,
        phase_grid=ROBUST,
        threshold=float(np.log(600)),
        owners=archive.digest(outcomes),
        fixed=fixed(p, y, concat("skip")),
        tangent=sensitivity(p[:, 0], concat("dp"), y),
        phases=dict(
            rows=sum(s["phases"]["rows"] for s in runs.values()),
            logs=total("logs"),
            expected=total("expected"),
        ),
        starts=runs,
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        collect(*map(Path, sys.argv[1:]))
    else:
        print(json.dumps(report(), indent=1, allow_nan=False))
