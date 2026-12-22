"""Conditional returns using the unchanged Thread contacts, kicks and reads."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from subprocess import check_output
import json
import sys
from tempfile import TemporaryDirectory
import numpy as np

from ...chime import sphere
from ...unison import versions
from ...unison_shuttle import law as shuttle
from .. import law, run
from ..payment.run import opening, check_replay

HERE = Path(__file__).parent
ROOT = HERE / "records"
PLAN = "42a4d7bc1b1f6126d35d0ff8e3f8fc2f6caad3a1ef4ed9e5547a6f6ee956af95"
FIRST = 1541001
STARTS = range(FIRST, FIRST + 128)
digest = run.booking.digest


def paths(graph):
    def extend(path):
        if len(path) == 5:
            yield path
            return
        for i in sorted(graph[path[-1]]):
            if i not in path and not set(graph[i]).intersection(path[:-1]):
                yield from extend(path + [i])

    reserved = set()
    for i in range(len(graph)):
        for chain in extend([i]):
            if reserved.isdisjoint(chain):
                yield chain
                reserved.update(chain)
                for h in chain:
                    reserved.update(graph[h])


def prepare(seed):
    graph = sphere.adjacency(sphere.sphere(1).tolist())
    rng = np.random.default_rng([seed, 441])
    initial = np.ones(len(graph), int)
    agenda = []
    for k, (v, h, a, m, b) in enumerate(paths(graph)):
        initial[a], initial[v] = 2, 0
        delay = 1 + 2 * ((seed - FIRST + k) % 2)
        w = np.minimum(3, rng.geometric(0.5, 4))
        w[2] += delay
        dates = (2 + np.cumsum(w)).tolist()
        agenda.append((v, h, [a, m, b, m, a], dates))

    def offers(index, pairs, ids, loads):
        t = index + 1
        signs = rng.integers(2, size=len(pairs)).astype(bool)
        favour = {}
        override = {}
        for v, h, route, dates in agenda:
            a = route[0]
            j = sum(day < t for day in dates)
            if t <= dates[-1]:
                if loads[v] != 0 or loads[route[j]] != 2:
                    raise ValueError("unexpected approach")
                favour[v] = False
                favour[route[j]] = True
                if t == dates[j]:
                    src, dst = route[j : j + 2]
                    favour[dst] = True
                    override[min(src, dst), max(src, dst)] = dst
            elif t == dates[-1] + 1:
                if loads[a] != 2 or loads[v] != 0:
                    raise ValueError("bad release")
                favour[v] = favour[h] = False
                favour[a] = True
                override[min(v, h), max(v, h)] = v
            elif loads[a] != 1:
                if t != dates[-1] + 2 or loads[h] != 0:
                    raise ValueError("missed release")
                favour[h] = False
                favour[a] = True
        for (i, j), edge in zip(pairs, ids, strict=True):
            if (i, j) in override:
                signs[edge] = override[i, j] == i
            elif i in favour:
                signs[edge] = favour[i]
            elif j in favour:
                signs[edge] = not favour[j]
        return "sign", signs

    return initial, offers


def execute(seed, base=None):
    initial, control = prepare(seed)
    with versions.active_reads(law.trigger), opening(initial, seed):
        if base is None:
            sample = shuttle.simulate(1, seed, 0, late=True, offer_order=control)
        else:
            sample = shuttle.settle(1, seed, base, offer_order=control)
    log, tape, book = law._tag(*sample)
    log["prepared"] = dict(plan=PLAN)
    if (
        log["strict_repairs"] != 8
        or log["passes"] > 19
        or set(log["final_loads"]) != {1}
    ):
        raise ValueError("incomplete repairs")
    return log, tape, book


def key(seed):
    return f"L1-{seed}"


def one(job):
    base, root, seed = job
    sample = execute(seed, base)
    check_replay(sample, execute(seed))
    seals = run.check_copies(*sample)
    info, tape, book = sample
    dest = root / key(seed)
    dest.mkdir()
    (dest / "home.json").write_text(
        json.dumps(info, sort_keys=True, separators=(",", ":")) + "\n"
    )
    np.savez_compressed(dest / "pass.npz", **tape)
    np.savez_compressed(dest / "versions.npz", **book)
    return key(seed), dict(
        writes=info["passes"],
        strict=info["strict_repairs"],
        seals=seals,
        files={f: digest(dest / f) for f in run.booking.FILES},
    )


def pin():
    if digest(HERE / "PLAN.md") != PLAN:
        raise ValueError("changed plan")
    return dict(collider=run.booking.KERNEL, kernel_sha256=run.KERNEL_HASH, plan=PLAN)


def generate(repo, root):
    header = pin()
    code = check_output(
        ["git", "-C", repo, "show", run.booking.KERNEL + ":" + run.KERNEL_FILE]
    )
    if run.sha256(code).hexdigest() != run.KERNEL_HASH:
        raise ValueError("wrong kernel")
    root.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory() as tmp:
        base = Path(tmp)
        (base / run.KERNEL_FILE).parent.mkdir(parents=True)
        (base / run.KERNEL_FILE).write_bytes(code)
        (base / "package.json").write_text('{"type":"module"}')
        with ProcessPoolExecutor(max_workers=3) as pool:
            cases = dict(pool.map(one, [(base, root, s) for s in STARTS]))
    (root / "manifest.json").write_text(
        json.dumps(dict(**header, numpy=np.__version__, cases=cases), indent=1) + "\n"
    )
    print(len(cases), digest(root / "manifest.json"), flush=True)


def read(seed, root=ROOT, extra=()):
    data = json.loads((root / "manifest.json").read_bytes())
    if any(data[k] != v for k, v in pin().items()) or list(data["cases"]) != list(
        map(key, STARTS)
    ):
        raise ValueError("unrecognized experiment")
    dest = root / key(seed)
    row = data["cases"][key(seed)]
    if row["files"] != {f: digest(dest / f) for f in run.booking.FILES}:
        raise ValueError("changed records")
    log = json.loads((dest / "home.json").read_bytes())
    with np.load(dest / "pass.npz") as a, np.load(dest / "versions.npz") as b:
        tape, book = dict(a), dict(b)
    if (
        log["seed"] != seed
        or log["prepared"] != {"plan": PLAN}
        or row["writes"] != log["passes"]
        or log["strict_repairs"] != row["strict"]
    ):
        raise ValueError("identity")
    law.audit(log, tape, book)
    copies = [law.deliver(log, tape, book, h) for h in (0, 79, *extra)]
    if [view[-1] for view in copies[:2]] != row["seals"]:
        raise ValueError("wrong receipts")
    info, meters, hands, seal = copies[0]
    for i, m, h, s in copies[1:]:
        if i != info or "seed" in i or s["active_sha256"] != seal["active_sha256"]:
            raise ValueError("mismatched receiver")
        np.testing.assert_array_equal(hands, h, strict=True)
        for name in meters:
            np.testing.assert_array_equal(m[name], meters[name], strict=True)
    return copies


if __name__ == "__main__":
    generate(Path(sys.argv[1]), Path(sys.argv[2]))
