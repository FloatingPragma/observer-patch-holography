"""Check the assigned hand streams against the actual full version archives.

Only the received contact words, branch settings and openings enter the
forecasts. Stream reconstruction audits custody after making the forecasts.
Matching active signs are counted, never used to discard a trial.
"""

from collections import Counter, defaultdict
from itertools import combinations
import json
from math import comb, factorial, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import expm
from scipy.sparse.csgraph import shortest_path

from ...chime import ports, sphere
from ...unison_loom import reader
from ...unison_spindle.law import G
from .. import law
from . import grid, prepare, probe

HERE = Path(__file__).parent


def probabilities(head, lab, lo, hi):
    """Independent forward detector, with no outcomes or RNG inputs."""
    if "seed" in head or "prepared" in head or head["level"] != 1:
        raise ValueError("expected a delivered L1 journal")
    mesh = reader.layout(head)
    a, b = mesh.pair.T
    graph = np.zeros((80, 80))
    graph[a, b] = graph[b, a] = 1
    n = head["passes"]
    seal = n + 1 + shortest_path(graph, directed=False).max(1).astype(int)
    words = sphere._codes(head).reshape(80, n, 3).swapaxes(0, 1).astype(int)
    free = expm(-1j * np.pi / 6 * G)
    plus = np.array([1, 0, 0, 1, 0]) / sqrt(2)
    hands = np.tile(plus, (80, 1)).astype(complex)
    mask, chance = [], []
    for k in range(max(seal)):
        # A stopped home has no further interactions or readings.
        active = k < seal
        hands[active] = hands[active] @ free.T
        if k < n:
            pulse = reader.pulses(ports.H[mesh.port], (lo[k] - hi[k]) / sqrt(12))
            if k == 0:
                link = pulse.copy()
                electric = np.zeros_like(pulse)
            left = (lab[k, a] == b[:, None]).argmax(1)
            right = (lab[k, b] == a[:, None]).argmax(1)
            code = words[k, a, left]
            flow = code // 3 % 3 - code // 27
            swap = (flow != 0) & ((code // 27 + code // 9 % 3) % 2 == 1)
            slot = np.zeros(80, int)
            while (slot < 3).any():
                ready = np.flatnonzero((slot[a] == left) & (slot[b] == right))
                if not len(ready):
                    raise ValueError("incomplete appointments")
                for j in ready:
                    i, r = a[j], b[j]
                    x = pulse[j] @ hands[i]
                    y = pulse[j].conj().T @ hands[r]
                    if swap[j]:
                        x, y = link[j].conj().T @ y, link[j] @ x
                    hands[i], hands[r] = x, y
                    slot[i] += 1
                    slot[r] += 1
            _, force = reader.loops_and_gradient(mesh, link)
            electric += flow[:, None, None] * reader.Y - reader.H * force
            link = link @ reader.drift(electric)
            changed = (words[k] // 27 != words[k] // 3 % 3).any(1)
            ask = changed & (words[k, :, 2] // 3 % 3 == 1)
        else:
            ask = seal == k + 1
        v = (hands[:, 0] + np.where(np.arange(80) % 2, -1j, 1) * hands[:, 3]) / sqrt(2)
        mask.append(ask)
        chance.append(abs(v) ** 2)
        hands[ask] = plus
    mask = np.array(mask)
    p = np.array(chance)[mask]
    if (
        mask[:n].sum() != 23
        or len(p) != 103
        or not mask[20, 0]
        or not np.all((0 <= p) & (p <= 1))
    ):
        raise ValueError("unexpected detector schedule or probability")
    return seal, mask, p


def groups(name):
    """Rebuild treatment tags independently of the runner."""
    for arm, offset in (("pp", 0), ("pm", 1)):
        if name == "probe":
            for seed in range(1581001, 1581009):
                yield (
                    f"{seed}-{arm}",
                    (seed, arm),
                    [(seed, 638, 15831 + offset, i) for i in range(1, 65)],
                )
        elif name == "grid":
            for j in range(5):
                for k in range(5):
                    yield (
                        f"{arm}-{j}{k}",
                        (1581001, arm),
                        [
                            (1581001, 638, 15841 + offset, 32 * (5 * j + k) + i)
                            for i in range(1, 33)
                        ],
                    )
        else:
            raise ValueError("unknown panel")


def settings(root, name, key, setting, source):
    seed, arm = setting
    original = f"{seed}-{arm}"
    folder = HERE / "records" / original
    for filename in ("home.json", "pass.npz"):
        if prepare.digest(folder / filename) != source[original]["files"][filename]:
            raise ValueError("changed original settings")
    head = json.loads((folder / "home.json").read_bytes())
    # The grid journals commit to the actual saved grid pass. Never
    # synthesize it from the plan or replace it by the original tape.
    path = folder / "pass.npz" if name == "probe" else root / (key + "-pass.npz")
    with np.load(path) as src:
        tape = dict(src)
    return head, tape


def trial(path, original, entry, stations):
    if prepare.digest(path) != entry["file"]:
        raise ValueError("different version archive")
    with np.load(path) as src:
        book = dict(src)
    sample = (*original, book)
    law.audit(*sample)
    left, tape, signs, s = law.deliver(*sample, 0)
    right, other, copy, t = law.deliver(*sample, 79)
    if (
        left != right
        or s["active_sha256"] != t["active_sha256"]
        or s["active_sha256"] != entry["active"]
    ):
        raise ValueError("mismatched active versions")
    for col in ("lo", "hi", "lab"):
        np.testing.assert_array_equal(tape[col], other[col], strict=True)
    np.testing.assert_array_equal(signs, copy, strict=True)
    if signs[20, 0] != entry["sign"] or abs(entry["sign"]) != 1:
        raise ValueError("incorrect reported answer")
    for field, attr in (("local", "local_sha256"), ("end", "seal")):
        if [({0: s, 79: t}[j])[attr] for j in stations] != entry[field]:
            raise ValueError("incorrect terminal receipt")
    return left, tape, book


def differences(group, repeats):
    """Measure the exact scope of any matching active commitments."""
    for pair in combinations(repeats, 2):
        (i, a), (j, b) = pair
        fields = {k for k in a if not np.array_equal(a[k], b[k])}
        if fields != {"hand", "local_root"}:
            raise ValueError("unexpected pair differences", group, i, j, fields)
        times, homes = np.nonzero(a["hand"] != b["hand"])
        np.testing.assert_array_equal(times + 1, a["seal"][homes])
        np.testing.assert_array_equal(
            np.sort(homes), np.flatnonzero((a["local_root"] != b["local_root"]).any(1))
        )
        yield [group, i, j, len(homes), sorted(set(map(int, homes)) & {0, 79})]


def pair_law(p, n, limit):
    """Coefficients through the observed pair count, using transcript power sums."""
    # A_j is z^(j choose 2) / j!. D_j extracts x^j in x A'(x) / A(x).
    a = np.zeros((n + 1, limit + 1))
    d = np.zeros_like(a)
    mass = np.zeros_like(a)
    mass[0, 0] = 1
    power = np.array([np.prod(p**k + (1 - p) ** k) for k in range(n + 1)])
    for j in range(1, n + 1):
        m = comb(j, 2)
        if m <= limit:
            a[j, m] = 1 / factorial(j)
        d[j] = j * a[j]
        for i in range(1, j):
            d[j] -= np.convolve(d[i], a[j - i])[: limit + 1]
        for i in range(1, j + 1):
            mass[j] += power[i] * np.convolve(d[i], mass[j - i])[: limit + 1]
        mass[j] /= j
    return mass[n] * float(factorial(n))


def lower_tail(groups, limit):
    mass = np.array([1.0])
    for p, n in groups:
        mass = np.convolve(mass, pair_law(p, n, limit))[: limit + 1]
    if mass.min() < 0 or mass.sum() > 1 + 1e-10:
        raise ArithmeticError("invalid pair distribution")
    return float(mass.sum())


def panel(root, name, states):
    src = root / name
    ref, controller, forecast, stations = {
        "probe": ("probe.json", probe, "remote.json", [0, 0, 79]),
        "grid": ("trials.json", grid, "grid.json", [0, 79]),
    }[name]
    pin = src / "manifest.json"
    data = json.loads(pin.read_bytes())
    if pin.read_bytes() != (HERE / ref).read_bytes() or any(
        data[k] != v for k, v in controller.pin().items()
    ):
        raise ValueError("different run or forecasts")
    cases = data["cases"]
    if list(cases) != list(controller.TREATMENTS):
        raise ValueError("changed treatment list")
    locked = json.loads((HERE / forecast).read_bytes())["groups"]
    forecasts = {r["key"]: r["p"] for rows in locked.values() for r in rows}
    source = json.loads((HERE / "records" / "manifest.json").read_bytes())["cases"]
    tags, raws, full, files = set(), set(), set(), set()
    freq = Counter()
    matches = []
    predictions = []
    pairs_without_target = []
    expectation = variance = 0.0
    margin = 1.0
    site_error = 0.0
    for group, setting, streams in groups(name):
        original = settings(src, name, group, setting, source)
        repeats = defaultdict(list)
        other = defaultdict(list)
        for i, tag in enumerate(streams, 1):
            key = f"{group}-{i:02d}"
            if controller.TREATMENTS[key] != (*setting, *tag[2:], 0, 21):
                raise ValueError("wrong stream assignment")
            entry = cases[key]
            head, tape, book = trial(src / (key + ".npz"), original, entry, stations)
            if i == 1:
                seal, mask, p = probabilities(head, tape["lab"], tape["lo"], tape["hi"])
                err = abs(forecasts[group] - p[mask[:20].sum()])
                if err > 1e-9:
                    raise ValueError("forecast mismatch")
                site_error = max(site_error, float(err))
            # One verified pass per setting is shared by all repetitions.
            rng = np.random.default_rng(tag)
            state = json.dumps(rng.bit_generator.state, sort_keys=True)
            if state in states or tag in tags:
                raise ValueError("reused generator")
            states.add(state)
            tags.add(tag)
            draws = rng.random(len(p))
            expected = np.zeros(mask.shape, dtype=np.int8)
            expected[mask] = np.where(draws < p, 1, -1)
            np.testing.assert_array_equal(book["seal"], seal)
            np.testing.assert_array_equal(book["hand"], expected)
            margin = min(margin, float(np.min(abs(draws - p))))
            raws.update(draws)
            files.add(entry["file"])
            full.add(book["hand"].tobytes())
            repeats[entry["active"]].append((i, book))
            active = book["hand"][:-1].copy()
            active[20, 0] = 0
            other[active.tobytes()].append(entry["sign"])
        if name == "grid":
            for cluster in other.values():
                if len(cluster) == 2:
                    q0 = forecasts[group]
                    pairs_without_target.append((group, cluster, q0**2 + (1 - q0) ** 2))
                elif len(cluster) > 2:
                    raise ValueError("conditional test requires disjoint pairs")
        for identical in repeats.values():
            freq[len(identical)] += 1
            matches.extend(differences(group, identical))
        q = p[:23]
        c2 = float(np.prod(q**2 + (1 - q) ** 2))
        c3 = float(np.prod(q**3 + (1 - q) ** 3))
        n = len(streams)
        predictions.append((q, n))
        expectation += comb(n, 2) * c2
        variance += comb(n, 2) * c2 * (1 - c2) + 6 * comb(n, 3) * (c3 - c2 * c2)
    if len(tags) != len(cases) or len(set(r["active"] for r in cases.values())) != sum(
        freq.values()
    ):
        raise ValueError("incomplete trials or cross-setting match")
    conditional = np.ones(1)
    for _, _, collision in pairs_without_target:
        conditional = np.convolve(conditional, [1 - collision, collision])
    return dict(
        omit_release=dict(
            pairs=pairs_without_target, probabilities=conditional.tolist()
        )
        if name == "grid"
        else None,
        manifest=prepare.digest(pin),
        settings=len(forecasts),
        trials=len(cases),
        streams=len(tags),
        distinct_draws=len(raws),
        reproduced_signs=len(cases) * 103,
        version_files=len(files),
        distinct_hands=len(full),
        distinct_active=sum(freq.values()),
        multiplicity={str(k): freq[k] for k in sorted(freq)},
        matched_pairs=len(matches),
        expected_pairs=expectation,
        sd_pairs=sqrt(variance),
        retrospective_lower_tail=lower_tail(predictions, len(matches)),
        min_draw_margin=margin,
        max_forecast_error=site_error,
        pairs=matches,
    )


def report(root, names=("probe", "grid")):
    states = set()
    return {name: panel(root, name, states) for name in names}


if __name__ == "__main__":
    print(
        json.dumps(
            report(Path(sys.argv[1]), sys.argv[2:] or ("probe", "grid")),
            indent=1,
            allow_nan=False,
        )
    )
