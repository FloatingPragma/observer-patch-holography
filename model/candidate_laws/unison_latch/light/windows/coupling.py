"""Audit the L1 late comparisons independently of the random-input driver."""

from collections import Counter
import gzip
import json

import numpy as np

from ....chime import ports
from ....unison_knot.predict import _tick, native
from ....unison_loom import reader
from ....unison_reply import front, packet
from ... import law
from ..refinement import chart, later, ordinary, read
from . import acquire, matched, phase


def mask(run):
    """Determine active reads from load words alone, before using signs."""
    words = read.words(run[0])
    after = words // 3 % 3
    ask = (after != words // 27).any(axis=2) & (after[:, :, -1] == 1)
    np.testing.assert_array_equal(ask, run[2] != 0)
    return ask


def uniforms(seed, ask, control=None):
    """Index the original stream in one pass. Unasked entries stay NaN."""
    if control is None:
        control = ask
    common = min(len(ask), len(control))
    gen = np.random.default_rng([seed, 638])
    covered = np.zeros_like(ask)
    covered[:common] = control[:common]
    values = np.full(ask.shape, np.nan)
    values[covered] = gen.random(np.count_nonzero(covered))
    extra = ask & ~covered
    for j in np.flatnonzero(extra.any(axis=1)):
        row = np.random.default_rng([seed, 638, 1, int(j + 1)]).random(80)
        values[j, extra[j]] = row[extra[j]]
    values[~ask] = np.nan
    return values, gen


def replay(arm, ask, values, remaining, digest):
    """Run Latch itself to seal with a preindexed vector, no instrument hook."""
    seed = arm[0]
    draws = iter(row[active] for row, active in zip(values, ask, strict=True))

    class Stream:
        def random(self, size):
            batch = next(draws, None)
            if batch is None:
                return remaining.random(size)  # seal reads
            if size != len(batch):
                raise ValueError("different active read count")
            return batch

    def source(key):
        if key == seed:
            return later.Exchange(arm)
        if key == [seed, 638]:
            return Stream()
        raise ValueError("unknown stream")

    result = law.simulate(1, seed, source=source)
    if packet.full_digest(result) != digest:
        raise ValueError(("independent replay failed", arm))


def probability49(run):
    """Follow the unpaired hand from 51 to 49. No uniforms or signs as inputs."""
    i, t, _ = run
    data = ordinary.inputs(i, t["lo"], t["hi"], t["lab"])
    mesh = data.mesh
    state = ordinary.entrance(data, np.ones(len(mesh.pair), bool))
    index = {tuple(pair): e for e, pair in enumerate(mesh.pair)}
    words = read.words(i)
    site, hand = 51, native(0)
    for j, gain in enumerate(data.gains[:3]):
        hand = _tick() @ hand
        links, momentum = state
        m = momentum[:, :3, :3].trace(axis1=1, axis2=2).imag
        x = (t["lo"][j] + t["hi"][j]) / 2 - m
        z = (t["lo"][j] - t["hi"][j]) / 2
        r = 1 + (1 + 2 * abs(m) - gain**2 - 2 * m * gain) / (x**2 + z**2)
        turns = reader.pulses(ports.H[mesh.port], z * np.sqrt(r / 3))
        peers = t["lab"][j]
        for a, b in front._contacts(peers):
            if site not in (a, b):
                continue
            e = index[a, b]
            if words[j, a, list(peers[a]).index(b)] in (22, 58):
                raise ValueError("joint measurement on the tracked path")
            hand = (turns[e] if site == a else turns[e].conj().T) @ hand
            if gain[e]:
                hand = (links[e] if site == a else links[e].conj().T) @ hand
                site = b if site == a else a
        if bool(law.trigger(words[j])[site]) != (j == 2):
            raise ValueError("unexpected hand reset")
        state = ordinary.step(mesh, state, gain)
    if site != 49:
        raise ValueError("wrong hand")
    return float(abs(np.vdot(native(site), hand)) ** 2)


def hand49(run, uniforms):
    _, t, h = run
    p = probability49(run)
    draw = float(uniforms[2, 49])
    assert (1 if draw < p else -1) == h[2, 49]
    loads = read.words(run[0])[2, :, -1] // 3 % 3
    np.testing.assert_array_equal(loads[[46, 49, 51, 69]], [1, 1, 2, 1])
    return dict(
        probability=p,
        draw=draw,
        rank=int(np.count_nonzero(h[2, :50])),
        sign=int(h[2, 49]),
        priority85=float(-t["close"][2, 85] - (1 + h[2, 49]) / 2),
        next_order=t["lab"][3, 49].tolist(),
        gain12=int(ordinary.inputs(run[0], t["lo"], t["hi"], t["lab"]).gains[3, 12]),
    )


def path(mesh, run):
    """Contacts in the 914 chain, with local positions and incoming loads."""
    i, t, _ = run
    words = read.words(i)
    links = []
    for w, edges in ((3, [39]), (4, [35, 36, 78]), (5, [80, 40, 44, 105])):
        peers = t["lab"][w - 1]
        for e in edges:
            a, b = mesh.pair[e]
            left, right = list(peers[a]).index(b), list(peers[b]).index(a)
            code = int(words[w - 1, a, left])
            loads = [code // k % 3 for k in (27, 9, 3, 1)]
            links.append(
                dict(w=w, e=e, homes=[int(a), int(b)], slots=[left, right], loads=loads)
            )
    return links


def local(base, trial, geometry, diff, vertex, time):
    """Test the four early differences using only an incident kick and base."""
    inputs = [
        (int(j), int(e))
        for j, e in np.argwhere(diff[:time])
        if j + geometry["ring"][e, vertex] <= time
    ]
    i, t, _ = base
    actual = trial[1]["rate"][time, vertex] - t["rate"][time, vertex]
    expected = np.zeros(4)
    if inputs:
        ((j, edge),) = inputs
        assert j + 1 == time
        data = ordinary.inputs(i, t["lo"], t["hi"], t["lab"])
        state = ordinary.entrance(data, np.ones(len(data.mesh.pair), bool))
        for g in data.gains[:time]:
            state = ordinary.step(data.mesh, state, g)
        tr = reader.loops_and_gradient(data.mesh, state[0])[0][vertex]
        gain = front._gains(data.mesh, read.words(trial[0]), trial[1]["lab"])
        kick = gain[j, edge] - data.gains[j, edge]
        s = phase.incidence(data.mesh)[vertex, edge]
        assert abs(s) == 1
        three = complex(*tr[:2]) * np.expm1(1j * s * kick / 9)
        two = complex(*tr[2:]) * np.expm1(-1j * s * kick / 6)
        expected = np.array([three.real, three.imag, two.real, two.imag])
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-11)
    return dict(
        gain_edges=[e for _, e in inputs],
        max_delta=float(max(abs(actual))),
        error=float(max(abs(actual - expected))),
    )


def count(stats, geometry, w, e, base, trial):
    """Propagate competing gains forward without a graph-distance table."""
    loop, _, diff, _ = read.match(base, trial, e, 0, w)
    edges = geometry["edges"]
    np.testing.assert_array_equal(np.argwhere(diff[:w]), [[w - 1, e]])
    np.testing.assert_array_equal(loop[:w], 0)
    np.testing.assert_array_equal(np.flatnonzero(loop[w]), edges[e])
    a, b = base[2][w - 1], trial[2][w - 1]
    stats["shared"] += int(np.count_nonzero(a * b))
    stats["flipped"] += int(np.count_nonzero(a * b < 0))
    stats["mask_changes"] += int(np.count_nonzero((a != 0) != (b != 0)))
    first = read.hits(loop, 1e-10) - 1
    reached = np.zeros_like(loop, dtype=bool)
    blocked = np.zeros_like(reached)
    others = diff.copy()
    others[w - 1, e] = False
    reached[w, edges[e]] = True
    for j in range(len(loop) - 1):
        for active, injected in ((reached, False), (blocked, others[j])):
            exits = active[j, edges].any(axis=1) | injected
            active[j + 1, edges[exits]] = True
    seen = np.flatnonzero(first >= 0)
    clean = ~blocked[first[seen], seen]
    early = ~reached[first[seen], seen]
    if np.any(early & clean):
        raise ValueError("isolated response before source support")
    stats["missing"] += len(first) - len(seen)
    stats["early"] += int(early.sum())
    stats["isolated"] += int(clean.sum())
    for angle, deadline, label in (
        [(72, 4, "U"), (180 - np.degrees(np.arctan(2)) / 2, 7, "C")]
        if w == 2
        else [(108, 6, "B")]
    ):
        available = np.abs(np.degrees(geometry["angle"][e]) - angle) < 1e-9
        if deadline < len(loop):
            stats[label] += int(np.count_nonzero(available & ~blocked[deadline]))
    return loop, diff


def report(full=False):
    raw = {arm: run for p in acquire.PHASES for arm, run in acquire.load(p)}
    addressed = dict(matched.load())
    assert list(raw) == list(addressed)
    receipts = {
        p: json.loads(gzip.decompress(acquire.paths(p)[0].read_bytes()))["cases"]
        for p in (*acquire.PHASES, "addressed")
    }
    info = next(iter(raw.values()))[0]
    geometry, mesh = chart.maps(info), reader.layout(info)
    results = {}
    for kind, runs in (("stream", raw), ("addressed", addressed)):
        stats = {2: Counter(), 3: Counter()}
        checked = 0
        cases = {}
        for arm, trial in runs.items():
            seed, w, e, _ = arm
            base = raw[seed, 0, -1, 0]
            key = acquire.name(arm)
            if e < 0:
                assert receipts["opening"][key] == receipts["addressed"][key]
            ask = mask(trial)
            ref = mask(base) if kind == "addressed" else None
            draws, gen = uniforms(seed, ask, ref)
            if ref is not None:
                common = min(len(ref), len(ask))
                both = ref[:common] & ask[:common]
                np.testing.assert_array_equal(
                    draws[:common][both], uniforms(seed, ref)[0][:common][both]
                )
            inspect = (seed, w, e) in (
                (202612917, 3, 55),
                (202612917, 3, 71),
                (202612914, 3, 39),
            )
            if full or inspect or e < 0:
                label = "addressed" if ref is not None else "late" if w else "opening"
                replay(arm, ask, draws, gen, receipts[label][key]["full"])
                checked += 1
            if not w:
                continue
            loop, diff = count(stats[w], geometry, w, e, base, trial)
            if inspect:
                if seed == 202612917:
                    details = hand49(trial, draws)
                    v = 23 if e == 55 else 2
                    time = 4
                else:
                    details = dict(path=path(mesh, trial))
                    v = 28
                    time = 5
                    for k in ("lo", "hi"):
                        edges = [80, 40, 44, 105]
                        np.testing.assert_array_equal(
                            base[1][k][4, edges], trial[1][k][4, edges]
                        )
                cases[e] = dict(
                    **details,
                    local=local(base, trial, geometry, diff, v, time),
                    vertex=v,
                    first=[int(read.hits(loop[:, v], tol)) - 1 for tol in read.LEVELS],
                    gains=[np.flatnonzero(x).tolist() for x in diff[2:5]],
                )
        results[kind] = dict(stats=stats, cases=cases, replayed=checked)
    base = raw[202612917, 0, -1, 0]
    results["base49"] = hand49(base, uniforms(202612917, mask(base))[0])
    results["base_path"] = path(mesh, raw[202612914, 0, -1, 0])
    return results


if __name__ == "__main__":
    print(json.dumps(report(full=True), allow_nan=False))
