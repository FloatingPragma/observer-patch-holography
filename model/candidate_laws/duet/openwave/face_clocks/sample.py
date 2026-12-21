"""Two face questions bracketing an unguided visit. No predicted rates as inputs."""

from copy import deepcopy
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.calorimeter.flight import apparatus
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
SEED = 202612220216
N = 65536
HOMES = (0, 1, 5, 6, 15)
WITNESSES = (0, 6, 15)
OTHERS = (0, 1, 5, 15)
PASSIVE = [HOMES.index(h) for h in OTHERS]
PANELS = tuple(product(("near", "far"), (1, -1)))
MARK, HOLD, VETO, OTHER = range(-4, 0)
CAUSE = {MARK: "F", 0: "0", 15: "15", 16: "16"}
COLUMNS = (
    ["arm", "sign", "exit", "start6", "end6", "veto"]
    + [f"{kind}{i}" for kind in ("Q", "T") for i in HOMES]
    + ["first0", "first6", "first15"]
    + [f"{kind}{i}" for kind in ("C", "B") for i in OTHERS]
    + ["count"]
)


def opening(arm, sign):
    load = np.ones(20, int)
    load[0] += sign
    load[[1, 4, 15, 16 if arm == "near" else 12]] -= sign
    sim = law.ExponentialRepair(load, *apparatus()[0])
    sim.reserve2[:] = 6
    sim.reserve2[[0, 6]] = 7
    sim.energy2 = sim.total()
    sim.hands[:] = np.eye(5)[4]
    sim.hands[0] = np.eye(5)[0]
    # Conditional launch, summing the work answer. Earlier refusals
    # at 0 and 6 preserve their sharp input rays.
    rays = []
    for work in range(3):
        trial = deepcopy(sim)
        rec, _ = trial.compare(
            event(sim, (0, 6), int(sign < 0)), Branch((0, 0, work, 4))
        )
        assert rec["outcome"] == "odd" and np.all(trial.reserve2 == 6)
        rays.append(trial.hands[[0, 6]])
    np.testing.assert_allclose(
        abs(np.sum(rays * rays[0].conj(), axis=-1)), 1, atol=1e-12, rtol=0
    )
    return trial


def catalogue(sim, arm):
    ops, codes, actors, slots = [], [], [], []
    for kind, size, bits in (("load", 30, 2), ("face", 12, 5), ("reserve", 30, 2)):
        assert size * bits == 60
        for index, bit in product(range(size), range(bits)):
            op = law.Opportunity(kind, index, bit)
            homes = sim.actors(op)
            rec = deepcopy(sim).apply(op)
            code = OTHER
            if kind == "face" and index == 5:
                assert homes == HOMES and rec["outcome"] == "stable"
                code = MARK
            elif rec["before"] != rec["after"]:
                assert kind == "load" and 6 in homes
                code = next(i for i in homes if i != 6)
                assert rec["outcome"] == ("odd" if code == 0 else "strict")
            elif rec["outcome"] == "odd":
                assert homes == (0, 6)
                code = HOLD
                # The traveller occupies the second endpoint.
                turn = (
                    law.pulse(int(sim.mesh.port[index]), (2 * bit - 1) * np.pi / 6)
                    .conj()
                    .T
                )
            elif kind == "load" and homes == (6, 16):
                assert arm == "far" and rec["outcome"] == "insufficient_reserve"
                code = VETO
            elif 6 in homes:
                assert rec["outcome"] in ("empty_reserve", "stable")
            ops.append(op)
            codes.append(code)
            actors.append([*homes] + [20] * (5 - len(homes)))
            slots.append([homes.index(i) if i in homes else 5 for i in HOMES])
    assert set(codes) == {MARK, HOLD, OTHER, 0, 15, 16 if arm == "near" else VETO}
    # Sites outside 6 can turn inside the upper sector. Their sharp
    # readiness is constant until exit. Slot 20 always approves.
    rates = [sim.readiness_amplitudes(sim.store_levels(i)) for i in range(20)]
    sharp = np.array([p[4] for p, _ in rates] + [1.0])
    np.testing.assert_allclose(sharp[:-1], [p[3] for p, _ in rates], atol=1e-12, rtol=0)
    return ops, np.array(codes), np.array(slots), sharp[actors], rates[6], turn


def proposals(rng, hit, n):
    """Ordinary proposals conditioned only on touching a member of HOMES."""
    selected = np.empty(n, int)
    remaining = n
    while remaining:
        # Every kind has 60 equally weighted (index,choice) pairs.
        kind = rng.choice(3, size=remaining, p=law.OFFER_WEIGHTS)
        k = 60 * kind + rng.integers(60, size=remaining)
        use = k[hit[k]]
        selected[n - remaining : n - remaining + len(use)] = use
        remaining -= len(use)
    return selected


def replay(sim, history, expected, arm):
    """Check a complete short continuation using native compare, including losses."""
    trial = deepcopy(sim)
    seen = np.zeros(25, int)
    one = True
    seen[2] = -1
    for j, (op, yes, pr, hand) in enumerate(history):
        homes = sim.actors(op)
        if j and one and 6 in homes:
            seen[21:] = [h in homes for h in OTHERS]
            one = False
        rec, answers = trial.compare(op, Branch((~yes[: len(homes)]).astype(int)))
        replies = {a["home"]: a["answer"] == "ready" for a in answers[: len(homes)]}
        np.testing.assert_allclose(
            [a["probabilities"][0] for a in answers[: len(homes)]],
            pr[: len(homes)],
            atol=1e-12,
            rtol=0,
        )
        if rec["before"] != rec["after"]:
            assert j == len(history) - 1 and 6 in homes
            seen[0] = next(i for i in homes if i != 6)
            seen[4:14] = -1
            seen[14:17] = 0
            seen[17:21] = -1
            break
        assert abs(abs(np.vdot(hand, trial.hands[6])) - 1) < 1e-12
        if homes == HOMES:
            if j == 0:
                seen[1] = replies[6]
            else:
                assert j == len(history) - 1
                seen[0], seen[2] = MARK, replies[6]
            continue
        assert j > 0
        if 6 in homes:
            seen[17:21] += [h in homes for h in OTHERS]
        seen[3] += int(
            arm == "far"
            and rec["outcome"] == "insufficient_reserve"
            and homes == (6, 16)
        )
        for i, h in enumerate(HOMES):
            if h in homes:
                seen[4 + i] += 1
                seen[9 + i] += replies[h]
        for i, h in enumerate(WITNESSES):
            if h in homes and seen[14 + i] == 0:
                seen[14 + i] = sum(
                    1 << a for a, x in enumerate(WITNESSES) if x in homes
                )
    np.testing.assert_array_equal(seen, expected)


def stream(arm, sign):
    rng = np.random.Generator(
        np.random.Philox([SEED, int(arm == "far"), int(sign < 0)])
    )
    return rng


def panel(arm, sign, trace=None):
    rng = stream(arm, sign)
    sim = opening(arm, sign)
    ops, codes, slots, peers, (p, filt), turn = catalogue(sim, arm)
    hit = (slots < 5).any(axis=1)
    bitmask = (slots[:, [0, 3, 4]] < 5) @ np.array([1, 2, 4])
    hand = np.repeat(sim.hands[[6]], N, axis=0)
    rows = np.zeros((N, 25), int)
    one = np.ones(N, bool)
    rows[:, 2] = -1
    histories = [[] for _ in range(12)]
    active = np.arange(N)
    start = True
    while len(active):
        # The first marker is conditioned on its address only. The
        # choice and all five answers, including refusals, are free.
        k = (
            rng.choice(np.flatnonzero(codes == MARK), size=N)
            if start
            else proposals(rng, hit, len(active))
        )
        positions = slots[k]
        pr = peers[k]
        at = np.flatnonzero(positions[:, 3] < 5)
        who = active[at]
        pr[at, positions[at, 3]] = abs(hand[who]) ** 2 @ p
        yes = rng.random(pr.shape) < pr
        ready = yes[at, positions[at, 3]]
        v = hand[who] * np.array(filt)[(~ready).astype(int)]
        hand[who] = v / np.linalg.norm(v, axis=1)[:, None]
        action = np.where(yes.all(axis=1) | (codes[k] == MARK), codes[k], OTHER)
        if trace is not None:
            trace(ops, active, k, yes, pr, action, rows)
        held = active[action == HOLD]
        hand[held] = hand[held] @ turn.T
        for i in np.flatnonzero(active < len(histories)):
            row = active[i]
            histories[row].append(
                (ops[k[i]], yes[i].copy(), pr[i].copy(), hand[row].copy())
            )
        if start:
            assert np.all(action == MARK)
            rows[:, 1] = yes[:, 3]
            start = False
            continue
        end = action == MARK
        new = at[one[who]]
        rows[active[new], 21:] = positions[new][:, PASSIVE] < 5
        one[who] = False
        loss = action >= 0
        rows[active[end], 2] = yes[end, 3]
        rows[active[loss], 4:14] = -1
        rows[active[loss], 14:17] = 0
        rows[active[loss], 17:21] = -1
        rows[active[end | loss], 0] = action[end | loss]
        interior = ~(end | loss)
        live = at[interior[at]]
        rows[active[live], 17:21] += positions[live][:, PASSIVE] < 5
        rows[active[action == VETO], 3] += 1
        for j in range(5):
            ix = np.flatnonzero(interior & (positions[:, j] < 5))
            targets = active[ix]
            rows[targets, 4 + j] += 1
            rows[targets, 9 + j] += yes[ix, positions[ix, j]]
            if j in (0, 3, 4):
                col = 14 + WITNESSES.index(HOMES[j])
                first = rows[targets, 4 + j] == 1
                rows[targets[first], col] = bitmask[k[ix[first]]]
        active = active[interior]
    for i, history in enumerate(histories):
        replay(sim, history, rows[i], arm)
    assert not one.any()
    assert np.all(rows[:, 17:21] <= rows[:, 4:9][:, PASSIVE])
    assert (rows[:, 3] == 0).all() if arm == "near" else (rows[:, 3] > 0).any()
    assert np.all(rows[:, 9:14] <= rows[:, 4:9])
    assert np.array_equal(rows[:, 0] == MARK, rows[:, 2] >= 0)
    data, counts = np.unique(rows, axis=0, return_counts=True)
    return [
        [arm, sign, CAUSE[row[0]], *row[1:], n]
        for row, n in zip(data.tolist(), counts.tolist(), strict=True)
    ]


def collect_rows():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    keys = {tuple(stream(*pair).bit_generator.state["state"]["key"]) for pair in PANELS}
    assert len(keys) == len(PANELS)
    return [item for arm, s in PANELS for item in panel(arm, s)]


def encode(rows):
    return json.dumps(rows, separators=(",", ":")).encode()


def summarize(rows):
    summaries = []
    for arm, s in PANELS:
        counts = {exit: 0 for exit in CAUSE.values()}
        clean = 0
        for row in rows:
            if row[:2] == [arm, s]:
                counts[row[2]] += row[-1]
                if row[2] == "F" and row[5] == 0:
                    clean += row[-1]
        assert sum(counts.values()) == N
        summaries.append(dict(arm=arm, sign=s, N=N, exits=counts, clean=clean))
    return dict(
        seed=SEED,
        generator="Philox",
        columns=COLUMNS,
        panels=summaries,
        sha256=sha256(encode(rows)).hexdigest(),
    )


def verify():
    rows = collect_rows()
    assert same(summarize(rows), json.loads(OUT.read_text()))
    return rows


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        result = summarize(collect_rows())
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    elif sys.argv[1:]:
        raise SystemExit("Use --write to regenerate.")
    else:
        result = summarize(verify())
    print(result["panels"], result["sha256"])
