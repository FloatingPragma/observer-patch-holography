"""Infer opposed contributions from their sum and withheld electrical transfers."""

import sys
import json
from hashlib import sha256
import numpy as np
from pathlib import Path
from .law import require, LAW, settings, WIDTH, PANELS, ARMS
from .radial import radial, budget
from .electric import meter, single_work
from .reunion import reunions
from ..unison_opposed.wave import E, Z, align
from ..unison_return_field.replay import delivered


def offers(near, rev, gain, awake, present, held):
    eligible = awake[:, None] & (~present[near]) & (gain > 500000)
    if held:
        eligible[:] = False
    score = np.where(eligible, gain, 0)
    out = np.zeros_like(score, dtype=bool)
    # Forecast both links from their electric bids. Compute competing
    # extremes at both ends separately without running the field rule.
    left = score.max(1)
    right = score[near, rev].max(1)
    for i, k in zip(*np.where(eligible), strict=True):
        j = near[i, k]
        if (
            score[i, k] == left[i] == right[j]
            and np.sum(score[i] == left[i]) == 1
            and np.sum(score[near[j], rev[j]] == right[j]) == 1
        ):
            out[i, k] = True
    return out, int(len(set(np.where(eligible)[0]))), int(eligible.sum())


def record(
    q, phase, z, rho, currents, gain, final, start, near, rev, dist, period, held
):
    m = len(near)
    c = np.flatnonzero(start)
    current = c.copy()
    initial = start[c]
    require(np.all(abs(initial) == 1), "unit start")
    age = np.zeros(len(c), int)
    steps = np.zeros(len(c), int)
    product = initial + 0.0j
    theta = np.pi / 6 if period == 3 else 0.0
    alpha = np.pi / 2 - theta
    seen = [{i} for i in c]
    loops = np.zeros(len(c), int)
    recovered, open_spokes, change, gradient = currents
    cost = budget(change, gradient, gain, final, near)
    held_moves = compete = alternatives = 0
    worst = 0.0
    minimum = []
    full_checks = 0
    prefixes = 0
    remote = 0
    max_range = 0
    directed = 0
    sensors = 0
    interactions = 0
    projected = 0
    for t in range(len(q)):
        # No kick, power or field amplitude at this contact enters the bid.
        present = np.zeros(m, bool)
        present[current] = True
        awake = np.zeros(m, bool)
        awake[current[age % period == 0]] = True
        require(np.array_equal(open_spokes[t], present & (~awake)), "observed clock")
        act, attempt, wanted = offers(near, rev, gain[t], awake, present, held)
        # Identify transfers from the total electric current, without the bid.
        move = change[t] < 0
        require(np.array_equal(act, move), "predicted decision")
        require(
            np.all(move.sum(1) <= 1) and np.all(move[near, rev].sum(1) <= 1), "matching"
        )
        require(not np.any(move[~awake]), "inactive")
        keys = move[current].any(1)
        home = current[keys]
        port = move[home].argmax(1)
        dest = near[home, port]
        require(not np.any(present[dest]), "occupied")
        if len(dest) > 0:
            offer = gain[t, home, port] * 1.0e-6
            post = final[t, home, port]
            minimum.extend(
                0.5 * (offer**2 - post**2) - E * (abs(offer) + abs(post) + E)
            )
        product[keys] *= z[t, dest, rev[home, port]]
        age[~keys] += 1
        steps[keys] += 1
        current[keys] = dest
        require(
            len(set(current)) == len(c) and np.all(age + steps == t + 1), "continuity"
        )
        for idx in np.flatnonzero(keys):
            loops[idx] += int(current[idx] in seen[idx])
            seen[idx].add(current[idx])
        # Predict aggregate measurements by the resolved route on the coherent opening.
        w = np.zeros(m, complex)
        d = np.zeros(m, complex)
        limit = np.zeros(m)
        w[current] = product * (-1.0j) ** age * np.cos(alpha * age)
        d[current] = product * (-1.0j) ** (age - 1) * np.sin(alpha * age)
        limit[current] = np.expm1(steps * np.log1p(Z)) + 1.0e-10
        local = np.zeros(m)
        local[current] = np.cos(alpha * age) ** 2
        outgoing = np.zeros(m)
        outgoing[current] = np.sin(alpha * age) ** 2
        expected = local + outgoing[near].mean(1)
        require(np.max(abs(expected - q[t])) <= E + 1.0e-10, "aggregate power")

        def observe(w, d):
            return w + (d[near] * rho[t]).mean(1)

        value = observe(w, d)
        tol = Z + limit + ((1 + Z) * limit[near] + Z).mean(1) + 1.0e-10
        error = abs(value - phase[t])
        require(np.max(error / tol) <= 1.0, "aggregate phase")
        worst = max(worst, float(np.max(error / tol)))
        extra = np.ones(m, complex)
        extra[current] = np.exp(-1.0j * theta * steps)
        alt = abs(observe(w * extra, d * extra) - phase[t]) > tol
        alternatives += int(alt.sum())
        overlap = ((local > E).astype(int) + (outgoing[near] > E).sum(1)) >= 2
        interactions += int(overlap.sum())
        projected += int((alt & overlap).sum())
        if len(current):
            max_range = max(max_range, int(dist[c, current].max()))
        held_moves += len(home)
        compete += attempt - len(home)
        directed += wanted
        full_checks += int(awake.sum())
        sensors += int((expected > E).sum())
        remote += int(((expected > E) & (dist[0] >= 2)).sum())
        prefixes += len(c)
    require(recovered["returns"] == int((age // period).sum()), "pulse count")
    require(recovered["moved"] == held_moves, "motion count")
    if recovered["returns"]:
        require(recovered["lengths"] == [period], "period")
    if "intersection" in recovered:
        a, b = recovered["intersection"]
        require(a <= np.sin(alpha) ** 2 / 3 <= b, "spoke power")
    return dict(
        observed=recovered,
        radial=cost,
        pulses=len(c),
        hops=held_moves,
        opportunities=full_checks,
        rejected=compete,
        offers=directed,
        reached=int((steps > 0).sum()),
        mixed=int(((age >= period) & (steps > 0)).sum()),
        most=int(steps.max(initial=0)),
        cycles=int((age // period).sum()),
        worst=worst,
        stationary=int((steps == 0).sum()),
        loops=int(loops.sum()),
        furthest=max_range,
        signatures=sensors,
        remote=remote,
        wrong=alternatives,
        shared=interactions,
        shared_wrong=projected,
        prefixes=prefixes,
        minimum=float(min(minimum)) if minimum else None,
        full_duration=[int(len(q)), int(age.sum()), int(steps.sum())],
    )


def read(info, tape, name, arm):
    lab = tape["lab"]
    rows, m, _ = lab.shape
    require(name in ("spindle", "loom"), "hand")
    require(arm in ARMS, "launch")
    out = dict(rows=rows)
    if rows < 4:
        return out, {}
    near, rev, where, dist = align(info, lab, WIDTH)
    if dist is None:
        return out, {}
    where = np.vstack([(lab[:, :, -WIDTH] == 0).argmax(0), where])
    panel = lab[where, np.arange(m), -25:]
    gain = panel[:, :, :3]
    q = panel[:, :, 3] * 1.0e-6
    w = (panel[:, :, 4] + 1.0j * panel[:, :, 5]) * 1.0e-6
    z = (panel[:, :, 6:9] + 1.0j * panel[:, :, 9:12]) * 1.0e-6
    kick = panel[:, :, 12:15] * 1.0e-6
    final = panel[:, :, 15:18] * 1.0e-6
    opening = panel[0, :, 18] * 1.0e-6
    require(
        not np.any(panel[1:, :, 18]) and np.all(np.isin(opening, [-1.0, 0.0, 1.0])),
        "initial reading",
    )
    expected = (
        (np.arange(m) == 0)
        if arm == "single"
        else np.asarray(info["initial_loads"], int) - 1
    )
    require(np.array_equal(opening, expected), "launch mismatch")
    rho = (panel[:, :, 19:22] + 1.0j * panel[:, :, 22:25]) * 1.0e-6
    require(np.max(abs(final - gain * 1.0e-6 - kick)) <= 3 * E, "central")
    require(
        np.all(gain == -gain[:, near, rev]) and np.all(kick == -kick[:, near, rev]),
        "receipt",
    )
    require(
        np.max(abs(abs(z) - 1)) <= Z and np.all(z == z[:, near, rev].conj()),
        "reciprocity",
    )
    require(
        np.max(abs(abs(rho) - 1)) <= Z and np.all(rho == rho[:, near, rev].conj()),
        "next",
    )
    require(np.array_equal(z[1:], rho[:-1]), "transport")
    require(
        np.max(abs(q - np.vstack([opening**2, q[:-1]]) - kick.sum(2))) <= 5 * E,
        "charge",
    )
    if np.all(opening):
        return dict(rows=rows, reason="no vacant reference"), {}
    currents = radial(opening, kick, near, rev)
    _, active, change, _ = currents
    out["reunion"] = reunions(
        lab, WIDTH, where, opening, change, active, q, w, z, near, rev, dist
    )
    period = 3 if name == "spindle" else 2
    result = record(
        q,
        w,
        z,
        rho,
        currents,
        gain,
        final,
        opening,
        near,
        rev,
        dist,
        period,
        arm == "held",
    )
    out.update(result)
    out["meter"], load = meter(info, tape, near, where, q, change, opening)
    if arm == "single":
        out["work"] = single_work(q, period, gain, final, load, opening)
        require(out["work"]["tested"] == out["cycles"], "complete cycles")
    return out, {}


def main(root, panels):
    pins = json.loads(Path(__file__).with_name("manifests.json").read_bytes())
    for panel in panels:
        folder = root / panel
        data = {}
        for name in ("spindle", "loom"):
            receipt = sha256((folder / name / "manifest.json").read_bytes()).hexdigest()
            print(
                panel,
                name,
                receipt,
                "original" if receipt == pins[panel][name] else "different replay",
                flush=True,
            )
        for name, key, spec, a, _ in delivered(folder, LAW, settings(panel), read):
            data[name + key] = a
            print(name, key, a, flush=True)
        (folder / "observations.json").write_text(
            json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2:] or PANELS)
