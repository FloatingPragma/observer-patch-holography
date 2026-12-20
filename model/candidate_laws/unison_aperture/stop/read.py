"""Independent readings before, during and after a turn that the controller holds."""

from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np
from ...unison_tally.meters import require
from ...unison_opposed.wave import E, Z
from ...unison_return_field.replay import delivered
from ..inverse import Band, obs, decode, charge_and_clock
from ..read import records, tracks
from .law import LAW, WIDTH, settings, PANELS


def agree(a, b):
    return a.l <= b.h and b.l <= a.h


def electric(G, H, initial, held):
    """Omit the finer timer, transferred share, power and all clock readings."""
    g = (G + H) / 2
    if g.h < 0:
        g = -g
    work = (H * H - G * G) / 2
    if g.l <= 0 or work.l <= 0:
        return
    p = np.array([obs(x) for x in initial])
    r = np.array([obs(x) for x in held])
    residual = r @ r
    drop = p @ p - residual
    t = drop.root() / g
    length = (drop - work * work).root() / g
    B = (drop - work * work) / (2 * work)
    if B.l <= 0:
        return
    weight = (B * B - residual).root()
    # Ratio to a subsequent whole span with the same transverse components.
    # The rationalized form avoids cancellation when little work is done.
    ratio = 1 - (work / g) * (work / g) / (t + length)
    return t, weight, ratio


def angle(a, b):
    z = complex(b[12], b[13]) * complex(a[12], -a[13])
    require(abs(abs(z) - 1) <= 3 * Z, "isolated phase")
    return obs(-np.angle(z), 6 * Z)


def single(event, sign):
    """Use a service in flight and its earlier analyzer outputs. No powers or clock."""
    if event is None:
        return
    R, _, legs, before, _ = event
    # Pz - v U = -I(1-v²)/2 with the earlier Pz projected by
    # the measured turn. Use the first piece only.
    v, I, _ = legs[0][0]
    require(legs[0][1] == sign, "tracked charge")
    P = R @ np.array([obs(z) for z in before[[6, 7, 16]]])
    if v.admits(0):
        return
    U = (P[2] + I * (1 - v * v) / 2) / v
    mass = (U * U - P @ P).root()
    if mass.l > 0 and mass.width() <= 0.02:
        return mass


def flight(sequence, sign):
    """With a longer unambiguous history the analyzers can also be withheld."""
    if len(sequence) < 3:
        return
    estimate = decode(sequence)
    if estimate is None:
        return
    report = charge_and_clock(estimate, sequence)
    if report:
        mu, valid, _, _ = report
        require(valid and sequence[0][2][0][1] == sign, "flight")
        return mu


def sample(d):
    return d.values() if d is not None else None


def elapsed(key, links, events, marks, q, hold, rate, reverse=False):
    """Whole spans in units of this same charge's measured stationary advance."""
    route = []
    while key in links:
        step = links[key] if reverse else key
        route.append(step)
        key = links[key]
    if not route:
        return
    if reverse:
        route.reverse()
    guide, predicted, measured = Band(0), Band(0), Band(0)
    tied = 0
    readings = []
    for step in route:
        s, (i, j) = step
        _, _, legs, before, after = events[step]
        L = Band(0)
        for _, sign, length, _, _ in legs:
            require(sign == q, "track polarity")
            L += length
        # A reversal of the orientation changes only the sign of Pz.
        # B is unchanged between the outgoing turn and the end of the span.
        u, z = obs(after[11]), obs(after[16])
        B = ((u - z) * (u + z)).root()
        require(B.l > 0, "balanced energy")
        forecast = L * hold / B
        clock = angle(before, after) / rate
        require(agree(forecast, clock), "moving time")
        tied += int(agree(L, clock))
        guide += L
        predicted += forecast
        measured += clock
        readings.append([int(i), int(j), int(marks[s - 1, i])])
    return dict(
        starts=readings,
        count=len(route),
        guide_ties=tied,
        guide=guide.values(),
        predicted=predicted.values(),
        measured=measured.values(),
    )


def read(info, tape, name, arm):
    out, data = records(info, tape, WIDTH)
    if data is None:
        return out, {}
    edges, hits, near, marks, unit, c, _, rev, extra = data
    rows, n = hits.shape[:2]
    actions = extra.reshape(rows, n, 3, 2)
    require(np.array_equal(actions, actions[:, near, rev]), "both")
    tag, timer = actions.transpose(3, 0, 1, 2)
    require(np.isin(tag, [0, 1, 2, 3]).all(), "control")
    require(np.all(timer[tag != 2] == 0), "idle timer")
    require(np.all((0 <= timer) & (timer <= 1)), "duration")
    require(not tag[:2].any(), "opening")
    require(np.all(tag[:-1][tag[1:] == 3] == 2), "latch")
    book, events = tracks(edges, hits, near, marks, unit, c)
    inverse = {v: k for k, v in book.items()}
    require(len(inverse) == len(book), "unique")
    summaries = []
    for s, i, k in np.argwhere(
        (actions[:, :, :, 0] > 0) & (near > np.arange(n)[:, None])
    ):
        op = actions[s, i, k, 0]
        if op == 3:
            continue
        c["attempt"] += 1
        if op != 2:
            continue
        c["stop"] += 1
        j = near[i, k]
        if s + 1 >= rows or actions[s + 1, i, k, 0] != 3:
            continue
        c["whole"] += 1
        before = edges[s - 1, i, k]
        a = edges[s, i, k]
        after = edges[s + 1, i, k]
        if a[10] != 1 or after[10] != 1 or a[0] != 2 or after[0] != 1:
            continue
        require(before[10] == 1 and a[1] == after[1] == 1, "one occupant")
        require(abs(a[8] - before[8] - a[2]) <= 3 * E, "brake share")
        require(marks[s, i] - marks[s - 1, i] == unit[i], "capture")
        require(marks[s + 1, i] - marks[s, i] == unit[i], "hold")
        require(a[8] == after[8] and a[11] == after[11] and after[2] == 0, "no travel")
        require(
            a[16] == after[16] == 0 and max(abs(after[[14, 15]] - after[14])) == 0,
            "rest",
        )
        c["clean"] += 1
        if abs(a[2]) < 0.0001:
            continue
        require(abs(a[14] - a[15]) > 2 * E, "sign")
        q = int(np.sign(a[2] * (a[14] - a[15])))
        require(abs(q) == 1 and abs(a[14] - a[15] - q * a[2]) <= 3 * E, "charge")
        c["negative" if q < 0 else "positive"] += 1
        signed = 1 if a[2] > 0 else -1
        x = obs(signed * a[2])
        t = obs(actions[s, i, k, 1])
        G = obs(a[14])
        H = obs(a[15])
        g = (G + H) * (-q * signed) / 2
        require(g.l > 0, "braking")
        B = g * (t * t - x * x) / (2 * x)
        if B.l <= 0 or B.width() > 0.02:
            continue
        c["inertial"] += 1
        c["minus" if q < 0 else "plus"] += 1
        work = (H * H - G * G) / 2
        credit = obs(before[11]) - work
        hold = obs(after[11])
        direct = 2 * angle(a, after)
        require(agree(B, hold) and agree(credit, hold), "paid")
        require(agree(obs(before[11]), B + work), "incoming")
        c["paid"] += int(work.l > 0)
        c["moving"] += int(not agree(direct, hold))
        c["aligned"] += int(max(abs(after[[6, 7, 16]])) <= 2.0e-6)
        c["direct"] += int(
            agree(direct, B) and agree(direct, credit) and agree(direct, hold)
        )
        mixed = (B * direct).root()
        weight = prediction = observed = None
        other = electric(G, H, before[[6, 7, 16]], after[[6, 7, 16]])
        if other is not None:
            duration, weight, prediction = other
            require(agree(duration, t), "stopping time")
            observed = 2 * angle(before, a) / direct
            require(agree(prediction, observed), "elapsed ratio")
            c["ratio"] += 1
            c["unequal"] += int(not observed.admits(1))
            c["slower"] += int(prediction.h < 1 and observed.h < 1)
            c["untimed"] += int(weight.l > 0 and weight.width() <= 0.02)
        old = []
        key = (s, (i, j))
        for _ in range(4):
            if key not in inverse:
                break
            key = inverse[key]
            old.insert(0, events[key])
            if len(old) == 3 and any(len(v[2]) == 2 for v in old):
                break
        if len(old) == 4 and len(old[0][2]) == 2:
            old = old[:3]
        earlier = flight(old, q)
        key = (s + 2, (i, j))
        fresh = []
        while key in book and len(fresh) < 4:
            fresh.append(events[key])
            key = book[key]
            if len(fresh) == 3 and any(len(v[2]) == 2 for v in fresh):
                break
        if fresh:
            c["left"] += 1
        later = None if len(fresh) == 4 and len(fresh[-1][2]) == 2 else flight(fresh, q)
        if earlier is not None:
            c["prior"] += 1
            c["prior_direct"] += int(agree(direct, earlier) and agree(earlier, B))
        if later is not None:
            c["later"] += 1
            c["twice"] += int(earlier is not None)
        arriving = single(events.get(inverse.get((s, (i, j)))), q)
        leaving = single(events.get((s + 2, (i, j))), q)
        c["arrival"] += int(arriving is not None)
        c["departure"] += int(leaving is not None)
        c["both"] += int(arriving is not None and leaving is not None)
        extra_checks = [
            d for d in (earlier, later, arriving, leaving, weight) if d is not None
        ]
        require(all(agree(d, mixed) for d in extra_checks), "flight and clock")
        require(
            max([mixed.l] + [d.l for d in extra_checks])
            <= min([mixed.h] + [d.h for d in extra_checks]),
            "one weight",
        )
        incoming = outgoing = None
        if arm == "aligned":
            require(all(agree(d, direct) and agree(d, B) for d in extra_checks), "rest")
            incoming = elapsed(
                (s, (i, j)), inverse, events, marks, q, hold, direct / 2, True
            )
            outgoing = elapsed(
                (s + 2, (i, j)), book, events, marks, q, hold, direct / 2
            )
            for record in (incoming, outgoing):
                if record:
                    c["timed"] += record["count"]
                    c["guide_ties"] += record["guide_ties"]
        summaries.append(
            dict(
                contact=[int(i), int(j)],
                q=q,
                marks=[int(marks[v, i]) for v in (s - 1, s, s + 1)],
                work=work.values(),
                energy=hold.values(),
                angle=direct.values(),
                brake=B.values(),
                mixed=mixed.values(),
                incoming=incoming,
                outgoing=outgoing,
                untimed=sample(weight),
                predicted_ratio=sample(prediction),
                observed_ratio=sample(observed),
                earlier=sample(earlier),
                later=sample(later),
                arriving=sample(arriving),
                leaving=sample(leaving),
                pressure=g.values(),
                travel=x.values(),
                time=t.values(),
                before=float(before[11]),
                upper_response=float(max(abs(after[[6, 7, 16]])) + E),
            )
        )
    out.update(counts=dict(c), samples=summaries)
    return out, {}


if __name__ == "__main__":
    root = Path(sys.argv[1])
    pins = json.loads(Path(__file__).with_name("manifests.json").read_bytes())
    for panel in sys.argv[2:] or PANELS:
        for name in ("spindle", "loom"):
            fingerprint = sha256(
                (root / panel / name / "manifest.json").read_bytes()
            ).hexdigest()
            print(
                panel,
                name,
                fingerprint,
                "original" if fingerprint == pins[panel][name] else "different replay",
                flush=True,
            )
        data = {}
        for name, key, spec, a, b in delivered(
            root / panel, LAW, settings(panel), read
        ):
            print(name, key, a.get("counts"), flush=True)
            data[name + key] = a
        (root / panel / "balance.json").write_text(
            json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
