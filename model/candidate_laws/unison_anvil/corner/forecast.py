"""Forecast a landing before reading the impact, taps or the two powers."""

from ..interference.balance import hit, launch, reweigh
from ..weigh import paired, agree, obs
from ...unison_tally.meters import require
from . import fit
from .reader import U


def predict(bends, dots, eps):
    """Only the opening error and the public local port comparisons enter."""
    require(len(bends) in (2, 3), "two or three bends")
    first = dots[fit.cell(*bends[:2])]
    if len(bends) == 2:
        learned = fit.two(first, eps)
    else:
        second = dots[fit.cell(*bends[1:])]
        learned = fit.three(first, second, eps)
    return learned, fit.by_label(bends, eps)


def flight(first, entry, launch_readings, drive, pilot, turns):
    """Predict both impacts using only two earlier phases and guide readings."""
    timing = paired(first, 1, *entry)
    if timing is None or timing[-1] is None:
        return "clock"
    q, _, _, _, m = timing
    T, d, G, H = (obs(v / U) for v in launch_readings)
    init = launch(T, d, G, H, q, m)
    if init is None:
        return "launch"
    f = q * obs(drive / U)
    far, back = hit(*init, 1 - d, f), hit(*init, d, -f)
    if far is None or back is None:
        return "impact"
    require(abs(pilot) == U, "ordinary pilot")
    dest = [None if t is None else bool((pilot == U) != t) for t in turns]
    return q, m, (back, far), dest


def landing(p, visits, forecasts, arm, counts):
    (t, b), _, (s, j) = visits
    k = p.meet[s, j][1]
    h = p.near[j][k]
    l = p.near[h].index(j)
    if s + 1 >= len(p.data):
        counts["no_next"] += 1
        return
    if any(p.contact[s, home, :, 10].sum() != U for home in (j, h)):
        counts["crowded"] += 1
        return
    if p.data[s + 1, j, 84 + 2 * k] != 0:
        counts["controlled"] += 1
        return

    turns = [fit.reversal(v) for v in forecasts] + [False]
    answer = flight(
        p.data[t - 1 : t + 1, b],
        p.meet[t, b],
        p.contact[s, j, k, [1, 2, 14, 15]],
        p.contact[s + 1, j, k, 14],
        p.contact[s + 1, j, k, 25],
        turns,
    )
    if isinstance(answer, str):
        counts["no_" + answer] += 1
        return
    q, m, alternatives, dest = answer
    counts["eligible"] += 1
    chosen = dest[0] if arm == "native" else dest[2]
    result = dict(
        q=q,
        phase=m.values(),
        directions=dest,
        chosen=chosen,
        forecasts=[[v.values() for v in hit] for hit in alternatives],
    )
    if chosen is not None:
        counts["issued"] += 1
    else:
        counts["direction_tie"] += 1

    # Only the score from here on reads the withheld fields at either end.
    left, right = p.marks[s + 1, j, k], p.marks[s + 1, h, l]
    if (left, right) not in ((U, 0), (0, U)):
        counts["ambiguous_mark"] += 1
        return result
    actual = bool(right == U)
    home, port = (h, l) if actual else (j, k)
    result.update(far=actual, arrival=p.address((s + 1, home)))
    counts["far" if actual else "back"] += 1
    for name, pred in zip(("learned", "label", "ordinary"), dest, strict=True):
        if pred is not None:
            counts[name + ("_right" if pred == actual else "_wrong")] += 1
    for name, index in (("vs_label", 1), ("vs_ordinary", 2)):
        if None not in (dest[0], dest[index]) and dest[0] != dest[index]:
            counts[name + ("_won" if dest[0] == actual else "_lost")] += 1
    if chosen is not None:
        counts["landing" if chosen == actual else "miss"] += 1

    # Test mechanics at the observed end even when an orientation model failed.
    # Joint credit requires a correct earlier choice of end.
    edge = p.contact[s + 1, home, port]
    if edge[0] != U:
        counts["mixed"] += 1
        return result
    pressure, power, dt = alternatives[actual]
    P, F = (obs(v / U) for v in p.meter[s + 1, home, port, :2])
    elapsed = obs(edge[1] / U)
    result.update(observed=[v.values() for v in (P, F, elapsed)])
    good = all(
        agree(a, b) for a, b in zip((pressure, power, dt), (P, F, elapsed), strict=True)
    )
    counts["impact" if good else "bad_impact"] += 1
    if good and chosen == actual:
        counts["joint"] += 1
    w = reweigh(
        obs(abs(p.contact[s, home, port, 16]) / U),
        P,
        obs(edge[14] / U),
        obs(edge[15] / U),
    )
    if w is None:
        counts["weight_tie"] += 1
        return result
    result.update(weight=w.values())
    counts["weight" if agree(m, w) else "bad_weight"] += 1
    if good and chosen == actual and agree(m, w):
        counts["complete"] += 1
        if all(p.prior(v) for v in visits):
            counts["complete_prior"] += 1
    return result
