"""Reconstruct the two carrier paths from delivered contact words and slots only."""

from ...unison_loom import reader
from ...unison_reply import front


def ledger(i, t, side):
    """Use verified L0 records. Delta is the phase prediction in radians for q=+1.

    After the first write require just one vacancy and one double, up to their
    meeting. Other matched defects may cancel on the first write. The carrier
    labels are the initial homes of the two hands that survive to that meeting.
    """
    if i["level"] != 0:
        raise ValueError("need L0")
    words = front._words(i)
    total = len(words)
    if not total or len(t["lab"]) != total:
        raise ValueError("incomplete")
    index = {tuple(ab): e for e, ab in enumerate(reader.layout(i).pair)}
    inside = [int(a in side) for a in range(20)]
    load = list(i["initial_loads"])
    owner = list(range(20))
    moment = [0] * 20
    residence = [0] * 20
    current = 0
    excess = 0
    collision = None
    survivors = None
    for k, (lab, row) in enumerate(zip(t["lab"], words, strict=True), 1):
        slots = [0] * 20
        changed = set()
        for a, b in front._contacts(lab):
            word = int(row[a, slots[a]])
            other = int(row[b, slots[b]])
            slots[a] += 1
            slots[b] += 1
            x, y, u, v = word // 27, word // 9 % 3, word // 3 % 3, word % 3
            if (
                (x, y) != (load[a], load[b])
                or other != 27 * y + 9 * x + 3 * v + u
                or x + y != u + v
                or abs(u - v) > 1
            ):
                raise ValueError("broken contact")
            gain = u - x
            if not gain:
                continue
            changed.update((a, b))
            step = (k - 1) * (inside[a] - inside[b])
            moment[owner[a]] += step
            moment[owner[b]] -= step
            current += gain * step
            if abs(x - y) == 2 and k == total:
                if collision is not None:
                    raise ValueError("more than one final meeting")
                d, v_home = (a, b) if x == 2 else (b, a)
                collision = (index[a, b], gain * step, d, v_home)
            owner[a], owner[b] = owner[b], owner[a]
            load[a], load[b] = u, v
        if slots != [3] * 20:
            raise ValueError("missing slots")
        if k < total:
            if load.count(2) != 1 or load.count(0) != 1:
                raise ValueError("expected a single pair after the opening")
            d, v_home = load.index(2), load.index(0)
            positions = (owner[d], owner[v_home])
            if survivors is None:
                survivors = positions
            if survivors != positions:
                raise ValueError("carrier was lost")
            for home in (d, v_home):
                residence[owner[home]] += inside[home]
            excess += sum(h * (n - 1) for h, n in zip(inside, load, strict=True))

    if collision is None or load != [1] * 20:
        raise ValueError("no final collision")
    edge, correction, d, v_home = collision
    if survivors is not None and survivors != (owner[v_home], owner[d]):
        raise ValueError("wrong carriers at collision")

    def result(detector, opening):
        start = owner[detector]
        if i["initial_loads"][start] != opening or detector not in changed:
            raise ValueError("wrong carrier or no final read")
        m = moment[start]
        if m != residence[start] - (total - 1) * inside[detector]:
            raise ValueError("contact and residence disagree")
        return dict(origin=start, detector=int(detector), M=m, delta=-5 * m / 18)

    double, vacancy = result(v_home, 2), result(d, 0)
    if current != -excess or current != vacancy["M"] - double["M"] - correction:
        raise ValueError("weighted current mismatch")
    return dict(
        D=double, V=vacancy, J=current, C=correction, collision=edge, write=total
    )
