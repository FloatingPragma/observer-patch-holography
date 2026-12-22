"""Trace original Relay hands through the first read or the last active write."""

import json
from collections import Counter


from ....unison_reply import front, packet
from ...elapsed import circle_runs, ordinary_runs, runs
from ...elapsed.alternatives import data, FORECAST


def route(words, visits, home, initial):
    """Follow a single preparation from contact words. No detector outcomes."""
    start, current = home, initial
    closes, path, collision = [], [], None
    for k, (table, row) in enumerate(zip(visits, words, strict=True), 1):
        slot = 0
        while slot < 3:
            peer = int(table[home, slot])
            w = int(row[home, slot])
            old, other, new, theirs = w // 27, w // 9 % 3, w // 3 % 3, w % 3
            if old != current:
                raise ValueError("discontinuous load")
            if new != old:
                path.append([k, home, peer])
                if {old, other} == {0, 2}:
                    if collision is not None or new != 1 or theirs != 1:
                        raise ValueError("second neutralization")
                    collision = path[-1]
                elif theirs != old or new != other:
                    raise ValueError("transfer did not exchange loads")
                current = theirs
                slot = list(table[peer]).index(home)
                home = peer
            slot += 1
        closes.append(home)
        if k == 1 and home == start or k == 2 and home != start:
            return None
        if current == 1:
            if k == 1:
                # Having moved to a different home, a single is read now.
                return None
            if not collision or collision[0] != k:
                raise ValueError("missing terminal change")
            break
    return dict(
        start=start,
        load=initial,
        closes=closes,
        crossings=path,
        neutralization=collision,
    )


def returns(info, visits, signs):
    words = front._words(info)
    if len(words) != len(signs):
        raise ValueError("wrong interval")
    if len(words) < 2:
        return
    for start, load in enumerate(info["initial_loads"]):
        r = route(words, visits, start, load)
        if r is None:
            continue
        history = [int(signs[k, end]) for k, end in enumerate(r["closes"])]
        read = r["neutralization"] is not None
        if any(history[:-1]) or abs(history[-1]) != int(read):
            raise ValueError("wrong detector or reset before return")
        when = (
            ("on_return" if len(history) == 2 else "later")
            if read
            else "no_active_read"
        )
        yield dict(**r, read=when, last_sign=history[-1])


def report():
    original = data()
    found, panels, rows = set(), {}, []
    for panel in (runs.first, runs.second, ordinary_runs, circle_runs):
        counts = Counter()
        for key, (i, t, h) in panel.load():
            counts["settlements"] += 1
            counts["active_writes"] += len(h)
            if len(h) < 2:
                counts["short"] += 1
            for r in returns(i, t["lab"], h):
                counts[r["read"]] += 1
                rows.append(dict(key=key, stop=len(h), **r))
                if panel in (runs.first, runs.second) and r["read"] == "on_return":
                    if key in found or r["crossings"] != original[key]["path"]:
                        raise ValueError("route differs from clock comparison")
                    found.add(key)
        panels[panel.BOOK.name] = dict(receipt=packet.digest(panel.BOOK), **counts)
    if found != set(original):
        raise ValueError("missing clock return")
    return dict(forecast=packet.digest(FORECAST), panels=panels, returns=rows)


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
