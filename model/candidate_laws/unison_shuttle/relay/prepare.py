"""Find admissible settings using the delivered slots at the release only."""

import json
from pathlib import Path
import numpy as np
from ...unison_weave.transport import face
from .. import records, response

HERE = Path(__file__).parent


def route(info, tape):
    start, _, gains, layout = response.observed(info, tape)
    pairs = layout.pair
    address = {tuple(p): i for i, p in enumerate(pairs.tolist())}

    def edge(a, b):
        return address[min(a, b), max(a, b)]

    rings = [
        [a for a, b in face(info, k)] for k in range(len(pairs) - len(start[0]) + 2)
    ]
    words = records.sphere._codes(info).reshape(len(start[0]), -1, 3).astype(int)
    for t in range(1, len(start)):
        slots = tape["lab"][t].tolist()
        for k, r in enumerate(rings):
            x = start[t, r]
            if (x == 2).sum() != 1 or (x == 0).sum() != 1:
                continue
            if any(
                gains[t, edge(a, b)] or words[a, t, j] // 9 % 3 != 1
                for a in r
                for j, b in enumerate(slots[a])
                if b not in r
            ):
                continue
            outside = {
                (min(a, b), max(a, b)) for a in r for b in slots[a] if b not in r
            }
            both = []
            for direction in (1, -1):
                i = int(np.argmax(x))
                j = int(np.argmin(x))
                arc = [r[i]]
                while i != j:
                    i = (i + direction) % len(r)
                    arc.append(r[i])
                target = {edge(a, b): int(a > b) * 2 - 1 for a, b in zip(arc, arc[1:])}
                # Fix the desired signed change of each ring load in each
                # contact. Both ends must be legal rounded halves.
                old = {}
                for a in r:
                    y = int(start[t, a])
                    for b in slots[a]:
                        e = edge(a, b)
                        old[a, b] = y
                        y += target.get(e, 0) * (1 if a < b else -1)
                    assert y == 1
                swaps, even = [], []
                for a, b in sorted(
                    outside | {(min(a, b), max(a, b)) for a, b in face(info, k)}
                ):
                    e = edge(a, b)
                    u, v = old.get((a, b), 1), old.get((b, a), 1)
                    f = target.get(e, 0)
                    if (
                        min(u, v, u + f, v - f) < 0
                        or max(u, v, u + f, v - f) > 2
                        or abs(u - v + 2 * f) > 1
                    ):
                        break
                    if (u + v) % 2:
                        if (tape["lo"][t, e] > tape["hi"][t, e]) != (u + f > v - f):
                            swaps.append(e)
                    else:
                        even.append(e)
                else:
                    both.append(dict(path=arc, swaps=sorted(swaps), control=min(even)))
            if len(both) == 2:
                return dict(write=t + 1, corner=k, ring=r, paths=both)
    return None


def settings():
    result = {}
    root = records.ROOT
    for name, pin in json.loads((root / "manifest.json").read_bytes())["cases"].items():
        if name.startswith("shuttle/") and name.endswith("/quiet"):
            info, tape, _, _ = records.receive(root, name, pin)
            result[name.split("/")[1]] = route(info, tape)
    return result


if __name__ == "__main__":
    result = settings()
    (HERE / "settings.json").write_text(json.dumps(result, indent=1) + "\n")
    print(result)
