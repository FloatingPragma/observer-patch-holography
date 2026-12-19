"""Read the two sealed copies, then select by past transfers and fixed ballot alone."""

from collections import Counter
import json
from pathlib import Path
import sys

import numpy as np

from .. import law, run
from ..blind_release.packet import chart, digest, one_home, settle
from ..first_move.settings import appointments

HERE = Path(__file__).parent
VIEW = HERE / "view"
PLAN = "ca61e2844372cfb3c5e1fbc9e8768f2744dbc131bdaceecaf6772b417eca74ca"
ODD = (12, 28, 52, 68)


def isolated(loads, peers, order):
    roots = np.flatnonzero(loads != 1).tolist()
    busy = set(roots)
    tags = [0] * len(loads)
    for i, h in enumerate(roots):
        for j, p in enumerate(peers[h]):
            tags[p] |= 1 << (3 * i + j)
    for a, b in order:
        if a not in busy and b not in busy:
            tags[a] = tags[b] = tags[a] | tags[b]
    return [
        h
        for i, h in enumerate(roots)
        if tags[h] == 0
        and all(tags[p] == 1 << (3 * i + j) for j, p in enumerate(peers[h]))
    ]


def select(words, ballot, moving):
    """The caller passes no meter, hand sign, or future appointment to the screen."""
    edges, faces, near, _, _ = chart()
    peers = near.tolist()
    pairs = appointments(
        dict(
            faces=faces,
            neighbors=settle.reader.sphere.adjacency(faces.tolist()),
            ballots=ballot.tolist(),
        )
    )[1]
    count = Counter()
    rows = []
    at = 0
    for t, w in enumerate(words[:-1], 1):
        mark = (w == 12) | (w == 28) | (w == 52) | (w == 68)
        addr = np.full(w.shape, -1, dtype="i2")
        n = int(mark.sum())
        addr[mark] = moving[at : at + n]
        at += n
        last = w[:, 2] // 3 % 3
        used = set()
        blank = set()
        for b in isolated(last, peers, pairs):
            count["isolated"] += 1
            q = int(last[b]) - 1
            slots = np.flatnonzero(w[b] // 27 != w[b] // 3 % 3)
            if not len(slots):
                continue
            j = int(slots[-1])
            if w[b, j] != (28 if q < 0 else 52) or np.any(w[b, j + 1 :] // 9 % 3 != 1):
                continue
            a = int(addr[b, j])
            (i,) = np.flatnonzero(addr[a] == b)
            if w[a, i] != (12 if q < 0 else 68):
                raise ValueError("inconsistent launch")
            if np.any(w[a, i + 1 :] // 3 % 3 != 1):
                continue
            count["launch"] += 1
            x = min(c for c in peers[b] if c != a)
            y = min(c for c in peers[x] if c != b)
            ctl = int(edges[x, peers[x].index(y)])
            if y == a or last[x] != 1 or last[y] != 1:
                continue
            count["control"] += 1
            if not used.isdisjoint(faces[b]) or ctl in blank:
                continue
            blank.add(ctl)
            used.update(faces[b])
            rows.append((t, a, b, q, ctl))
    if at != len(moving):
        raise ValueError("unused launch addresses")
    return np.array(rows, dtype="<i2"), dict(count)


def compact(head, tape):
    edges, faces, *_ = chart()
    tmax = head["passes"]
    w = (
        settle.reader.sphere._codes(head)
        .reshape(1280, tmax, 3)
        .transpose(1, 0, 2)
        .copy()
    )
    moving = tape["lab"][:-1][np.isin(w[:-1], ODD)].astype("<i2")
    ballot = np.asarray(head["ballots"], dtype="<i2")
    rows, counts = select(w, ballot, moving)
    t, a, b, q, ctl = rows.T
    i = t[:, None]
    ids = edges[b]
    # Keep the actual sender and receiver appointments, competing meters
    # in permanent edge order, and only the two relevant loop channels.
    data = dict(
        words=w,
        moving=moving,
        ballot=ballot,
        rows=rows,
        sender=tape["lab"][t, a].astype("<i2"),
        before=tape["lab"][t - 1, b].astype("<i2"),
        after=tape["lab"][t, b].astype("<i2"),
        opened=(tape["lo"][i - 1, ids] + tape["hi"][i - 1, ids]) / 2,
        close=tape["close"][i - 1, ids],
        loop=tape["rate"][i - 1, faces[b]][:, :, [1, 3]],
        lo=tape["lo"][i, ids],
        hi=tape["hi"][i, ids],
        control=np.c_[
            tape["close"][t - 1, ctl], (tape["lo"][t, ctl] + tape["hi"][t, ctl]) / 2
        ],
    )
    return data, counts


def export(root, key, dest):
    pin = one_home.PINS[key] / "manifest.json"
    ref = json.loads(pin.read_bytes())["cases"][key]
    directory = root / key
    if ref["files"] != {name: digest(directory / name) for name in run.booking.FILES}:
        raise ValueError("archive digest")
    log = json.loads((directory / "home.json").read_bytes())
    with np.load(directory / "pass.npz") as x, np.load(directory / "versions.npz") as y:
        tape, book = dict(x), dict(y)
    law.audit(log, tape, book)
    print(key, "audited", flush=True)
    for i, h in enumerate([0, 1279]):
        head, seen, _, seal = law.deliver(log, tape, book, h)
        if seal != ref["seals"][i] or seal["receiver"] != h or "seed" in head:
            raise ValueError("receipt changed")
        if not i:
            data, counts = compact(head, seen)
        else:
            copy, other = compact(head, seen)
            if counts != other:
                raise ValueError("screen")
            for name, values in data.items():
                np.testing.assert_array_equal(values, copy[name], strict=True)
        del head, seen
        print(key, h, len(data["rows"]), flush=True)
    path = dest / (key + ".npz")
    np.savez_compressed(path, **data)
    return dict(
        source=digest(pin), file=digest(path), stages=counts, kept=len(data["rows"])
    )


def load(root=VIEW):
    meta = json.loads((root / "hashes.json").read_bytes())
    if (
        digest(HERE / "PLAN.md") != PLAN
        or meta["plan"] != PLAN
        or list(meta["cases"]) != list(one_home.PINS)
    ):
        raise ValueError("design")
    for key, folder in one_home.PINS.items():
        file = root / (key + ".npz")
        case = meta["cases"][key]
        if (
            digest(file) != case["file"]
            or digest(folder / "manifest.json") != case["source"]
        ):
            raise ValueError("packet")
        with np.load(file) as z:
            data = dict(z)
        if len(data["rows"]) != case["kept"]:
            raise ValueError("missing rows")
        yield key, data


if __name__ == "__main__":
    confirm, clock, dest = map(Path, sys.argv[1:])
    if digest(HERE / "PLAN.md") != PLAN:
        raise ValueError("wrong plan")
    dest.mkdir(exist_ok=True)
    if any(dest.iterdir()):
        raise FileExistsError(dest)
    table = {
        k: export(r, k, dest)
        for k, r in zip(
            one_home.PINS, (HERE.parent / "phase", confirm, clock), strict=True
        )
    }
    (dest / "hashes.json").write_text(
        json.dumps(dict(plan=PLAN, cases=table), indent=1) + "\n"
    )
