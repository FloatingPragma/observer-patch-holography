"""Keep the response forecast separate from its realization."""

from collections import Counter
import math
import numpy as np
from numpy.linalg import norm
from scipy.special import ndtr
from ..unison_weave.law import setup
from ..chime import ports, sphere
from .carrier import need, SCALE, SIZE
from .recoil import compare
from .instruments import Reader, forecast, A, R, ph, readaxis, check_apertures, classify


def segments(rec, lab):
    n = len(rec["faces"])
    c = lab.reshape(len(lab), n, 3, SIZE).transpose(1, 0, 2, 3).reshape(n, -1, SIZE)
    peers, order, idx, port = setup(rec)
    axes = {}
    for (i, j), k in zip(order, idx):
        axes[i, j] = axes[j, i] = ports.M[port[k]]

    def across(h, p):
        j = peers[h][p % 3]
        return j, 3 * (p // 3) + peers[j].index(h)

    # A vertex is the pair just before a contact. For the last
    # consent include an endpoint even if otherwise empty.
    words = c[:, :, 0]
    end = words.shape[1]
    if end == 0:
        # Consent at opening leaves no effective charge encounter to measure.
        return
    starts = [(int(h), 0) for h in np.flatnonzero(words[:, 0] // 27 == 2)]
    starts += [(int(h), int(p) + 1) for h, p in np.argwhere(words == 80)]
    covered = set()
    for start in starts:
        h, p = start
        path = []
        last_event = None
        while p < end and words[h, p] != 80:
            word = int(words[h, p])
            need(word // 27 == 2 and (h, p) not in covered, "pair identity")
            covered.add((h, p))
            if word // 9 % 3 == 0:
                last_event = c[h, p]
                break
            path.append((h, p))
            if word // 3 % 3 == 1:
                h, p = across(h, p)
            p += 1
        finish = "split" if last_event is not None else ("cut" if p < end else "stop")
        reverse = []
        while p > 0 and words[h, p - 1] != 80:
            p -= 1
            prev = int(words[h, p])
            need(prev // 3 % 3 == 2, "predecessor")
            if prev // 27 == 1:
                h, p = across(h, p)
            reverse.append((h, p))
        need((h, p) == start and reverse[::-1] == path, "reverse path")

        yield start, finish, [
            (c[h, p], h, peers[h][p % 3], axes[h, peers[h][p % 3]], p // 3)
            for h, p in path
        ], last_event
    need(len(covered) == np.sum((words // 27 == 2) & (words != 80)), "coverage")


def score(tally, what, forecast, alt, actual, moved):
    mu = 2 * forecast - 1
    test = 2 * alt - 1
    tally[what + "_analog"] += (mu - test) * (actual - (mu + test) / 2)
    s = 1 if moved else -1
    tally[what + "_move"] += math.log(ndtr(s * mu) / ndtr(s * test))


def analyze(rec, tape):
    total = Counter()
    _, order, idx, _ = setup(rec)
    edge = {tuple(pair): k for pair, k in zip(order, idx)}
    for start, finish, events, release in segments(rec, tape["lab"]):
        total[finish] += 1
        reader = Reader()
        offers = []
        for entry, h, j, n, t in events:
            axis = readaxis(entry, n)
            length = norm(axis)
            total["eligible"] += 1
            total["blind"] += int(length <= A)
            if t == 0:
                need(length <= A, "opening")
            p, bound = forecast(reader.latest, axis)
            near, _ = forecast(reader.latest, n)
            full, _ = forecast(
                reader.latest, axis / length if length > A else np.zeros(3)
            )
            lazy, _ = forecast(reader.spare, axis)
            # All predictions precede this offer difference and all its readings.
            measured = (int(entry[1]) - 1) / SCALE
            need(abs(measured - p) <= bound + A + R, "probability")
            moved = int(entry[0]) // 3 % 3 == 1
            k = edge[min(h, j), max(h, j)]
            actual = (
                (tape["hi"][t, k] - tape["lo"][t, k])
                * (1 if h < j else -1)
                / np.sqrt(12.0)
            )
            need(bool(actual > 0) == moved, "choice")
            if reader.latest is not None:
                total["resolved"] += 1
                total["moves"] += int(moved)
                for key, alt in (
                    ("fair", 0.5),
                    ("near", near),
                    ("full", full),
                    ("reverse", 1 - p),
                    ("lazy", lazy),
                ):
                    if key == "lazy" and reader.spare is None:
                        continue
                    score(total, key, p, alt, float(actual), moved)
                    if key == "lazy":
                        total["used"] += 1
            pulse = entry[2:28] / SCALE
            offers.append((axis, measured, moved, pulse))
            if moved:
                if reader.latest is not None:
                    compare(reader.latest, pulse, total)
                reader.cross(pulse)
        split = release[2:28] / SCALE if release is not None else None
        if split is not None:
            reader.verify_release(split)
        if reader.fit:
            total["fit"] += 1
            total["pulse_" + classify(reader.fit["invariant"])] += 1
            total["released"] += int(split is not None)
        check_apertures(offers, split, reader.fit, total)
        samples = [row[0] for row in events]
        if release is not None:
            samples.append(release)
        for previous, nxt in zip(samples, samples[1:]):
            m = int(previous[0]) // 3 % 3 == 1
            source, raw = ph(previous)
            dest, plain = ph(nxt)
            if min(abs(source), abs(dest)) <= 2 * np.sqrt(2) * R:
                total["zero"] += 1
                continue
            need(abs(dest - source) <= 2 * np.sqrt(2) * R, "transported phase")
            if m:
                total["cross"] += 1
                total["raw_fail"] += int(abs(plain - raw) > 2 * np.sqrt(2) * R)
            else:
                total["held"] += 1
    return total


def field(info, table):
    n = len(info["faces"])
    c = sphere._codes(info)
    t = len(table["close"])
    m = (
        table["lab"]
        .reshape(t, n, 3, SIZE)[:, :, :, 0]
        .transpose(1, 0, 2)
        .reshape(n, -1)
    )
    need(np.array_equal(m, c), "split registers")
    d = c[:, 2::3].T.astype(int) // 3 % 3 - info["initial_loads"]
    _, order, idx, _ = setup(info)
    i, j = np.array(order).T
    edges = d[:, i] - d[:, j]
    return dict(
        visits=t * n,
        expected=int(np.sum(d * d)),
        score=float(np.sum(edges * table["close"][:, idx])),
        variance=3 * int(np.sum(edges**2)),
    )
