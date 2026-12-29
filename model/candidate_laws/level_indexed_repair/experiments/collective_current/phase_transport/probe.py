"""Two local readings forecast two other books without knowing the preparation."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
run = run_path(str(HERE / "probe_run.py"))
read = run_path(str(HERE / "read.py"))
routes = run_path(str(HERE / "routes.py"))
DIGEST = "2882835f8d75b975891aa8694c806bc3180c3aa1b94952cc81fd1c9d063c334e"


TRAIN = "ea4b292a28512fcf30214d963d420259dd773f3f3029ace504b018c8e7ca1c23"


def flags(word, index, slots):
    groups = list(read["groups"](word))
    return tuple({"0": True, "02": False}[groups[index + 2 * i]] for i in range(slots))


def original_exit(word):
    groups = list(read["groups"](word))
    return tuple({"012": True, "2": False}.get(groups[k]) for k in (1, 3))


def near_exit(word, slots):
    groups = list(read["groups"](word))
    result = []
    position = 1
    for _ in range(slots):
        hit = {"012": True, "2": False}[groups[position]]
        result.append(hit)
        position += 1 if hit else 2
    return tuple(result)


def prepare_reading(word):
    return {"02": 0, "12": 1, "01": 2, "1": 3}[next(read["groups"](word))]


def at_credits(word, start, slots):
    """Decide from entry types at a sequence of positive receipts."""
    locations = [i for i, k in enumerate(word) if k >= 3]
    return tuple(word[locations[start - 1 + 3 * j] + 1] < 3 for j in range(slots))


def forecast(local, entry, slots):
    pulses = list(flags(entry, 0, slots))
    if prepare_reading(local) == 3 and any(pulses):
        pulses[pulses.index(True)] = False
    return tuple(pulses)


def target(word, slots):
    groups = list(read["groups"](word))
    assert groups[0] == "1"
    for i in range(slots):
        pair = groups[1 + 2 * i:3 + 2 * i]
        if pair == ["0", "12"]:
            return i
        assert pair == ["02", "1"]
    return None


def closed(setting, t):
    """Independent paths including the loss of the first probe. No door updates."""
    phase = t % 4
    first = next((i for i in range(4) if setting & (4 << i)), None)
    held = setting & 3 == 3
    removed = held and first is not None and t >= 2 + 4 * first
    result = Counter()
    if setting & 1 or (t >= 0 and setting & 2):
        result[((2, 1), (2, 2), (2, 1), (3, 1))[phase]] += 1
    if (held and not removed) or (setting & 3 == 2 and t < 0):
        result[((2, 1), (1, 0), (0, 0), (1, 0))[phase]] += 1
    x = ((1, 2), (0, 1), (0, 0), (-1, -1))[phase]
    for i in range(4):
        if setting & (4 << i) and not (removed and i == first):
            result[read["add"](x, (2, 4), i - t // 4)] -= 1
    return dict(result)


def check_word_prediction(design, books, stop):
    """Use the predicted signed paths to reconstruct every word in the panel."""
    setting = design[3]
    frames = [closed(setting, t) for t in range(-2, stop)]
    assert route(setting, stop) == frames
    check_paths(design, books, stop, TABLE, frames)


def check_paths(design, books, stop, table, frames, hands=None):
    level, rot, desc, _ = design
    _, xy, offset = run["lab"]["chart"](level, rot)
    homes = {x: h for h, x in xy.items()}
    sides = routes["calc"]["lift"]["neighbours"]
    for x, word in books.items():
        h = homes[x]
        lane = sum(x) % 3
        expected = []
        order = sorted(range(3), key=lambda k: homes[sides(x)[k]], reverse=desc)
        assert [read["near"](h)[(k - offset[h]) % 3] for k in order] == sorted(
            read["near"](h), reverse=desc)
        for t in range(stop):
            def pays(z):
                hand, n = table[t % 2][z[1] % len(table[0])]
                if hands is not None:
                    hand = hands.get(z, hand)
                if t % 4 >= 2:
                    hand, n = hand + n, 3 - n
                old = frames[t].get(z, 0)
                count = n + frames[t + 2].get(z, 0) - old
                assert 0 <= count <= 3
                return [(hand + old + j) % 3 for j in range(count)]

            if t % 2 == lane:
                expected.extend(pays(x))
            else:
                expected.extend(k + 3 for k in order if k in pays(sides(x)[k]))
        assert tuple(expected) == word, (design, x)


def audit(train=False):
    path = HERE / "train.json.gz" if train else run["FILE"]
    raw = gzip.decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == (TRAIN if train else DIGEST)
    slots = 4 if train else 2
    stats = Counter()
    for (design, inner, outer, records), promised in zip(json.loads(raw), run["trials"](train), strict=True):
        assert tuple(design) == promised
        level, rot, desc, setting = design
        if level == 5:
            assert inner == outer
        _, _, offset = run["lab"]["chart"](level, rot)
        books = {}
        for (x, u), w in zip(run["rim"](level, rot).items(), records, strict=True):
            books[x] = tuple(read["decode"](u // 2, offset[u // 2], desc, w))
        local, entry = books[2, 1], books[0, 1]
        answer = forecast(local, entry, slots)
        near = books[-1, -1]
        if not train:
            stats["fixed index misses"] += answer != original_exit(near)
        assert answer == near_exit(near, slots) == flags(books[-2, -3], 2, slots), design
        assert prepare_reading(local) == setting % 4
        received = flags(entry, 0, slots)
        assert received == tuple(bool(setting & (4 << i)) for i in range(slots))
        assert received == at_credits(entry, 1, slots)
        assert answer == tuple(not b for b in at_credits(near, 3, slots))
        assert answer == at_credits(books[-2, -3], 4, slots)
        if setting % 4 == 3:
            when = received.index(True) if any(received) else None
            assert target(local, slots) == when
            stats["first", when] += 1
        stats["arrivals"] += sum(received)
        stats["passed"] += sum(answer)
        stats["openings"] += 1
        check_word_prediction(design, books, 20 if train else 12)
        stats["books"] += len(books)
    return stats


TABLE = (((0, 1), (0, 1), (1, 2), (2, 2)), ((2, 1), (0, 2), (0, 1), (2, 2)))


def propagate(p, t):
    table = TABLE
    assert routes["deliver"](table[0], 0) == (1, 2, 1, 2)
    assert routes["deliver"](table[1], 1) == (2, 2, 1, 1)
    result = Counter()
    for x, k in p.items():
        assert abs(k) <= 2
        for j in range(abs(k)):
            result[routes["walk"](table, 1 if k > 0 else -1, t, x, bool(j))] += 1 if k > 0 else -1
    return {x: k for x, k in result.items() if k}


def route(setting, stop):
    p = {}
    for i, (r, _, _, sign) in enumerate(run["SOURCES"]):
        if setting & (1 << i):
            p[r] = sign
    frames = [p]
    for t in range(-2, stop - 1):
        frames.append(propagate(frames[-1], t))
    return frames


if __name__ == "__main__":
    print(audit())
    print(audit(True))
