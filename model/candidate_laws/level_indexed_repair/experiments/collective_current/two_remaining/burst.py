"""Predict the first additional payments for a whole family of grant sizes."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
star = run_path(str(HERE / "star.py"))
FILE = HERE / "burst.json.gz"
GRANTS = (1, 2, 3, 6, 9, 12)


def predict(near, past, ordinary, grant):
    """Use paid words only, with one comparison per successive intake."""
    blocks = {h: star["blocks"](w) for h, w in ordinary.items()}
    sides = {h: star["rule"]["registers"](w)[1] for h, w in past.items()}
    space = 0
    for j in range(256):
        if any(len(s) <= 2 * j + 1 for s in blocks.values()):
            return None
        paid = blocks[0][2 * j]
        if len(paid) > 3 or any(x & 7 >= 3 for x in paid):
            return None
        space += 3 - len(paid)
        sides[0] = (sides[0] + len(paid)) % 3
        balance = Counter(near[0][(sides[0] + k) % 3] for k in range(min(space, grant)))
        extra = []
        for h in near[0]:
            received, issues = blocks[h][2 * j:2 * j + 2]
            if received[0] & 7 < 3 or len(issues) > 3:
                return None
            sides[h] = (sides[h] + len(issues)) % 3
            for k in range(min(3 - len(issues), balance[h])):
                extra.append([h, near[h][(sides[h] + k) % 3]])
        if extra:
            return [j + 1, extra]
    return None


def acquire(level, seed, reverse):
    from continuation import reserve, advance_reserved

    root = star["rule"]["trigger"](level, seed, reverse)
    group = [0] + list(map(int, root.a.near[0]))
    assert len(set(group)) == 4 and root.a.sink not in group
    near = {h: [int(v) if v != root.a.sink else -1 for v in root.a.near[h]] for h in group}
    past = {h: root.words(h).tobytes().hex() for h in group}
    ordinary = reserve(root, [])
    ordinary.advance(reverse=reverse)
    assert ordinary.settled
    words = {h: ordinary.words(h)[len(past[h]) // 2:].tobytes().hex() for h in group}
    predictions = [predict(near, past, words, g) for g in GRANTS]
    if any(p is None for p in predictions):
        return dict(miss="alignment")
    stop = max(p[0] for p in predictions)
    prefix = {h: b"".join(star["blocks"](w)[:2 * stop]).hex() for h, w in words.items()}
    del ordinary
    # Compare against the actual visits. A laboratory cut checks alignment,
    # never supplies elapsed time or the local ordinal to the predictor.
    reference = reserve(root, [])
    frames = []
    for j in range(2 * stop):
        frame = {}
        cut = {h: len(reference.words(h)) for h in group}
        reference.advance(limit=1, reverse=reverse)
        for h in group:
            w = reference.words(h)[cut[h]:].tobytes()
            if w != star["blocks"](prefix[h])[j]:
                return dict(miss="alignment")
            frame[h] = w
        frames.append(frame)
    reference.advance(reverse=reverse)
    assert reference.settled
    endings, samples = [], []
    for grant, (count, _) in zip(GRANTS, predictions, strict=True):
        trial = reserve(root, [0] * grant)
        advance_reserved(trial, [0] * grant, limit=0)
        observed = []
        for i in range(count):
            trial.advance(limit=1, reverse=reverse)
            cut = {h: len(trial.words(h)) for h in near[0]}
            trial.advance(limit=1, reverse=reverse)
            now = {h: trial.words(h)[cut[h]:].tobytes() for h in near[0]}
            if any(now[h] != frames[2 * i + 1][h] for h in near[0]):
                observed = [i + 1, {h: w.hex() for h, w in now.items()}]
                break
        samples.append(observed)
        trial.advance(reverse=reverse)
        assert trial.settled
        endings.append([len(trial.words(h)) for h in group])
        del trial
    return dict(near=near, past=past, ordinary=prefix, samples=samples, endings=endings)


def measure(row):
    near, past, ordinary = ({int(h): v for h, v in row[k].items()}
                            for k in ("near", "past", "ordinary"))
    calls = []
    for g, (n, packets) in zip(GRANTS, row["samples"], strict=True):
        prediction = predict(near, past, ordinary, g)
        extra = []
        for h in near[0]:
            baseline = star["blocks"](ordinary[h])[2 * n - 1]
            paid = bytes.fromhex(packets[str(h)])
            assert paid.startswith(baseline)
            for x in paid[len(baseline):]:
                extra.append([h, near[h][x & 7]])
        assert [n, extra] == prediction
        calls.append(prediction)
    return calls


def run():
    data = {}
    for level, seed in star["CASES"]:
        a = acquire(level, seed, False)
        assert a == acquire(level, seed, True)
        data[f"{level}/{seed}"] = a
        if "miss" in a:
            print("No alignment", level, seed)
    return data


def audit():
    raw = gzip.decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == "dbb41d914df9c25ef68b8cb54b7ae2f9cbf7b6472fb952c7f3aebfef43fa7a9b"
    data = json.loads(raw)
    assert set(data) == {f"{lv}/{s}" for lv, s in star["CASES"]}
    counts = Counter()
    for case, row in data.items():
        one, two, three, six, nine, twelve = measure(row)
        assert three == six == nine == twelve
        assert one == two or two == three
        assert two[0] <= one[0]
        counts["tied"] += one == two
        counts["earlier"] += two[0] < one[0]
        counts["more"] += len(two[1]) > len(one[1])
        counts["later"] += row["endings"][-1] != row["endings"][-2]
        if one != two or case == "1/7502":
            print(case, one, two)
    print(dict(counts))
    return counts


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit("Enable assertions. Use --native for full replay.")
    if sys.argv[1:]:
        sys.path.insert(0, str(HERE.parents[2]))
        raw = json.dumps(run(), separators=(",", ":")).encode()
        assert gzip.decompress(FILE.read_bytes()) == raw
    audit()
