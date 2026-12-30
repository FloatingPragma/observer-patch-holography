"""Reconstruct both ends of every payment and compare the two physical side frames."""
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent
MASKS = (1, 2, 4, 8, 14, 13, 11, 7)
PAIRS = (3, 12, 5, 10, 9, 6)
FRAMES = ("original", "beam", "reference", "both", "plate")


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def read(data, old, frame, signal, setting, mode):
    arm = data["arms"][f"{frame}/{signal}/{setting}/{mode}"]
    original = old["arms"][f"{signal}/{setting}/12/{mode}"]
    tr = data["traces"][frame]
    path, ref = tr["science"], tr["reference"]
    chart = data["chart"]
    catcher, outlet = path[-2:]
    plate = path[8]
    assert path[:10] == old["science"][:10]
    old_ref = old["arms"][f"{signal}/{setting}/12/open"]["contacts"][-1][0]
    logs = defaultdict(list)
    debit, credit = Counter(), Counter()

    def post(u, v, out, inc):
        assert (out & 7) < 3 and (inc & 7) in (3, 4, 5) and out >> 3 == inc >> 3
        assert chart[str(u)][0][out & 7] == v and chart[str(v)][1][(inc & 7)-3] == u
        logs[u].append(out)
        logs[v].append(inc)
        debit[u] += 1
        credit[v] += 1

    # Only the reference's final purchase and the actual plate's selected
    # commissioning branch may differ from the registered old controls.
    prefix = original["prefix"]
    assert arm["contacts"][:prefix] == original["contacts"][:prefix]
    expected = [(u, v, out >> 3) for u, v, out, *_ in original["contacts"]]
    if mode != "dark":
        assert expected[-1] == (old_ref, catcher, 12)
        expected[-1] = (ref, catcher, 12)
        option = 3 if mode == "blank" else (2, 4, 8).index(
            max(bit for bit in (1, 2, 4, 8) if bit & setting))
        orig_branch = old["colors"][1][option]
        start = next(i for i, row in enumerate(expected) if row[0] == orig_branch[0])
        mark = expected[start][2]
        n = len(orig_branch) - 1
        assert expected[start:start+n] == [(u, v, mark) for u, v in zip(orig_branch, orig_branch[1:])]
        side = tr["second_palette"][option]
        expected[start:start+n] = [(u, v, mark) for u, v in zip(side, side[1:])]
    assert [(u, v, out >> 3) for u, v, out, *_ in arm["contacts"]] == expected
    for u, v, out, inc, d, c in arm["contacts"]:
        post(u, v, out, inc)
        assert (debit[u], credit[v]) == (d, c)
    observed = {int(k): bytes.fromhex(v) for k, v in arm["books"].items()}
    free = [] if mode == "dark" else path[2:4] if mode == "stop" else path[2:]
    science = []
    for u, v in zip(free, free[1:]):
        out, inc = observed[u][len(logs[u])], observed[v][len(logs[v])]
        post(u, v, out, inc)
        science.append((u, v, out, inc))
    assert {u: bytes(ws) for u, ws in logs.items()} == observed
    if frame == "original":
        assert arm["books"] == original["books"]
    if mode in ("dark", "stop"):
        assert credit[catcher] == int(mode == "stop") and credit[outlet] == 0
        return None

    def side_delta(u):
        words = [byte for byte in logs[u] if (byte & 7) >= 3]
        assert len(words) == 2
        cycle, priority = chart[str(u)]
        slots = [cycle.index(priority[(word & 7) - 3]) for word in words]
        return (slots[1] - slots[0]) % 3, words

    at_plate, pw = side_delta(plate)
    at_catch, cw = side_delta(catcher)
    assert (at_plate == 2) == (frame == "plate")
    assert at_catch == (1 if frame in ("beam", "reference") else 2)
    assert credit[outlet] == 1 and debit[catcher] == 1
    assert pw[0] >> 3 == (0 if mode == "blank" else max(i for i in (1, 2, 4, 8) if setting & i))
    assert cw[0] >> 3 == 12 and cw[1] >> 3 == (signal if mode == "blank" else signal | setting)
    answer = {2: 1, 4: -1}.get((cw[1] >> 3).bit_count(), 0)
    return answer, science


def verify(level, data, old):
    assert len(data["arms"]) == 360 and set(data["traces"]) == set(FRAMES)
    answers, original_science = {}, {}
    for frame in FRAMES:
        for s, pair in product(MASKS, PAIRS):
            for mode in (("open", "blank", "dark", "stop") if pair == 9 else ("open",)):
                got = read(data, old, frame, s, pair, mode)
                if got is None:
                    continue
                result, science = got
                if mode == "blank":
                    assert result == 0
                if frame == "original":
                    original_science[s, pair, mode] = science
                if frame in ("reference", "plate"):
                    # All post-launch payments through capture retain their
                    # endpoints, doors and marks. A turned outlet comes after capture.
                    assert science[:-1] == original_science[s, pair, mode][:-1]
                assert answers.setdefault((s, pair, mode), result) == result
    for m, pole in product(PAIRS, PAIRS):
        hist = Counter(answers[s, m, "open"] for s in MASKS
                       if 2 * (s & pole).bit_count() > s.bit_count())
        want = {1: 2, 0: 2} if m == pole else {-1: 2, 0: 2} if m ^ pole == 15 else {1: 1, -1: 1, 0: 2}
        assert hist == want
    old_trace = data["traces"]["original"]
    old_hops = len(old_trace["science"])
    extra = len(data["traces"]["beam"]["science"]) - old_hops
    extra_purchase = len(data["traces"]["plate"]["second_palette"][0]) - len(old_trace["second_palette"][0])
    assert (extra, extra_purchase) == ((6, 1) if level == "1" else (4, 2))
    print(f"Level {level}: 360 exposures verified. All six-by-six tables repeat across five mountings. "
          f"Turned beam adds {extra} contacts; turned plate purchase adds {extra_purchase}.")


def main():
    native = load(HERE / "books.json.gz")
    old = load(HERE.parent / "books.json.gz")
    assert set(native) == set(old) == {"1", "202"}
    for level, data in native.items():
        verify(level, data, old[level])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
