"""Check both signed ends, the native reports, and the two-clock obstruction."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "books.py"))
PRED = run_path(str(HERE.parent / "triangle" / "predict.py"))
B = 25
W = LAB["W"]


def read(name, digest):
    path = HERE / name
    assert sha256(decompress(path.read_bytes())).hexdigest() == digest
    return LAB["load"](path)


def tape(words, h):
    return b"".join(bytes.fromhex(t.get(str(h), "")) for t in words)


def joint(words, roster, pair, reports):
    """Match issues to receipts through every relay. Check the physical registration."""
    parts = [(t, roster) for t in words]
    b, s = pair
    assert reports == [LAB["PEER"]["OLD"]["project"](parts, reader, peer)
                       for reader, peer in ((b, s), (s, b))]
    return tuple(tape(words, u) for u in pair)


def directed(roster, parts):
    """Check multiplicities independently at the paying and receiving doors."""
    sent, received = Counter(), Counter()
    for words in parts:
        for h, row in words.items():
            for d in bytes.fromhex(row):
                assert d < 6
                if d < 3:
                    sent[int(h), roster[h]["doors"][d]] += 1
                else:
                    received[roster[h]["incoming"][d-3], int(h)] += 1
    assert sent == received
    return sent


def slots(reports):
    """Earliest and latest possible slot of each S receipt among B's dates."""
    at_b, at_s = reports
    assert list(at_b) == sorted(at_b) and list(at_s) == sorted(at_s)
    assert all(0 <= j <= len(at_s) for j in at_b)
    for j, lower in enumerate(at_s, 1):
        upper = sum(mark < j for mark in at_b)
        assert 0 <= lower <= upper
        yield lower, upper


def forced(left, right):
    """Record strictly separated slots with the sign of the first S date minus the second."""
    out = []
    for j, ((l, h), (p, q)) in enumerate(zip(slots(left), slots(right), strict=True), 1):
        if l > q:
            out.extend((i, j, 1) for i in range(q+1, l+1))
        if p > h:
            out.extend((i, j, -1) for i in range(h+1, p+1))
    return out


TWO = [(5, 4, 1), (8, 10, -1)]
THREE = TWO + [(9, 11, 1), (10, 11, 1)]


def fits(reports, b, s):
    assert len(b) == len(reports[0]) and len(s) == len(reports[1])
    for local, peer, marks in ((b, s, reports[0]), (s, b, reports[1])):
        if any(x >= y for x, y in zip(local, local[1:])):
            return False
        if any(n and peer[n-1] >= t for n, t in zip(marks, local)):
            return False
    return True


def compare(left, right, three):
    assert forced(left, right) == (THREE if three else TWO)
    # This fixed shape for each reader, allowing a fresh rate for S, fits
    # every two-reversal control. It fails on the third change at S11.
    b = (-16, -15, -7, -6, -5, -1, 0, 5, 6, 7)
    s = (-7, -5, -4, -3, -2, -1, 0, 1, 2, 3, 8)
    assert fits(left, b, s)
    assert fits(right, b, [2*t for t in s]) == (not three)


def one_bit(reports, calibration):
    """Only sample the peer at B's fourth receipt. Earlier labels are shared."""
    mark = reports[0][3]
    assert mark in (0, 1)
    model = calibration[mark]
    b = [11*m+i for i, m in enumerate(model, 1)]
    s = [11*j for j in range(1, 12)]
    assert fits(reports, b, s)
    return mark


def cleared(panel, data):
    cases, roster, pair = data["cases"], data["roster"], data["pair"]
    assert set(cases) == {"0", "2"}
    assert pair[0] == B and str(pair[1]).endswith("788060")
    forecasts = {
        1: ([10, 10, 10], [7, 10], [8, 18], [20, 6]),
        0: ([8, 11, 11], [8, 8], [14, 8], [16, 6]),
    }
    matches = {}
    calibration = {}
    for key in ("0", "2"):
        case = cases[key]
        old = panel.source["cases"][key]
        opening = case["opening"]
        assert panel.bills[key] == 5
        assert opening[:2] == [old["formation"], old["pulse"]]
        assert opening[2:] == [
            {str(panel.names[u]): t for u, t in panel.batch(key, i, j)}
            for i, j in ((0, 1), (1, 2), (2, 27))]
        joint(opening, roster, pair, case["reports"])
        bit = case["reports"][0][3]
        assert bit == int(key == "0")
        assert case["reports"][1][3] == (5 if bit else 2)
        b_end, s_end, forward, reverse = forecasts[bit]
        for mode, totals in (("forward", forward), ("reverse", reverse), ("joint", [sum(forward)])):
            trial = case[mode]
            full = joint(opening+trial["words"], roster, pair, trial["reports"])
            assert full == matches.setdefault(mode, full)
            counts = [directed(roster, [p]) for p in trial["words"]]
            assert [v.total() for v in counts] == totals
            combined = sum(counts, Counter())
            assert combined == matches.setdefault(key, combined)
            b, s = trial["reports"]
            assert b[7:] == (b_end if bit or mode == "forward" else [8, 8, 8])
            assert s[9:] == s_end
            if mode == "forward":
                calibration[bit] = b
    for mode in ("forward", "reverse", "joint"):
        reports = [cases[k][mode]["reports"] for k in ("0", "2")]
        compare(*reports, mode == "forward")
        for r in reports:
            one_bit(r, calibration)
    assert calibration[0][:3] == calibration[1][:3] == [0]*3
    assert tuple(map(len, matches["forward"])) == (19, 22)
    return calibration, matches["forward"]


def live_trials(data, original, calibration, common):
    chart = PRED["READ"]["calibration"]()
    cases, roster, pair = data["cases"], data["roster"], data["pair"]
    assert pair == original["pair"]
    assert cases.keys() == original["cases"].keys()
    assert {k: (str(h)[-6:], n) for k, (h, n) in data["policies"].items()} == {
        "early": ("25", 8), "late": ("788107", 8), "other": ("788122", 3)}
    measurements = {}
    for key, source in (("0", 7), ("2", LAB["C"])):
        case = cases[key]
        assert case["opening"][:2] == original["cases"][key]["opening"][:2]
        held, cursor, _, _ = PRED["READ"]["pulse"](chart, {source}, 0)
        expected = Counter(PRED["route"](chart, (held, cursor), *([W]*28), 4, 12))
        assert expected.total() == (420 if key == "0" else 452)
        assert len(case["trials"]) == 6 and len(case["opening"]) == 7
        for pre, trials in enumerate(case["trials"]):
            before = case["opening"][:pre+2]
            assert all(tape(before[2:], h) == b"" for h in pair)
            assert [len(tape(before, h)) for h in pair] == [3, 2]
            assert trials.keys() == data["policies"].keys()
            for policy, trial in trials.items():
                words = before+[trial["words"]]
                b, s = trial["reports"]
                assert joint(words, roster, pair, [b, s]) == common
                assert len(trial["cuts"]) == 2
                for cut, (h, n), target in zip(trial["cuts"], (data["policies"][policy], (B, 9)),
                                               (4, 12), strict=True):
                    u, count, actual, prefix, live = cut
                    assert live and (u, count, actual) == (h, n, target)
                    word = bytes.fromhex(prefix)
                    assert tape(words, u).startswith(word) and sum(x >= 3 for x in word) == n
                    assert sum(x >= 3 for x in tape(before, u)) < n
                bit = one_bit([b, s], calibration)
                assert bit == int(key == "0")
                mode = "reverse" if policy == "early" else "forward"
                assert [b, s] == original["cases"][key][mode]["reports"]
                assert directed(roster, words[2:]) == expected
                measurements[key, pre, policy] = b, s
    for pre in range(6):
        for policy in data["policies"]:
            compare(measurements["0", pre, policy], measurements["2", pre, policy],
                    policy != "early")
    return len(measurements)


def check():
    original = read("books.json.gz", "977edeb743cb69635027d29182745175f004d4ae9a2d5786ebcbe71f6d360ccb")
    live = read("live.json.gz", "61a805dfcbabd05ce596d50582b6317fea52f9c7e1e3487857b000afc5ca2ddd")
    calibration, common = cleared(LAB["Panel"](), original)
    return live_trials(live, original, calibration, common)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
