"""Decode the receiver's paid comparison against independent single-impulse calibration."""

from collections import Counter
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PROBE = HERE.parents[2] / "joint/rest_transfer/probe"


def book(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def threshold(cut, roster, t, receiver, marker):
    """Pair real working transfers. Each sender must pay each side once."""
    outputs, inputs, sequence = Counter(), Counter(), []
    for name, hexword in cut.items():
        site = int(name)
        doors, payers = roster[name]
        for mark in bytes.fromhex(hexword):
            assert mark < 6
            if mark < 3:
                peer = doors[mark]
                outputs[site, peer] += 1
            else:
                peer = payers[mark - 3]
                inputs[peer, site] += 1
                if site == receiver:
                    sequence.append(peer)
    for sender in (t, marker):
        assert all(outputs[sender, v] == 1 for v in roster[str(sender)][0])
    assert sum(outputs.values()) == 6
    working = {key: count for key, count in outputs.items() if key in inputs}
    assert working == inputs
    assert all(v // 2 % 257 == 139 for _, v in outputs.keys() - inputs.keys())
    assert sequence in ([t, marker], [marker, t])
    return sequence[0] == t


def role_word(row, roster, group):
    _, u, t, b, *_ = group
    (spare,) = set(roster[str(t)][0]) - {u, b}
    roles = {u: "U", b: "B", spare: "other"}
    return [(way, roles[v], credit) for way, v, credit in row["T"]]


def check_priority(reference, result):
    data = book(HERE / "priority.json.gz")
    _, u, t, b, *_ = reference["guides"][0]
    for key, after in data["science"].items():
        _, order, rest, _, dose = key.split("/")
        original = reference["cases"][key.rsplit("/", 1)[0]]
        arm = original["arms"][dose]
        before = [*original["prefix"], arm["launch"], *arm["flight"]]
        roster = reference["rosters"][int(order)]
        payers = roster[str(t)][1]
        old_t, new_t = [], []
        for x, y in zip(before, after, strict=True):
            assert {v: w for v, w in x.items() if v != str(t)} == {
                v: w for v, w in y.items() if v != str(t)
            }
            for book_, ranking, tape in ((x, payers, old_t), (y, payers[::-1], new_t)):
                for op in bytes.fromhex(book_.get(str(t), "")):
                    if op >= 3:
                        tape.append(ranking[op - 3])
        assert Counter(old_t) == Counter(new_t)
        dated = [
            [i for i, v in enumerate(tape, 1) if v == u] for tape in (old_t, new_t)
        ]
        marker = min(v for v in roster[str(b)][1] if v != t)
        bit = threshold(data["reports"][key], data["rosters"][int(order)], t, b, marker)
        if rest == "1":
            assert {tuple(p) for p in dated} == {(1, 3), (2, 3)}
            assert bit == (dated[1] == [2, 3]) and bit != result[key]["high"]
        else:
            assert {tuple(p) for p in dated} == {(1,), (2,)}
            assert not bit and not result[key]["high"]


def main():
    classical = runpy.run_path(str(PROBE / "read.py"))
    local = classical["read"]()
    reference = book(PROBE / "books.json.gz")
    limits = runpy.run_path(str(HERE / "forecast.py"))["bands"]()
    result, spacing = {}, Counter()
    for fine, filename in ((False, "books.json.gz"), (True, "fine.json.gz")):
        run = book(HERE / filename)
        assert run["cases"].keys() == local.keys()
        for key, trial in run["cases"].items():
            i, p, _, aim, n = key.split("/")
            group = reference["guides"][int(i)]
            _, u, t, receiver = group[:4]
            roster = run["rosters"][int(p)]
            marker = min(v for v in roster[str(receiver)][1] if v != t)
            assert marker == trial["marker"]
            case = reference["cases"][key.rsplit("/", 1)[0]]
            release = case["arms"][n]
            cuts = [*case["prefix"], release["launch"], *release["flight"]]
            prior = sum(
                (byte % 8) >= 3
                for cut in cuts
                for byte in bytes.fromhex(cut.get(str(receiver), ""))
            )
            assert prior == trial["beforeCredit"]
            arrivals = [j for kind, v, j in local[key]["T"] if kind == "in" and v == u]
            assert len(arrivals) in (1, 2)
            delta = arrivals[-1] - arrivals[0]
            if not fine:
                spacing[delta] += 1
            interval = limits[delta] if delta else (F(1), F(1))
            cuts = {"fine": F(17, 8)} if fine else {"low": F(5, 2), "high": F(13, 4)}
            observations = {}
            for label, boundary in cuts.items():
                assert interval[1] < boundary or interval[0] > boundary
                actual = threshold(trial["reports"][label], roster, t, receiver, marker)
                assert actual == (interval[0] > boundary)
                observations[label] = actual
            reset = threshold(trial["reports"]["reset"], roster, t, receiver, marker)
            assert reset == (len(arrivals) > min(cuts.values()))
            result.setdefault(key, {}).update(observations)

    for i, group in enumerate(reference["guides"]):
        for aim in ("U", "B"):
            for order in range(2):
                a, b = [result[f"{i}/{order}/{rest}/{aim}/4"] for rest in (0, 1)]
                assert not a["fine"] and b["fine"] == (i < 5)
    assert sum(spacing.values()) == 144 and all(spacing[k] for k in range(4))
    # Independent ternary calibrations for the same signed inventories at U.
    for i, j in ((0, 1), (2, 3)):
        a, b = reference["guides"][i], reference["guides"][j]
        assert {classical["q"][a[0]], classical["q"][b[0]]} == {1, 2}
        ka, kb = f"{i}/0/1/U/4", f"{j}/1/1/U/4"
        assert role_word(local[ka], reference["rosters"][0], a) == role_word(
            local[kb], reference["rosters"][1], b
        )
        assert result[ka] == result[kb]
    check_priority(reference, result)
    runpy.run_path(str(HERE / "standards.py"))["score"](
        book(HERE / "standards.json.gz")
    )
    for aim in ("U", "B"):
        by_power, by_book, doubles = {}, {}, {}
        for i, group in enumerate(reference["guides"]):
            sign = classical["q"][group[0]]
            for order, roster in enumerate(reference["rosters"]):
                label = f"{i}/{order}/1/{aim}/4"
                pattern = tuple(result[label][cut] for cut in ("fine", "low", "high"))
                by_power.setdefault(pattern, Counter())[sign] += 1
                word = tuple(role_word(local[label], roster, group))
                by_book.setdefault(word, Counter())[sign] += 1
                if local[label]["TfromU"] == 2:
                    doubles.setdefault(pattern, Counter())[sign] += 1
        assert sum(max(c.values()) for c in by_power.values()) == 8
        assert sum(max(c.values()) for c in by_book.values()) == 8
        assert sum(max(c.values()) for c in doubles.values()) == 6
        assert sum(c[2] for c in doubles.values()) == 6
    print("Single returns and doubles by credit separation:", sorted(spacing.items()))
    print(
        "All 720 threshold reports matched their endpoint books and independent forecasts."
    )
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
