"""Can a local reserve distinguish equal payment words at successive intake closes?"""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "route.py"))
Z = R["Z"]
STOPS = {69: (73, 82, 91), 96: (69, 81)}
BASE = {
    "96/69": (-131, -71, -69, 71, 131),
    "96/81": (-131, -71, -69, -131, -71, -69, 69, 71, 131),
    "69/82": (-98, -96, -44, 44, 96),
    "69/91": (-96, -44, -98, 98, -96, -44, -98, 44, 96),
}


def signed(seq):
    return tuple(v if inc else -v for inc, v in seq)


def issued(seq):
    return sum(x < 0 for x in seq)


def first(seq):
    return next(i for i, x in enumerate(seq) if x > 0)


def check():
    raw = decompress((HERE / "stops.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "da375df86cac54155cbfd77e12b19b49a7b4785bd6557e5411a9870bc2420402"
    )
    data = json.loads(raw)
    results = {}
    eligible = set()
    frequencies = defaultdict(Counter)
    totals = Counter()
    extras = Counter()
    for label, words, r, _ in R["read"]():
        if (
            Z["stops"](words, r) == "111"
            and None not in R["forward"](words, r)
            and R["include"](words, r) is not None
        ):
            eligible.add(label)
        # Only the longest chain of matched transfers in the unperturbed
        # journals. Count no scheduling slots and price no durations.
        tape = Z["T"]["CHAIN"]["count"](words, r["sink"], True)[0]
        ports = {int(u): v for u, v in r["roster"].items()}
        observed = set()
        for u, stops in STOPS.items():
            word = signed(words[u])
            base = r["start"][str(u)][0]
            receipts = [i for i, x in enumerate(word) if x > 0]
            for c in stops:
                tag = f"{u}/{c}"
                if c - base >= len(receipts):
                    continue
                start = receipts[c - base - 1]
                j = receipts[c - base]
                if j == start + 1:
                    continue  # inside a multireceipt intake
                while j + 1 < len(word) and word[j + 1] > 0:
                    j += 1
                observed.add(tag)
                old = word[start + 1 : j + 1]
                change = tape[u][j][1] - tape[u][start][1]
                need = Counter(x for x in old if x > 0)
                assert len(need) == sum(need.values())
                assert change in (2, 4)
                rec = data[label][tag]
                assert len(rec) == 4
                rows = [old]
                for b in rec:
                    delta = signed(
                        R["R"]["N"]["S"]["answer"](u, bytes.fromhex(b), ports)
                    )
                    # Stop at the end of the first incoming batch that
                    # includes the next ticket from each original payer,
                    # counting from the unchanged directed prefix.
                    assert delta[-1] > 0
                    assert need <= Counter(delta)
                    last_issue = max(i for i, x in enumerate(delta) if x < 0)
                    assert not need <= Counter(delta[:last_issue])
                    rows.append(delta)
                results[label, tag] = change, rows
                assert issued(rows[0]) == first(rows[0]) in (1, 2, 3)
                assert issued(rows[4]) == 3 * change // 2
                assert (issued(rows[3]) > 3) == (change == 4)
                assert (issued(rows[2]) > 3) == (change == 4)
                totals[change, issued(rows[2])] += 1
                if issued(rows[2]) > first(rows[2]):
                    extras[change] += 1
                if label in eligible:
                    frequencies[tag][issued(rows[4])] += 1
        assert observed == data[label].keys()
    assert len(data) == 161 and len(eligible) == 126 and len(results) == 785
    print("Two-unit counts by chain increment", totals, "split responses", extras)
    print("Four-unit forecasts on 126 purchases", dict(frequencies))
    assert frequencies == {
        "96/69": {3: 126},
        "96/81": {6: 125, 3: 1},
        "69/73": {6: 126},
        "69/82": {3: 126},
        "69/91": {6: 118, 3: 7},
    }
    assert results["315", "96/81"][0] == 2 and ("211", "69/91") not in results
    for tag, expected in BASE.items():
        assert results["base", tag][1][4] == expected
    assert totals == {(2, 3): 372, (4, 4): 137, (4, 5): 276}
    assert extras == {4: 135}
    assert sum(k in eligible for k, t in results) == 629
    assert sum(c == 4 for (k, t), (c, w) in results.items() if k in eligible) == 369
    # The full triplet before the next receipt is common to 93 pairs.
    pairs = []
    other = []
    for k in sorted(eligible):
        a = results[k, "69/73"][1]
        b = results[k, "69/82"][1]
        if a[0] == b[0] == (-98, -96, -44, 44, 96):
            pairs.append(k)
            assert a[1][:3] == b[1][:3] == a[0][:3]
            assert first(a[1]) == 4 and first(b[1]) == 3
        elif a[0] == b[0]:
            other.append(k)
            assert first(a[1]) == first(b[1]) == 3
            assert issued(a[1]) == 4 and issued(b[1]) == 3
    assert len(pairs) == 93 and "base" in pairs and other == ["164", "209"]
    # A count alone fails with one unit even on the original eligible menu.
    x, y = (results["base", f"96/{c}"] for c in (69, 81))
    assert x[0] == 2 and y[0] == 4 and x[1][0] == y[1][0]
    assert issued(x[1][1]) == issued(y[1][1]) == 3
    # On the wider menu even the pair of signed words can coincide.
    z = results["98", "96/69"]
    assert "98" not in eligible and z[0] == 2 and z[1][:2] == y[1][:2]
    # With one unit the signed reader can use more than the bare count.
    # The single collision class proves the best possible error on this menu.
    answers = defaultdict(Counter)
    misses = []
    for (label, tag), (change, obs) in results.items():
        one = obs[1]
        answers[one][change] += 1
        bonus = issued(one) > 3 or issued(one) > first(one) or (69 in one and 71 in one)
        if (change == 4) != bonus:
            misses.append((label, tag))
        assert issued(obs[3]) == min(issued(obs[2]) + int(change == 4), 6)
    assert len(misses) == 7 and all(k not in eligible for k, _ in misses)
    collisions = {k: v for k, v in answers.items() if len(v) > 1}
    assert collisions == {BASE["96/81"][:3] + (69, 71, 131): {4: 137, 2: 7}}
    print(
        "Best single-unit signed rule", len(results) - len(misses), "of", len(results)
    )

    # Information available in addition to the signed response.
    def errors(indices, credit):
        groups = defaultdict(Counter)
        for (_, tag), (change, responses) in results.items():
            key = tuple(responses[i] for i in indices)
            groups[key, tag if credit else None][change] += 1
        return sum(min(v[2], v[4]) for v in groups.values())

    assert errors((0, 1), False) == 5
    assert errors((0,), True) == 4
    assert errors((1,), True) == 0
    a = results["100", "69/91"][1]
    b = results["102", "69/91"][1]
    assert a[0] == (-44, 96) and b[0] == (-44, 44, 96, 98)
    assert a[2] == b[2][:5] == (-44, -98, -96, 96, 98)
    assert b[2][5:] == (-44, -98, 44)
    print("Matched five-entry records", len(pairs), "shorter controls", other)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
