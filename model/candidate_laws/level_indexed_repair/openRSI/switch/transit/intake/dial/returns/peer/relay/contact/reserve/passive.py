"""Read the unmodified payment sequence without a paired intervention."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE.parent / "counting.py"))
R, Z = C["R"], C["Z"]
STOPS = {69: (73, 82, 91), 96: (69, 81)}
FIVE = (-98, -96, -44, 44, 96)
ALWAYS = {
    (69, 73, FIVE),
    (69, 73, (-96, -44, 44, 96, -98)),
    (69, 73, (-96, -44, 44, 96, 98)),
    (69, 91, (-96, -44, 44, 96, 98)),
    (69, 91, (-44, 44, 96, 98, -98)),
}
PARITY = {(69, 82, FIVE), (96, 81, (-131, -71, 71, 131, -69))}
TAPS = ((4, 14, 15), (4, 23))


def rows(obs):
    for label, words, r, regs in obs:
        high = Z["T"]["CHAIN"]["count"](words, r["sink"], True)[0]
        for u, stops in STOPS.items():
            start = r["start"][str(u)][0]
            own = tuple(v if inc else -v for inc, v in words[u])
            at = [j for j, x in enumerate(own) if x > 0]
            for credit in stops:
                n = credit - start
                if n >= len(at) or at[n] == at[n - 1] + 1:
                    continue
                lo = at[n - 1]
                hi = at[n]
                while hi + 1 < len(own) and own[hi + 1] > 0:
                    hi += 1
                delta = high[u][hi][1] - high[u][lo][1]
                assert delta in (2, 4)
                before = own[: lo + 1]
                after = own[lo + 1 :]
                assert len(before) >= 23 and len(after) >= 5
                yield label, (u, credit, after[:5]), before, after, delta


def forecast(key, before, alt):
    parity = sum(before[-i] > 0 for i in TAPS[alt]) % 2
    return 4 if key in ALWAYS or (key in PARITY and parity != alt) else 2


def new():
    from gzip import decompress
    import json
    from hashlib import sha256

    raw = (R["R"]["N"]["R"]["LOOPS"] / "source.json.gz").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"
    )
    source = json.loads(decompress(raw))
    f = R["R"]["T"]["F"]
    data = f["archive"](
        HERE,
        "neighbours",
        "860cc2c8276db8e5462a0ec2b52b1c6836fef6ab48efbdca8ba9b455e0f1b345",
    )
    for label, entry in data.items():
        _, r = f["disclosed"]("plain/A/" + label, dict(entry, words={}), source)
        if label == "0000":
            assert set(data) == set(
                run_path(str(HERE / "neighbours.py"))["menu"](r["start"])
            )
        ports = {int(u): v for u, v in r["roster"].items()}
        w = {
            int(u): R["R"]["N"]["S"]["answer"](int(u), bytes.fromhex(code), ports)
            for u, code in entry["words"].items()
        }
        yield label, w, r, {"96-69": entry["front"]}


def training(panel):
    def misses(key):
        groups = defaultdict(Counter)
        for _, k, a, b, h in panel:
            groups[key(k, a, b)][h] += 1
        return sum(min(v[2], v[4]) for v in groups.values())

    assert misses(lambda k, a, b: k) == 4
    assert misses(lambda k, a, b: (k[:2], a, b[:4])) == 3
    assert misses(lambda k, a, b: (k, tuple(x > 0 for x in a[-14:]))) == 1
    pair = {
        label: (a, b, h) for label, (u, c, w), a, b, h in panel if u == 69 and c == 91
    }
    a, b, h = pair["base"]
    x, y, g = pair["27"]
    assert a == x and b[:4] == y[:4] and (b[4], y[4]) == (98, -98) and (h, g) == (4, 2)


def signs(panel, limits):
    """An opposite pair with a common local query needs a distinguishing sign."""
    groups = defaultdict(lambda: defaultdict(set))
    for _, k, a, _, h in panel:
        groups[k][h].add(a)
    horizon = min(len(a) for _, _, a, _, _ in panel)
    assert horizon == 53
    masks = {
        sum(
            1 << i
            for i, (u, v) in enumerate(zip(reversed(a), reversed(b)))
            if i < horizon and (u > 0) != (v > 0)
        )
        for classes in groups.values()
        for a in classes[2]
        for b in classes[4]
    }

    def possible(requirements, budget):
        if not requirements:
            return True
        if not budget:
            return False
        choices = min(requirements, key=int.bit_count)
        while choices:
            bit = choices & -choices
            choices -= bit
            if possible([m for m in requirements if not m & bit], budget - 1):
                return True
        return False

    for taps in limits:
        bits = sum(1 << (i - 1) for i in taps)
        assert all(m & bits for m in masks)
        cap = (1 << (max(taps) - 1)) - 1
        assert not possible([m & cap for m in masks], len(taps))
    assert not possible(masks, len(limits[0]) - 1)
    assert any(not m & ((1 << (max(limits[-1]) - 1)) - 1) for m in masks)
    print("Minimum backward reaches", list(map(max, limits)))


def interventions(panel):
    data = R["R"]["T"]["F"]["archive"](
        HERE,
        "interventions",
        "28c7a53d6989350449edc2682d1243e0dae2792ca889a871fe37bfd4bb05e1c9",
    )
    assert len(data) == 81 and sum(map(len, data.values())) == len(panel)
    totals = Counter()
    for label, (u, c, _), a, b, h in panel:
        # Check the paired stopping condition independently on all four sizes.
        j = next(i for i, x in enumerate(b) if x > 0)
        end = next(i for i in range(j, len(b)) if b[i] < 0)
        need = Counter(b[j:end])
        priority = {69: (44, 96, 98), 96: (69, 71, 131)}[u]
        counts = []
        for word in data[label][f"{u}/{c}"]:
            ops = [x % 8 for x in bytes.fromhex(word)]
            assert all(x < 6 for x in ops) and ops[-1] >= 3
            last = max(i for i, x in enumerate(ops) if x < 3)

            def got(w):
                return Counter(priority[x - 3] for x in w if x >= 3)

            assert need <= got(ops) and not need <= got(ops[:last])
            counts.append(sum(x < 3 for x in ops))
        assert len(counts) == 4
        assert (counts[1] > 3) == (counts[2] > 3) == (h == 4)
        assert counts[3] == 3 * h // 2
        totals[h, tuple(counts)] += 1
    assert totals == {
        (2, (3, 3, 3, 3)): 129,
        (2, (2, 3, 3, 3)): 106,
        (4, (4, 5, 6, 6)): 14,
        (4, (3, 4, 5, 6)): 5,
    }
    print("Active counts at the new stops", totals)


def main():
    seen = [set(), set()]
    merged = []
    words = set()
    # Per rule: known hits and misses, then unseen hits and misses.
    targets = {
        "F": (785, 324, (785, 0, 0, 0), (785, 0, 0, 0)),
        "S": (787, 258, (787, 0, 0, 0), (785, 0, 2, 0)),
        "D": (785, 135, (785, 0, 0, 0), (785, 0, 0, 0)),
        "P": (74, 53, (72, 0, 2, 0), (72, 0, 2, 0)),
        "N": (254, 239, (76, 18, 152, 8), (76, 20, 155, 3)),
    }
    for name, obs in (
        ("F", R["read"]()),
        ("S", R["R"]["books"](False)),
        ("D", R["R"]["books"](True)),
        ("P", C["extra"]()),
        ("N", new()),
    ):
        sample = list(rows(obs))
        prior = len(words)
        words.update((k[:2], a, b) for _, k, a, b, h in sample)
        assert (len(sample), len(words) - prior) == targets[name][:2]
        merged.extend(sample)
        if name == "F":
            training(sample)
            signs(sample, ((4, 23), (4, 14, 15)))
        if name == "N":
            assert Counter(k[:2] for _, k, _, _, _ in sample) == {
                (69, 91): 61,
                (69, 82): 57,
                (69, 73): 47,
                (96, 69): 47,
                (96, 81): 42,
            }
            differences = [
                (label, k[:2], h, forecast(k, a, 1))
                for label, k, a, b, h in sample
                if forecast(k, a, 0) != forecast(k, a, 1)
            ]
            assert differences == [
                ("1100", (96, 81), 2, 2),
                ("2122", (69, 82), 4, 4),
                ("2212", (96, 81), 2, 2),
            ]
            interventions(sample)
        for alt in (0, 1):
            stats = [0, 0, 0, 0]
            for _, key, before, _, delta in sample:
                x = key, sum(before[-i] > 0 for i in TAPS[alt]) % 2
                if name == "F":
                    seen[alt].add(x)
                miss = forecast(key, before, alt) != delta
                stats[2 * int(x not in seen[alt]) + int(miss)] += 1
            assert tuple(stats) == targets[name][2 + alt]
            print(name, TAPS[alt], stats, flush=True)
    assert len(words) == 1009 and len(merged) == 2685
    signs(merged, ((10, 18, 34, 42), (10, 12, 20, 30, 39), (4, 5, 8, 20, 25, 30)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
