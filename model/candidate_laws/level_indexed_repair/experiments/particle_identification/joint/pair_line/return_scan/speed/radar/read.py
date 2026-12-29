"""Replay the two outputs, their common emission and the first local return."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
speed = run_path(str(HERE.parent / "read.py"))
g = run_path(str(HERE / "guides.py"))
PILOT, SIDE = g["PILOT"], g["SIDE"]
W, V, K, B, J = PILOT
X, P = speed["X"], speed["P"]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def unpack(row):
    """An inert opening can omit an unused third outlet from its finite chart."""
    paid, heard = [], []
    for name, batches in row["words"].items():
        station = int(name)
        near, incoming = row["charts"][name]
        physical = speed["peers"](station)
        assert all(v is None or v == w for v, w in zip(near, physical, strict=True))
        for visit, raw in batches:
            for word in bytes.fromhex(raw):
                assert 0 <= word < 6
                if word < 3:
                    assert near[word] is not None
                    paid.append((visit, station, near[word]))
                else:
                    donor = incoming[word - 3]
                    assert donor in physical
                    heard.append((visit, donor, station))
    assert Counter(paid) == Counter(heard)
    return paid, heard


def pilot(source):
    if source == "blocked":
        return [W, V, K]
    path = list(PILOT)
    if source == "side":
        path = [W, V, K, SIDE, K, B, J]
    if source in ("mirror", "miss"):
        path.append(X)
        if source == "miss":
            return path
        path.append(J)
    return path + list(P[1:])


def read():
    rows = load(HERE / "books.json.gz")
    old = load(HERE.parent / "books.json.gz")
    comparison = {}
    for key, row in rows.items():
        a, timer_length, source, mode, priority = key.split("/")
        length = int(timer_length)
        timer = g[f"T{length}"]
        assert set(timer) & (set(PILOT) | set(P) | {SIDE, X}) == {W}
        routes = []
        if mode in ("both", "timer"):
            routes.append(timer)
        if mode in ("both", "pilot"):
            routes.append(pilot(source))
        successful = [r for r in routes if r[-1] == W]
        first = min([len(r) - 1 for r in successful], default=100)
        paid, heard = unpack(row)
        assert row["optical"] == f"{a}/" + (
            "diverted" if source == "miss" else "caught"
        )
        assert row["initial"][str(J)] == row["initial"][str(W)] == ""
        assert (len(row["initial"][str(X)]) // 2) == (source != "miss")
        # Each interval entry below is an audit of same-service payments. The
        # physical comparison uses only the ordered words and door chart at W.
        expected = [
            (t, u, v)
            for r in routes
            for t, (u, v) in enumerate(zip(r, r[1:]), 1)
            if t <= first
        ]
        offset = min((t for t, _, _ in paid), default=0) - 1
        assert Counter((t - offset, u, v) for t, u, v in paid) == Counter(expected)
        wpage = [
            (t, word)
            for t, s in row["words"].get(str(W), [])
            for word in bytes.fromhex(s)
        ]
        if not routes:
            assert not wpage
            continue
        near, inc = row["charts"][str(W)]
        n = len(routes)
        assert [near[b] for _, b in wpage[:n]] == [r[1] for r in routes]
        assert len({t for t, _ in wpage[:n]}) == 1
        arrivals = [inc[b - 3] for _, b in wpage[n:]]
        predicted = [r[-2] for r in successful if len(r) - 1 == first]
        assert arrivals == [u for u in inc if u in predicted]
        assert len(set(t for t, _ in wpage[n:])) <= 1
        comparison[key] = arrivals
        # On each single pilot, verify the exact post-J bilateral paid tickets
        # against the original weighed-catch experiment, including its inlet at W.
        if mode == "pilot" and source in ("direct", "mirror", "side"):
            # B's own issue to J and receipt from J bound the exact launch.
            # The same two local events bracket the additional X visit only
            # when the probe reaches J before taking the two-payment detour.
            outgoing = next(t for t, u, v in paid if (u, v) == (B, J))
            returned = next(t for t, u, v in heard if (u, v) == (J, B))
            between = [(u, v) for t, u, v in paid if outgoing < t < returned]
            if source == "mirror":
                assert set(between) == {(J, X), (X, J)}
            else:
                assert not between
            assert all(v != B for t, u, v in heard if outgoing <= t < returned)
            assert all(u != B for t, u, v in paid if outgoing < t <= returned)
            original = old[
                f"{a}/matched/0/{'return' if source == 'mirror' else 'direct'}/0"
            ]
            _, old_heard = speed["unpack"](original)
            for u, v in zip(P, P[1:]):

                def last_ticket(arm, transfers):
                    t = max(t for t, pay, take in transfers if (pay, take) == (u, v))

                    def word(station, send):
                        chart = arm["charts"][str(station)][0 if send else 1]
                        want = chart.index(v if send else u) + (0 if send else 3)
                        page = [
                            bytes.fromhex(raw)
                            for visit, raw in arm["words"][str(station)]
                            if visit == t
                        ]
                        assert len(page) == 1 and want in page[0]
                        return want

                    return [word(u, True), word(v, False)]

                assert last_ticket(row, heard) == last_ticket(original, old_heard)
    assert len(rows) == 42
    for a in ("-1", "1"):
        for length in (16, 18):
            H = g[f"T{length}"][-2]
            S = P[-2]
            for q in ("0", "1"):

                def get(s):
                    return comparison[f"{a}/{length}/{s}/both/{q}"]

                assert get("mirror") == get("side")
                if length == 16:
                    assert set(get("direct")) == {S, H} and get("mirror") == [H]
                else:
                    assert get("direct") == [S] and set(get("mirror")) == {S, H}
            for s in ("direct", "mirror", "side"):
                a0 = comparison[f"{a}/{length}/{s}/both/0"]
                a1 = comparison[f"{a}/{length}/{s}/both/1"]
                assert a1 == a0[::-1]
    print(
        "42 radar races and controls verified. W encloses 16 or 18 payments on one pilot."
    )
    print(
        "At timer 16 direct ties and mirror loses. At timer 18 direct wins and mirror ties."
    )
    print(
        "Moving the two-payment delay upstream of J reproduces both mirror comparisons."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    read()
