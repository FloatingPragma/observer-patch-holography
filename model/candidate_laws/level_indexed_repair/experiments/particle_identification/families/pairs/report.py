"""Independent paid-word checks for the pentagon, hexagon and two timing experiments."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations_with_replacement, zip_longest
from pathlib import Path
import argparse
import gzip
import json

HERE = Path(__file__).resolve().parent


def decode(frames, rosters, totals):
    """Match every working issue to a same-frame receipt on the reciprocal contact."""
    history = []
    for frame in frames:
        sent, received, arrivals = Counter(), Counter(), defaultdict(list)
        for label, book in frame.items():
            u = int(label)
            roster = rosters[label]
            for word in bytes.fromhex(book):
                side = word % 8
                assert side < 6
                if side < 3:
                    v = roster["doors"][side]
                    sent[u, v, word // 8] += 1
                else:
                    v = roster["incoming"][side - 3]
                    received[v, u, word // 8] += 1
                    arrivals[u].append(v)
        terminal = Counter({k: n for k, n in sent.items() if k[1] // 2 % 257 == 139})
        assert all(n == 1 for n in sent.values())
        assert sent == received + terminal
        totals["matchedWorking"] += sum(received.values())
        totals["terminal"] += sum(terminal.values())
        history.append((sent, received, arrivals))
    return history


def first_conflict(pair, a, b):
    for depth, (p, x, y) in enumerate(zip_longest(pair, a, b), 1):
        seen = p[0] if p else Counter()
        forecast = (x[0] if x else Counter()) + (y[0] if y else Counter())
        if seen != forecast:
            return depth
    return None


def ring_state(excess, sectors):
    occupied = [
        u for u, amount in excess.items() if u // 2 in sectors for _ in range(amount)
    ]
    if len(occupied) != 2:
        return None
    a, b = occupied
    assert a % 2 == b % 2
    diff = (sectors[a // 2] - sectors[b // 2]) % len(sectors)
    return a % 2, min(diff, len(sectors) - diff)


def ring_results(groups, size):
    counts, stats, totals = Counter(), Counter(), Counter()
    attained, transitions, changes_by_corner = set(), Counter(), defaultdict(set)
    endings = Counter()
    predicted_depth = (
        {0: 1, 1: 5, 2: 3} if size == 5 else {0: 1, 1: None, 2: 3, 3: None}
    )
    for corner, group in groups.items():
        sectors = {h: i for i, h in enumerate(group["ring"])}
        assert len(sectors) == size
        traces = {
            key: decode(frames, group["rosters"], totals)
            for key, frames in group["trials"].items()
        }
        for sense in (-1, 1):
            for i, j in combinations_with_replacement(range(size), 2):
                trial = traces[f"{sense}/{i}/{j}"]
                first = first_conflict(
                    trial, traces[f"{sense}/{i}"], traces[f"{sense}/{j}"]
                )
                d = min(j - i, size - (j - i))
                assert first == predicted_depth[d]
                counts[d, first] += 1
                excess = Counter(2 * group["ring"][k] for k in (i, j))
                state = (0, d)
                attained.add(state)
                absorbed = 0
                for depth, (sent, received, _) in enumerate(trial, 1):
                    for (u, v, _mask), n in sent.items():
                        excess[u] -= n
                    for (_u, v, _mask), n in received.items():
                        excess[v] += n
                    absorbed += sum(sent.values()) - sum(received.values())
                    assert (
                        min(excess.values()) >= 0
                        and sum(excess.values()) + absorbed == 2
                    )
                    next_state = ring_state(excess, sectors)
                    if first and depth < first:
                        assert next_state == (depth % 2, d)
                    if state is not None and next_state is not None:
                        attained.add(next_state)
                        transitions[state, next_state] += 1
                        if state[1] != next_state[1]:
                            changes_by_corner[corner, sense].add(
                                (state[1], next_state[1])
                            )
                    if depth == first:
                        label = "one left" if next_state is None else str(next_state[1])
                        stats[d, label] += 1
                        if size == 5 and next_state is None:
                            assert (
                                sum(n for u, n in excess.items() if u // 2 in sectors)
                                == 1
                            )
                    state = next_state
                assert all(n == 0 for u, n in excess.items() if u // 2 in sectors)
                endings[absorbed] += 1
    result = dict(
        firstDivergence=[
            dict(separation=d, depth=t, cases=n) for (d, t), n in sorted(counts.items())
        ],
        books=dict(totals),
        terminalDebitsPerPair=dict(sorted(endings.items())),
    )
    if size == 5:
        assert set(counts.values()) == {120} and set(groups) == {
            str(i) for i in range(12)
        }
        for corner in groups:
            assert not changes_by_corner[corner, -1]
            assert changes_by_corner[corner, 1] == {(0, 2), (1, 2), (2, 1)}
        assert attained == {(0, 0), (0, 1), (0, 2), (1, 1), (1, 2)}
        component = {(0, 0)}
        while True:
            adjacent = {v for (u, v) in transitions if u in component}
            adjacent |= {u for (u, v) in transitions if v in component}
            if adjacent <= component:
                break
            component |= adjacent
        assert component == attained
        result.update(
            firstConflictOutcomes=[
                dict(
                    initial=d,
                    retainedSeparation=None if label == "one left" else int(label),
                    cases=n,
                )
                for (d, label), n in sorted(stats.items())
            ],
            conservedScalarDomain=sorted(attained),
            oneStepTransitions=[
                dict(start=a, end=b, cases=n)
                for (a, b), n in sorted(transitions.items())
            ],
            positiveSenseChanges=[[0, 2], [1, 2], [2, 1]],
            negativeSenseChanges=[],
        )
    return result


def joint_prefix(frames, rosters, anchor, receiver):
    a = b"".join(bytes.fromhex(f.get(str(anchor), "")) for f in frames)
    b = b"".join(bytes.fromhex(f.get(str(receiver), "")) for f in frames)
    side = rosters[str(anchor)]["doors"].index(receiver)
    a_cut = next(i for i, w in enumerate(a, 1) if w % 8 == side)
    b_cut = [i for i, w in enumerate(b, 1) if w % 8 >= 3][2]
    return a[:a_cut].hex(), b[:b_cut].hex()


def clocks(data, shortened):
    totals = Counter()
    rank_rows, joint = {}, {}
    returned = []
    target, anchor = data["receiver"], data["anchor"]
    assert (target, anchor) == (7, 0)
    pilots = [(len(path) - 1, path[-2]) for path in data["pilots"]]
    assert pilots == ([(1, 2), (3, 4)] if shortened else [(3, 2), (5, 4)])
    for key, frames in data["cases"].items():
        setting, mode, mask = key.split("/")
        rosters = data["rosters"][setting]
        priority = rosters[str(target)]["incoming"]
        assert priority == ([4, 2, 0] if setting == "0" else [0, 2, 4])
        history = decode(frames, rosters, totals)
        actual = [
            (t, p)
            for t, (_, _, events) in enumerate(history, 1)
            for p in events.get(target, [])
        ]
        expected = [v for bit, v in enumerate(pilots) if int(mask) & (1 << bit)]
        if mode in {"0", "2", "4"}:
            expected.append((int(mode) + 1, anchor))
        expected.sort(key=lambda row: (row[0], priority.index(row[1])))
        if shortened and mask == "2" and mode in {"0", "2"}:
            # Its source is shut, but 2 returns an earlier working payment by 7.
            for depth, u, v in [(4, 7, 2), (5, 2, 7)]:
                assert history[depth - 1][1][u, v, 0] == 1
            expected.append((5, 2))
            returned.append(key)
        assert actual == expected
        if mask == "3":
            rank_rows[f"{setting}/{mode}"] = [
                i for i, (_, p) in enumerate(actual, 1) if p == anchor
            ]
            if mode in {"0", "2", "4"}:
                a_word, b_word = joint_prefix(frames, rosters, anchor, target)
                assert a_word == ("0001" if mode == "0" else "000501")
                joint[f"{setting}/{mode}"] = a_word, b_word
    ranks = [
        [rank_rows[f"{setting}/{mode}"][0] for mode in ("0", "2", "4")]
        for setting in ("0", "1")
    ]
    assert ranks == ([[2, 3, 3], [1, 2, 3]] if shortened else [[1, 2, 3], [1, 1, 2]])
    for setting in ("0", "1"):
        assert len({joint[f"{setting}/{mode}"] for mode in ("0", "2", "4")}) == 3
    assert len(data["cases"]) == (40 if shortened else 56)
    return dict(
        settings=len(data["cases"]),
        pilots=pilots,
        localRankBothPilots=ranks,
        jointPrefixBothPilots=joint,
        otherBothPilotModes={
            k: v for k, v in rank_rows.items() if k.split("/")[1] not in {"0", "2", "4"}
        },
        closedPilotReturns=sorted(returned),
        books=dict(totals),
    )


def make_report():
    archives, hashes = {}, {}
    for name in ("flights", "timing", "calibrated", "hexagon"):
        raw = (HERE / f"{name}.json.gz").read_bytes()
        hashes[name] = sha256(raw).hexdigest()
        archives[name] = json.loads(gzip.decompress(raw))
    return dict(
        archiveSHA256=hashes,
        pentagons=ring_results(archives["flights"], 5),
        originalClock=clocks(archives["timing"], False),
        recalibratedClock=clocks(archives["calibrated"], True),
        hexagon=ring_results({"ordinary": archives["hexagon"]}, 6),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    output = HERE / "readings.json"
    record = json.dumps(make_report(), indent=2) + "\n"
    if args.write:
        output.write_text(record)
    assert output.read_text() == record
    print(
        "Verified pentagon and hexagon releases, both pilot calibrations, joint words and matched tickets."
    )
