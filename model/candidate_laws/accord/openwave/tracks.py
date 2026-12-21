"""Track each opening load in observer 0's delivered Accord journals."""

from collections import defaultdict
import gzip
from hashlib import sha256
import json
from math import fsum, isclose, log
from pathlib import Path

from .. import audit, axes, runner

RECEIPT = Path(__file__).with_suffix(".json")


def endpoint(page, version):
    """The contact at a one-based local question number and this home's side."""
    row = page["records"][version - 1]
    homes = [s // 12 for s in row["seam"]]
    side = homes.index(page["home"])
    assert homes[0] != homes[1] and row["version"][side] == version
    return row, side, homes[1 - side]


def read(book, gates, initial):
    """Check both reports and score the control which never moves memory."""
    fixed, live = {}, set()
    for page, state in zip(book, initial, strict=True):
        home, load, tick = page["home"], page["load"], 0
        for version in range(1, len(page["records"]) + 1):
            row, s, peer = endpoint(page, version)
            assert row == book[peer]["records"][row["version"][1 - s] - 1]
            assert row["before"][s] == load
            if load != 1:
                live.add((home, version))
            answer = row["mark"][s]
            tick += answer
            assert tick == row["tick"][s]
            before, after = row["before"], row["after"]
            if all(row["mark"]):
                assert sum(before) == sum(after) and abs(after[0] - after[1]) <= 1
            else:
                assert before == after
            load = after[s]
            state, p = axes.mark(gates, state, row["axis"][s], answer)
            fixed[home, version] = float(p)
        assert tick == page["final"]["tick"] and load == page["final"]["load"] == 1
    return fixed, live


def trace(book, gates, initial, fixed, live, swap_like=False):
    """Walk directly from each sender to its recipient's next local question."""
    tracks, scored = [], {}
    meetings, like = defaultdict(list), set()
    arrivals = set()
    holds = 0
    for page in book:
        origin = h = page["home"]
        load = page["load"]
        assert load in (0, 2)
        path = [h]
        version = 1
        state = initial[origin]
        keys = []
        ticks = 0
        while True:
            key = (h, version)
            assert key in live and key not in scored
            keys.append(key)
            row, s, peer = endpoint(book[h], version)
            assert row["before"][s] == load
            axis, answer = row["axis"][s], row["mark"][s]
            ticks += answer
            state, p = axes.mark(gates, state, axis, answer)
            _, q = axes.mark(gates, initial[origin], axis, answer)
            scored[key] = (log(p / fixed[key]), log(p / q))
            cross = False
            if all(row["mark"]):
                other = row["before"][1 - s]
                contact = (tuple(row["seam"]), tuple(row["version"]))
                if other == 2 - load:
                    assert row["after"] == [1, 1]
                    meetings[contact].append((s, origin))
                    break
                if other == load:
                    assert row["before"] == row["after"]
                    like.add(contact)
                    cross = swap_like
                elif row["after"][s] == load:
                    holds += 1
                else:
                    assert other == 1 and row["after"][1 - s] == load
                    cross = True
            if cross:
                h = peer
                path.append(h)
                version = row["version"][1 - s] + 1
                arrivals.add((h, version))
            else:
                version += 1
        tracks.append(
            dict(
                origin=origin,
                sign=load - 1,
                path=path,
                moves=len(path) - 1,
                questions=len(keys),
                ticks=ticks,
                end=dict(home=h, version=version, tick=row["tick"][s]),
                log_vs_fixed=fsum(scored[k][0] for k in keys),
                log_vs_reset=fsum(scored[k][1] for k in keys),
            )
        )
    assert scored.keys() == live
    pairs = []
    for (seam, version), ends in sorted(meetings.items()):
        assert sorted(s for s, _ in ends) == [0, 1]
        origins = [o for _, o in sorted(ends)]
        assert sum(tracks[o]["sign"] for o in origins) == 0
        pairs.append(dict(seam=list(seam), version=list(version), origins=origins))
    return tracks, pairs, scored, len(like), holds, arrivals


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    raw = gzip.decompress((audit.HERE / "observer0.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == audit.PIN
    data = json.loads(raw)
    assert (data["law"], data["level"], data["observer"]) == ("accord", 0, 0)
    book = data["result"]["delivered"]
    assert [p["home"] for p in book] == list(range(20))
    assert book[0]["records"] == data["result"]["records"]
    gates = runner.gates()
    initial = [runner.sector(p["j"], p["cost"] > 2)[2] for p in book]
    args = (book, gates, initial, *read(book, gates, initial))
    tracks, meetings, scores, like, holds, arrivals = trace(*args)
    # Equal-sign contacts leave the loads unchanged. Exchange the memories
    # there as well in the alternative and score the same endpoint reports.
    alternative, other_meetings, other, _, _, _ = trace(*args, swap_like=True)
    assert scores.keys() == other.keys()
    assert len(meetings) == len(other_meetings) == 10
    moves = sum(t["moves"] for t in tracks)
    longest = max(tracks, key=lambda t: t["moves"])
    assert (moves, holds, like) == (59, 63, 15)
    assert len(arrivals) == moves
    assert (longest["origin"], longest["moves"]) == (6, 27)
    assert longest["log_vs_reset"] > 0 > tracks[4]["log_vs_reset"]
    return dict(
        seed=data["seed"],
        pin=audit.PIN,
        longest=longest["origin"],
        counts=dict(
            openings=len(tracks),
            questions=len(scores),
            ticks=sum(t["ticks"] for t in tracks),
            moves=moves,
            holds=holds,
            like=like,
            strict=len(meetings),
        ),
        pooled=dict(
            log_vs_fixed=fsum(x[0] for x in scores.values()),
            log_vs_reset=fsum(x[1] for x in scores.values()),
            log_vs_swap_like=fsum(scores[k][0] - other[k][0] for k in scores),
            changed_paths=sum(
                t["path"] != c["path"] for t, c in zip(tracks, alternative, strict=True)
            ),
        ),
        first_after_move=dict(
            questions=len(arrivals),
            log_vs_fixed=fsum(scores[k][0] for k in arrivals),
            log_vs_reset=fsum(scores[k][1] for k in arrivals),
            log_vs_swap_like=fsum(scores[k][0] - other[k][0] for k in arrivals),
        ),
        meetings=meetings,
        tracks=tracks,
    )


def verify():
    actual = collect()
    expected = json.loads(RECEIPT.read_text(encoding="utf-8"))

    def groups(data):
        return [data["pooled"], data["first_after_move"], *data["tracks"]]

    for x, y in zip(groups(actual), groups(expected), strict=True):
        for key in x:
            if key.startswith("log_vs_"):
                assert isclose(x[key], y[key], abs_tol=1e-9, rel_tol=0)
                y[key] = x[key]
    if actual != expected:
        raise ValueError("Accord track receipt changed")
    return actual


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
