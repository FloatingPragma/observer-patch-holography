"""Match exact positive credit round trips from the two published local books."""

from bisect import bisect_left
from collections import Counter, defaultdict
from dataclasses import dataclass
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RADAR = HERE.parents[2] / "particle_identification/propagation/ordinary_front/radar"
PLAN = "86a396e60a1bfa75c92486160334ce7320d91ab85f3dc390b347b940a344cc77"
WHOLE_PLAN = "2b22fe960e2f21e758acb5c2f583c70deef85005750aaf39496ad5bf86741550"


@dataclass(frozen=True)
class Trip:
    issued: int
    heard: int
    back: int
    incoming: tuple

    @property
    def duration(self):
        return self.back - self.issued

    def dates(self):
        return [self.issued, self.heard, self.back]


def decode(endpoint):
    received = []
    issued = defaultdict(list)
    for word in bytes.fromhex(endpoint["words"]):
        port = word % 8
        assert port < 6
        if port < 3:
            issued[len(received)].append(endpoint["ports"][port])
        else:
            received.append(endpoint["slots"][port - 3])
    front = endpoint["peer"]
    assert len(received) == len(front) and front == sorted(front)
    return received, issued, front


def match(endpoints):
    callers, sent, at_source = decode(endpoints["S"])
    mirrors, replies, at_target = decode(endpoints["T"])
    trips = []
    for i in range(1, len(at_source) + 1):
        j = bisect_left(at_target, i)
        if j == len(at_target) or at_target[j] != i:
            continue
        k = bisect_left(at_source, j + 1)
        if k == len(at_source) or at_source[k] != j + 1:
            continue
        assert sent[i] and replies[j + 1] and None not in (mirrors[j], callers[k])
        trips.append(Trip(i, j + 1, k + 1, (mirrors[j], callers[k])))
    assert all(a.heard < b.heard and a.back < b.back for a, b in zip(trips, trips[1:]))
    return trips


def drop(trips, same_doors=False):
    pairs = (
        (a, b)
        for a, b in combinations(trips, 2)
        if not same_doors or a.incoming == b.incoming
    )
    largest = max(
        pairs, key=lambda pair: pair[0].duration - pair[1].duration, default=None
    )
    if largest is None:
        return None
    a, b = largest
    return dict(
        earlier=a.dates(),
        later=b.dates(),
        door_pair=a.incoming if same_doors else None,
        minimum_delay_drop=a.duration - b.duration - 1,
    )


def archive(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def repeated_payer_pairs(trips):
    counts = Counter(t.incoming for t in trips)
    return sum(n * (n - 1) // 2 for n in counts.values())


def remeasure(data=None):
    if data is None:
        data = archive(RADAR / "books.json.gz")
    report = {}
    for name, row in data["rows"].items():
        marked, erased = (row["shots"][k]["endpoints"] for k in ("marked", "erased"))
        trips = match(marked)
        assert trips == match(erased)
        for h in ("S", "T"):
            left, right = marked[h], erased[h]
            assert all(
                left[key] == right[key]
                for key in ("name", "ports", "slots", "service", "peer")
            )
            original = bytes.fromhex(left["words"])
            silenced = bytes.fromhex(right["words"])
            assert (
                original != silenced
                and bytes(w & ~(row["bit"] << 3) for w in original) == silenced
            )
        late = trips[len(trips) // 2 :]
        report[name] = dict(
            exact_trips=len(trips),
            first=trips[0].dates() if trips else None,
            last=trips[-1].dates() if trips else None,
            repeated_payer_pairs=repeated_payer_pairs(trips),
            whole=drop(trips),
            same_doors=drop(trips, True),
            late_count=len(late),
            late_repeated_payer_pairs=repeated_payer_pairs(late),
            late=drop(late),
            late_same_doors=drop(late, True),
        )
    return report


def all_reports():
    assert sha256((HERE / "WHOLE_PLAN.md").read_bytes()).hexdigest() == WHOLE_PLAN
    held = archive(HERE / "whole-books.json.gz")
    assert (held["plan"], held["seed"], held["stock"], held["placement"]) == (
        WHOLE_PLAN,
        1477,
        4,
        1,
    )
    assert set(held["levels"]) == {"0", "1", "2", "3"}
    enrolled = set()
    for label, meta in held["levels"].items():
        assert (
            meta["faces"] == 20 * 4 ** int(label)
            and meta["registers"] == 2 * meta["faces"]
        )
        assert meta["reachable"] == meta["working"]
        assert meta["issues"] == meta["receipts"] + meta["collected"]
        depths = {meta["maxOddDepth"]}
        if meta["depthFiveCandidates"]:
            depths.add(5)
        for d in depths:
            key = f"L{label}/depth-{d}"
            enrolled.add(key)
            row = held["rows"][key]
            assert row["bit"] == 1 and row["depth"] == d
            assert row["shots"]["marked"]["endpoints"]["S"]["name"] == meta["source"]
    assert set(held["rows"]) == enrolled
    whole = remeasure(held)
    bounded = remeasure()
    assert set(bounded) == {"near", "far"}
    return {"bounded_202": bounded, "whole_spheres": whole}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    print(json.dumps(all_reports(), indent=2))
