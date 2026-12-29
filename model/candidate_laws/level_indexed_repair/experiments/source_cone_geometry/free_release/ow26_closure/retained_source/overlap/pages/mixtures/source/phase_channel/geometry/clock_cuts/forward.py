"""Check the cut premises for ordinary forwarding of a right-hand date to Z or W."""

import gzip
import json
from collections import Counter
from pathlib import Path


def check(case):
    setup, shots = case["setup"], case["shots"]
    homes = setup["homes"]
    receivers = [
        i for i, h in enumerate(homes) if str(h).endswith(("364096", "364125"))
    ]
    assert len(receivers) == 2
    right_clocks = set(setup["groups"][1])
    clock_origins = set(setup["dated"])
    assert right_clocks.isdisjoint(clock_origins)
    base = shots["00/00"]["continuation"]
    counts = Counter(base["mask"][:-1])
    assert set(counts) == {0, 31} and all(
        a | b in (0, 31) for a in counts for b in counts
    )
    for name, shot in shots.items():
        assert shot["continuation"] == base
        cut = shot["observed"]
        for i, mask in enumerate(base["mask"][:-1]):
            occupied = {j for j, author in enumerate(cut["page"][i]) if author}
            assert occupied == ({0, 7} if mask == 31 else set())
            if i in receivers or homes[i] in right_clocks:
                assert mask == 31
        left = int(name[0]) + int(name[3])
        example = ("10" if left else "00") + "/" + ("10" if left == 2 else "00")
        ref = shots[example]["observed"]
        for field in ("known", "front", "direct", "first", "offer", "ack"):
            assert cut[field] == ref[field]
        for i, h in enumerate(homes):
            if h not in right_clocks:
                assert cut["credit"][i] == ref["credit"][i]
            if i in receivers:
                assert cut["page"][i] == ref["page"][i]
                assert cut["journals"][i] == ref["journals"][i]
    return counts[0], counts[31]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = json.loads(
        gzip.decompress(Path(__file__).with_name("cuts.json.gz").read_bytes())
    )
    for width, case in data.items():
        empty, full = check(case)
        print(
            f"Collar {width}: {empty} empty masks, {full} saturated; Z and W have occupied slots 0 and 7."
        )
