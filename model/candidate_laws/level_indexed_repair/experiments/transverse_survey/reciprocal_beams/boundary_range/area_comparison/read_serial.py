"""Verify the local primers and both possible ancestries of all 4096 receipts."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from read_pilots import (  # noqa: E402
    CALLER,
    after_source,
    book,
    constraints,
    incidence,
    load,
    maximum_product,
    source_prefix,
    traces,
)  # noqa: E402

ARMS = {26: 13, 30: 51}
CONFIGS = {"both": (26, 30), "left": (26,), "right": (30,)}
N = 16


def verify_preparation(st, raw, active):
    words = book(raw["prep"])
    if any(words.values()):
        rows, _, _, sent, got, _, _ = incidence(st, words)
        assert sent.keys() == got.keys()
        marks = set(map(tuple, raw["prepMarks"]))
        assert len(marks) == len(sent) == len(raw["prepMarks"])
        for t, j in sent.items():
            h, entry = rows[j][:2]
            assert (h, entry - 1) in marks and h in active
            assert rows[got[t]][0] not in active
    else:
        assert not raw["prepMarks"]
    restored = after_source(st, words)
    for n, f in ARMS.items():
        if n in active:
            for h, target in ((n, f), (f, n)):
                assert restored[h]["near"][restored[h]["hand"]] == target
    return restored


def run():
    raw = load(HERE / "serial-books.json.gz")
    outcomes = Counter()
    examples = {}
    for seed in (1501, 1502):
        src, cold = source_prefix(seed)
        for mask in range(16):
            st = after_source(cold, book(src[str(mask)]["words"]))
            record = raw[f"{seed}/{mask}"]
            assert set(record) == set(CONFIGS)
            combined = {}
            for cfg, near in CONFIGS.items():
                pair = record[cfg]
                assert pair["early"]["prep"] == pair["late"]["prep"]
                assert pair["early"]["prepMarks"] == pair["late"]["prepMarks"]
                active = {*near, *(ARMS[n] for n in near)}
                pre = verify_preparation(st, pair["early"], active)
                e_raw, early, e_marks = traces(pre, pair["early"], active)
                l_raw, late, l_marks = traces(pre, pair["late"], active)
                assert e_raw == l_raw and e_marks == l_marks
                assert e_marks == Counter(
                    {**{n: N for n in near}, **{ARMS[n]: 2 * N for n in near}}
                )
                assert len(early) == N * len(near) == len(late)
                assert sum((b & 7) < 3 for b in e_raw) == 3 * N
                for j, (e, pilot_return) in enumerate(zip(early, late, strict=True)):
                    n = e["homes"][1]
                    assert e["homes"] == [CALLER, n, ARMS[n], n, CALLER] and n in near
                    assert pilot_return["homes"] == [n, CALLER] and pilot_return["kind"] == "pilot"
                    assert (
                        e["received"] == pilot_return["received"]
                        and e["tickets"][-1] == pilot_return["tickets"][-1]
                    )
                    assert e["received"][2] == e["issued"][2] + 1
                    if j:
                        assert early[j - 1]["received"][2] == e["issued"][2]
                assert Counter(e["homes"][1] for e in early) == Counter(
                    {n: N for n in near}
                )
                # With the conserved one-unit supply verified by traces(), each
                # active caller/relay finishes with its ready door restored.
                for trial in pair.values():
                    end = after_source(pre, book(trial["words"]))
                    assert all(
                        end[h]["hand"] == pre[h]["hand"] for h in {*active, CALLER}
                    )
                limits = constraints(early)
                for limb, val in limits.items():
                    combined[limb] = min(combined.get(limb, val), val)
                if cfg == "both":
                    assert limits[N, N] == 2 * N + 1
                    assert maximum_product(limits) == (
                        (1 + Q(1, 2 * N)) ** 2,
                        1 + Q(1, 2 * N),
                        1 + Q(1, 2 * N),
                    )
                else:
                    target = (N, 0) if cfg == "left" else (0, N)
                    assert limits[target] == N + 1
                if seed == 1502 and mask == 0:
                    examples[cfg] = dict(
                        firstEcho=early[0],
                        lastEcho=early[-1],
                        controlFirst=late[0],
                        callerOpen=pre[CALLER]["credit"],
                        callerClose=early[-1]["received"][2],
                        events=len(early),
                    )
                outcomes[cfg] += len(early)
            prod, x, y = maximum_product(combined)
            assert prod / 8 == Q(1089, 8192) and x == y == Q(33, 32)
    assert len(raw) == 32
    return dict(
        earlyTrueEchoes=dict(outcomes),
        latePilotReturns=dict(outcomes),
        sourcePreparations=32,
        turns=N,
        finiteAreaUpperBoundInSquaredLightCredits="1089/8192",
        stationaryRepeatLimit="1/8",
        exampleAt1502Mask0=examples,
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    if not __debug__:
        p.error("Enable assertions")
    content = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    dest = HERE / "serial-readings.json"
    if args.record:
        dest.write_text(content)
    assert dest.read_text() == content
    print(
        "Serial ancestry, one-clock inequalities and repeated-turn premises verified."
    )
