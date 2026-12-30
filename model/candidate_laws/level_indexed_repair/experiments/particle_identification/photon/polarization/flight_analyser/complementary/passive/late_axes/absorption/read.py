"""Check the original receiver tickets against the independent target work assays."""
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent
MASKS = (1, 2, 4, 8, 14, 13, 11, 7)
PAIRS = (3, 12, 5, 10, 9, 6)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def contact(row, chart):
    u, v, out, inc, debit, credit = row
    assert (out & 7) < 3 and (inc & 7) in (3, 4, 5) and out >> 3 == inc >> 3
    assert chart[str(u)][0][out & 7] == v and chart[str(v)][1][(inc & 7) - 3] == u
    assert debit >= 1 and credit >= 1


def inspect(job, w, chart):
    before = bytes.fromhex(job["before"])
    after = bytes.fromhex(job["after"])
    assert len(before) <= 1 and all((b & 7) >= 3 for b in before)
    cost = len(job["sales"])
    assert after == before + bytes(row[2] for row in job["sales"])
    assert {int(u) for u in job["payee_books"]} == {row[1] for row in job["sales"]}
    for d, row in enumerate(job["sales"], 1):
        contact(row, chart)
        u, v, _, inc, debit, credit = row
        assert u == w and debit == d
        paid = bytes.fromhex(job["payee_books"][str(v)])
        assert paid[-1] == inc and sum((word & 7) >= 3 for word in paid) == credit
    return cost


def verify(level, native, original):
    science = original["science"]
    relay, catcher, witness = science[2], science[-2], science[-1]
    chart, arms = native["chart"], native["trials"]
    assert [inspect(j, witness, chart) for j in native["scale"]] == [0, 1, 2]
    assert len(arms) == 72
    for s, mode in product(MASKS, ("blank", "stop", "dark")):
        j = arms[f"{s}/9/{mode}"]
        assert inspect(j, witness, chart) == int(mode == "blank")
        assert j["before"] == original["arms"][f"{s}/9/12/{mode}"]["books"].get(str(witness), "")
    summary = {}
    for m in PAIRS:
        groups = [defaultdict(Counter) for _ in range(3)]
        for s in MASKS:
            j = arms[f"{s}/{m}/open"]
            run = original["arms"][f"{s}/{m}/12/open"]
            old = run["books"]
            assert inspect(j, witness, chart) == 1
            assert old[str(witness)] == j["before"]
            w_word, = bytes.fromhex(j["before"])
            tube = bytes.fromhex(old[str(catcher)])
            reference, input_word, output_word = tube
            assert reference >> 3 == 12 and (reference & 7) != (input_word & 7)
            assert (output_word & 7) < 3 and chart[str(catcher)][0][output_word & 7] == witness
            assert chart[str(witness)][1][(w_word & 7) - 3] == catcher
            assert w_word >> 3 == output_word >> 3 == ((input_word >> 3) | 12)
            response = {2: 1, 3: 0, 4: -1}[(input_word >> 3).bit_count()]
            # The same unit crosses this in-flight relay twice. Its two
            # local credits straddle a debit for every polarization input.
            r = bytes.fromhex(old[str(relay)])
            assert [(b & 7) >= 3 for b in r] == [True, False, True, False]
            bits = [b & 7 for b in r]
            assert bits == [b & 7 for b in bytes.fromhex(original["arms"]["1/3/12/open"]["books"][str(relay)])]
            for table, obs in zip(groups, (1, w_word, [w_word, j["pages"], j["clock"]]), strict=True):
                table[json.dumps(obs)][response] += 1
        summary[m] = [sum(max(c.values()) for c in g.values()) for g in groups]
        assert summary[m] == [4, 8 if m == 12 else 4, 8 if level == "1" or m in (3, 12) else 7]
    control = native["substitute"]
    last, substitute = control["last"], control["job"]
    contact(last, chart)
    assert last[:2] == [catcher, witness] and last[2] >> 3 == 15
    assert inspect(substitute, witness, chart) == 1
    assert not substitute["pages"]
    assert substitute["before"] == bytes([last[3]]).hex()
    for s in MASKS:
        actual = arms[f"{s}/3/open"]
        assert all(substitute[key] == actual[key] for key in ("before", "after", "sales"))
        assert (substitute["clock"] == actual["clock"]) == (level == "202")
        assert actual["pages"] != substitute["pages"]
    print(f"Level {level}: 48/48 supplied one task; dark/stop zero, blank one, standards 0/1/2. "
          f"Best preceding optical answers out of eight (tasks, receipt, with pages): {summary}.")


def main():
    jobs, old = load(HERE / "jobs.json.gz"), load(HERE.parent / "books.json.gz")
    assert set(jobs) == set(old) == {"1", "202"}
    for level, native in jobs.items():
        verify(level, native, old[level])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
