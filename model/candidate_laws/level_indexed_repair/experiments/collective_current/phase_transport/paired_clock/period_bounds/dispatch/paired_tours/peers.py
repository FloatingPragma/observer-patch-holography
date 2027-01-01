"""What one neighbour can establish from delivered N marks and acknowledgements."""

from gzip import decompress
from hashlib import sha256
from itertools import accumulate
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "check.py"))
N, W, P, Z = T["LAB"]["CREW"]
PAIR = run_path(str(HERE.parent / "exterior_clock/pair.py"))
MARKED = run_path(str(HERE.parent / "leaf_clock/marked.py"))
DIGEST = "f92679e8d219f990ddcb35b35323ca808ea119e516a8a87e5a1dcd7f459683a6"


def bracket(first, stamp, later, acknowledgement):
    # The acknowledgement proves a reply. The second stamp alone cannot.
    if acknowledgement != first or later != stamp + 1:
        return None
    left = (stamp - 2) // 14
    assert 2 + 14*left <= stamp < later <= 2 + 14*(left+1)
    return left


def from_leaf(x, word, observed):
    local = list(accumulate(observed["front"][1]))
    marks = local[1:]  # This worker already held lifetime receipt 1.
    cuts = MARKED["cuts"](x, word, marks)
    arrivals = MARKED["arrivals"](x, word, marks)
    assert len(cuts) == len(arrivals) == 4609
    answers = []
    if x in ("P", "Z"):
        for r in range(28 + (x == "Z"), 558, 264):
            m, upper = local[r-1:r+1]
            ack = observed["ack"][str(r+1)]
            j = bracket(r, m, upper, ack)
            assert j is not None
            assert bracket(r, m, upper, r-1) is None
            assert bracket(r, m, upper+1, ack) is None
            answers.append((r, m, upper, j))
    return cuts, arrivals, answers


def verify(side, peer, forecasts, observed, words):
    # Open both books only to score, matching the kth issue to the kth receipt.
    cuts, arrivals, anchors = forecasts
    door = T["LEAF"]["FIRST_DOOR"][side]
    inbound = T["LEAF"]["AT_N"][side]
    outgoing = (2, 0, 1)[side-1]
    n = bytes.fromhex(words[str(N)])
    leaf = bytes.fromhex(words[str(peer)])
    other_marks, local = (list(accumulate(row)) for row in observed["front"])
    receipts = [i for i, op in enumerate(leaf, 1) if op >= 3]
    issues = [i for i, op in enumerate(leaf, 1) if op == door]
    assert len(receipts) + 1 == len(local)
    payment, credit, last, booked = 0, 1, 0, 0
    for op in n:
        if op == outgoing:
            payment += 1
            assert local[payment] == credit
        if op < 3:
            continue
        credit += 1
        if op == inbound:
            booked = credit
            last += 1
        if credit > 2 and (credit-2) % 14 == 0:
            j = (credit-2)//14 - 1
            assert (cuts[j][1], arrivals[j]) == (issues[last-1], booked)
    assert last == len(issues) and payment == len(receipts)
    assert credit == len(other_marks) == 2 + 14*len(cuts)
    for r, m, upper, _ in anchors:
        assert leaf[receipts[r-2]] == door
        assert other_marks[m-1] < r == other_marks[upper-1]


def pair_check(words, who, anchors):
    w = bytes.fromhex(words[str(W)])
    leaf = bytes.fromhex(words[str(who)])
    receipts = [i for i, code in enumerate(leaf, 1) if code >= 3]
    past = [0] + [v for _, v in PAIR["decode"]((w, leaf), who)]
    for r, _, _, j in anchors:
        reply = receipts[r-2] + 1
        assert leaf[reply-1] == 2 and past[j] < reply <= past[j+1]


def check():
    raw = decompress((HERE / "peers.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    trials = json.loads(raw)
    assert trials["5/1"] == trials["6/-1"]
    count, confirms = 0, 0
    for order in ("AB", "BA"):
        original = T["archive"](order)
        for mount, both in trials.items():
            words = original[mount]["words"]
            for side, x in enumerate("WPZ", 1):
                who = T["LAB"]["CREW"][side]
                row = both[order][str(who)]
                # The decoder receives only one book, its stamps and sampled acks.
                result = from_leaf(x, bytes.fromhex(words[str(who)]),
                                   {"front": (None, row["front"][1]), "ack": row["ack"]})
                verify(side, who, result, row, words)
                if x in "PZ":
                    assert [a[-1] for a in result[2]] == [2, 24 if order == "AB" else 22, 44]
                    pair_check(words, who, result[2])
                count += len(result[0])
                confirms += len(result[2])
    assert (count, confirms) == (55308, 24)
    return count, confirms


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    print(check(), "matched paid endpoints and acknowledged brackets")
