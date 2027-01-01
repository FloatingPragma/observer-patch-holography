"""Check the delayed command directly from the local payment books."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import pairwise, product
import json
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CAL = run_path(str(HERE.parents[1] / "check.py"))
Q = CAL["Q"]
W = run_path(str(HERE / "wires.py"))
J, D, X, Y, U, V, ACK, SHORT, LONG = (
    W[k] for k in ("J", "D", "X", "Y", "U", "V", "ACK", "SHORT", "LONG")
)
DIGEST = {
    5: "f3c8d84af5f5d5e078f18fe79f01c4ab7bd0f95e5f3a2b61ae316ef07265adac",
    6: "bbb24964f923abc2af7d8142e39fa26550b0a9f93e58fbae402bb79522e50a4a",
}
TEMPLATE = CAL["R"]["D"]["template"]()
EXPAND = {3: 15, 5: 23, 7: 31}


def match(words, chart, start):
    """Match the nth payment on each directed contact, checking both ends."""
    sends, receipts = defaultdict(list), defaultdict(list)
    born = {}
    for u, word in words.items():
        near, priority = chart[u]
        mask = start.get(u, 0)
        door = None
        credit = 0
        for i, x in enumerate(word):
            payload, slot = divmod(x, 8)
            assert slot < 6
            if slot < 3:
                assert (door is None or slot == door) and payload == mask
                door = (slot + 1) % 3
                sends[u, near[slot]].append(i)
            else:
                credit += 1
                if mask | payload != mask and (mask | payload).bit_count() == 2:
                    born[u, i] = (mask | payload, u, credit)
                mask |= payload
                receipts[priority[slot - 3], u].append(i)
    assert sends.keys() == receipts.keys()
    source = {}
    for (u, v), indices in sends.items():
        for i, j in zip(indices, receipts[u, v], strict=True):
            assert words[u][i] // 8 == words[v][j] // 8
            source[v, j] = u, i
    # Check the partial order using only book order and issue before receipt.
    visiting, pages = set(), {}

    def visit(event):
        if event in pages:
            return
        assert event not in visiting
        visiting.add(event)
        u, i = event
        if i:
            visit((u, i - 1))
        # As in service.c, take the new local page before filling empty
        # positions from the issuer. Name its author by physical address.
        local = dict(pages[u, i - 1]) if i else {}
        if event in born:
            label, author, credit = born[event]
            assert label not in local
            local[label] = (author, credit)
        if event in source:
            visit(source[event])
            for label, stamp in pages[source[event]].items():
                local.setdefault(label, stamp)
        visiting.remove(event)
        pages[event] = local

    for u, word in words.items():
        visit((u, len(word) - 1))
    return source, pages


def request(words, source, short):
    """Follow actual payments forward to the detector and back from J."""

    def follow(path, i):
        for u, v in pairwise(path):
            assert source[v, 0] == (u, i)
            i = 1

    assert [x % 8 >= 3 for x in words[J]] == [True, True, False, True, False]
    # ACK[1] previously sent a sign to J, then receives J's return.
    assert source[ACK[1], 2] == (J, 2)
    follow(ACK[1:], 3)
    assert words[D][0] // 8 == (words[J][0] // 8 | words[J][1] // 8)
    follow(LONG, 1)
    if short:
        follow(SHORT, 3)
        assert source[ACK[-2], 2] == (D, 2)
    else:
        assert X not in words
    assert len(words[D]) == (5 if short else 2)
    outlet, payer, other, burst = (X, U, V, 5) if short else (Y, V, U, 4)
    # Two payments from the selected outlet. Payer first pays its partner.
    assert source[payer, 1] == (outlet, 1)
    assert source[payer, 2] == (outlet, 4)
    assert source[other, 1] == (payer, 3)
    assert source[outlet, burst + 1] == (payer, 4)
    # At the junction of the two branches only the first receipt is forwarded
    # towards J. Trace each hop back to the selected outlet's issue.
    u, i = source[J, 3]
    while u != outlet:
        assert i >= 1 and (u, i - 1) in source
        u, i = source[u, i - 1]
    assert i == burst + 2
    assert words[J][3] // 8 == words[payer][4] // 8


def sign(x):
    return -1 if x // 8 in (7, 31) else 1


def adaptive(trials, old):
    """For either choice every prefix has the same conditional product law."""
    for axis, minus, turn, early in product(
        CAL["ENROLLED"], range(2), range(2), range(4)
    ):
        pool = list(Q["enroll"](axis, minus))
        for k in (early, early + 4):
            answers = Counter()
            forecast = Counter()
            for v, first in pool:
                a, b, c = trials[f"{v}{first}{turn}", str(k)]
                answers[a, b, a * b * c] += 1
                forecast[old[v, first, turn][k]] += 1
            for a, b, t in product((-1, 1), repeat=3):
                assert 4 * answers[a, b, t] == forecast[t]
    balanced = 2 * list(Q["enroll"](1)) + list(Q["enroll"](0))
    assert len(balanced) == 96
    for turn in range(2):

        def plus(k):
            return sum(
                prod(trials[f"{v}{first}{turn}", k]) > 0 for v, first in balanced
            )

        assert [plus(k) for k in ("0", "4", "sharedZ", "sharedM")] == [
            48,
            48 + 24 * turn,
            60,
            48,
        ]
        for policy in product(("0", "4"), repeat=4):
            hits = 0
            for v, first in balanced:
                tag = f"{v}{first}{turn}"
                a, b, _ = trials[tag, "0"]
                k = policy[2 * (a < 0) + (b < 0)]
                hits += prod(trials[tag, k]) > 0
            assert hits == 48 + 6 * turn * policy.count("4")


def check(width, old):
    raw = decompress((HERE / f"books{width}.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST[width]
    lab = json.loads(raw)
    assert lab["mount"] == [width, 1 if width == 5 else -1]
    chart = {int(h): v for h, v in lab["chart"].items()}
    starts = [
        {
            c[k]: EXPAND[m] if protected and i == 2 else m
            for i, c in enumerate(lab["cells"])
            for k, (_, m, _) in TEMPLATE.items()
        }
        for protected in (False, True)
    ]
    assert len(starts[1]) == 39
    public, trials, report, errors = {}, {}, {}, Counter()
    first_reading = {}
    assert set(lab["trials"]) == {tag for tag, _, _ in Q["programs"]()}
    for tag, frames in lab["trials"].items():
        assert set(frames) == set("01234567") | {"sharedZ", "sharedM", "cut"}
        for k, frame in frames.items():
            words = {int(u): bytes.fromhex(s) for u, s in frame.items()}
            protected = not k.startswith("shared")
            source, pages = match(words, chart, starts[protected])
            word = words[J]
            if k == "cut":
                assert D not in words and len(word) == 3
                assert word.hex() == frames["0"][str(J)][:6]
                continue
            setting = int(k) if protected else {"sharedZ": 0, "sharedM": 4}[k]
            short = setting < 4
            request(words, source, short)
            a, b, c = (sign(word[i]) for i in (0, 1, 3))
            trials[tag, k] = a, b, c
            assert word[:3].hex() == frames[str(setting % 4)][str(J)][:6]
            target = old[tuple(map(int, tag))][setting]
            if protected:
                assert word[3] // 8 in ((15, 31) if short else (23, 31))
                assert a * b * c == target
                exterior = {u: s for u, s in words.items() if u not in starts[1]}
                exposed = (
                    exterior,
                    {e: p for e, p in pages.items() if e[0] in exterior and p},
                )
                assert public.setdefault((k, word.hex()), exposed) == exposed
                first = words[D][0], tuple(sorted(pages[D, 0].items()))
                assert first_reading.setdefault((setting % 4, a, b), first) == first
                # X receives the command and U's reply before issuing
                # towards J. Propagate the latest X credit on each payment.
                mark = x_credit(words, source)
                assert mark == [0, 0, 2 if short else 0]
                report[tag, k] = mark
            else:
                assert word[3] // 8 in (3, 5, 7)
                assert c == (1 if short and a == b == 1 and target == 1 else -1)
                errors[k] += a * b * c != target
    assert len(public) == 64 and len(first_reading) == 16
    assert errors == {"sharedM": 64, "sharedZ": 48}
    for early in range(4):
        assert len({r for (e, a, b), r in first_reading.items() if e == early}) == 4
    for early in range(4):
        left, right = (
            {s for k, s in public if k == str(i)} for i in (early, early + 4)
        )
        assert len(left) == len(right) == 8 and len(left & right) == 4
    for v, first in product(range(8), repeat=2):
        assert (
            lab["trials"][f"{v}{first}0"]["0"][str(J)]
            == lab["trials"][f"{v}{first}1"]["0"][str(J)]
        )
    adaptive(trials, old)
    print(width, len(report), dict(errors))
    return lab["trials"], public, report


def x_credit(words, source):
    """Propagate just the X counter by the passive report rule in service.c."""
    seen = {}

    def latest(u, i):
        if i < 0:
            return 0
        if (u, i) not in seen:
            n = latest(u, i - 1)
            if (u, i) in source:
                n = n + 1 if u == X else max(n, latest(*source[u, i]))
            seen[u, i] = n
        return seen[u, i]

    return [latest(J, i) for i, x in enumerate(words[J]) if x % 8 >= 3]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    CAL["check"]()
    old = CAL["R"]["check"]()
    previous = None
    for width in (5, 6):
        trials, public, marks = check(width, old)
        if previous is not None:
            assert trials == previous
        previous = trials
        examples = json.loads((HERE / "reports.json").read_text())[str(width)]
        assert len(examples) == len(public)
        assert {(k, word) for _, k, word, _ in examples} == set(public)
        for tag, k, word, front in examples:
            assert trials[tag][k][str(J)] == word
            assert marks[tag, k] == front
        print("Native X reports:", len(examples))
