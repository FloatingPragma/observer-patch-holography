"""Check a four-offer reader and immediate repetition on the same copy."""

from collections import Counter, defaultdict
from copy import deepcopy
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
Q = run_path(str(PARENT / "read.py"))
U, D, X, C, Y, P = (Q[k] for k in "UDXCYP")
ACT = {k: Q[k] for k in "UCDX"}
S = Q["S"]
J = "DDCXDCD"
PLANS = ("DDXC", J + J, J, "DDCXCDD")
PLAN_HASH = "69c2b5177ee9ef44f6443671f540b496d828dffb5c698fb4985e9b5a4f50f451"
FOLLOW_HASH = "46ae1e7ed017bb729a6476c3e89ef60a78114a0830fef8a63c4813682e153753"
SIDES_HASH = "7d2e9ffb00532bf97879f72a5e6687390a7d80fb5d006fdc411db48aa365c26b"
FILE = HERE / "repeat.json.gz"
FOLLOW = HERE / "follow.json.gz"
REPEAT_HASH = "d649f16e3384a879aba6addb5f02a6ce829b68d10ce01784502d6636aa01f45e"
NATIVE_FOLLOW_HASH = "e338575abf6b091da7068df6c96fb626c7f6e51fa71426b4484d7b39971bc3cd"


def load(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def inputs():
    """Yield one free history with its original signed cuts and J controls."""
    keys, rows = load(PARENT / "sides.json.gz", SIDES_HASH)
    for case, site, arm, k, start, lengths, pages, tests in rows:
        books = Q["F"]["decode"](keys, pages)
        yield (case, site, 9, arm), start, books, [(k, lengths, tests)]
    for extra in (3, 6, 9):
        name, digest = Q["TESTS"][extra]
        ids, start, trials = load(PARENT / name, digest)
        assert keys == ids
        for (site, arm, stops), (source, i, books) in zip(
            trials, Q["histories"](extra), strict=True
        ):
            assert (site, arm) == (source, i) and len(stops) == 6
            yield (
                (54, site, extra, arm),
                start,
                books,
                [(k, cut, samples) for k, (cut, samples) in enumerate(stops, 5)],
            )


def representatives():
    """All twelve selected rows, then the first cut of each four-actor type."""
    chart = Q["F"]["layout"]()[0]
    seen = set()
    for label, start, books, stops in inputs():
        if len(stops) == 1:
            yield label, start, books, stops
            continue
        _, site, extra, arm = label
        chosen = []
        for stop in stops:
            _, lengths, _ = stop
            _, status = Q["recover"](
                chart, sorted(books), start, site, extra, arm, books, lengths
            )
            kind = tuple(status[w] for w in ACT.values())
            if kind not in seen:
                seen.add(kind)
                chosen.append(stop)
        if chosen:
            yield label, start, books, chosen
    assert len(seen) == 22


def followup(bank, nodes, pay, cut):
    """Add U to the available requests and run the ten offers on one copy."""
    fork = deepcopy(bank)
    jobs = []
    for letter in J + "UCX":
        ticket = pay(fork, nodes[ACT[letter]])
        jobs.append(list(map(int, ticket)) if ticket else None)
    edits = {
        w: fork.words(i)[cut[w] :].tobytes().hex()
        for w, i in sorted(nodes.items())
        if len(fork.words(i)) != cut[w]
    }
    return jobs, edits


def acquire(follow=False):
    """The JJ branch is a single 14-offer call, with no rewind at seven."""
    native = run_path(str(Q["R"]["LAB"] / "passive_run.py"))
    base, nodes, ring, shifts, _ = native["prepare"](202, False)
    openings = native["openings"]()
    keys = sorted(nodes)
    slot = 3 + Q["F"]["layout"]()[0][U][1].index(P)
    records = []
    for label, start, books, stops in representatives() if follow else inputs():
        case, site, extra, arm = label
        amounts, doors = openings[case]
        hot = native["FULL"]["launch"](
            base,
            nodes,
            ring,
            amounts,
            [(d + s) % 3 for d, s in zip(doors, shifts, strict=True)],
        )
        assert start == [
            [int(hot.a.stock[nodes[w]]), int(hot.a.hand[nodes[w]])] for w in keys
        ]
        stock = hot.a.stock.copy()
        stock[nodes[Q["A"]["A"]]] -= int(arm in (0, 2))
        stock[nodes[Q["A"]["B"]]] += int(arm in (2, 3))
        if site is not None:
            stock[nodes[site]] += extra
        bank = type(hot)(replace(hot.a, sources=[], mask=hot.a.mask * 0, stock=stock))
        for k, lengths, _ in stops:
            while bank.words(nodes[U]).tobytes().count(slot) < k:
                assert not bank.settled
                bank.advance(limit=1)
            cut = {w: len(bank.words(nodes[w])) for w in keys}
            assert list(cut.values()) == lengths
            assert all(
                bank.words(nodes[w]).tobytes() == books[w][: cut[w]] for w in keys
            )
            pay = native["LAB"]["PAY"]
            samples = (
                followup(bank, nodes, pay, cut)
                if follow
                else [Q["A"]["appendix"](bank, nodes, word, pay, cut) for word in PLANS]
            )
            records.append([*label, k, samples])
        bank.advance()
        assert bank.settled
        assert all(bank.words(nodes[w]).tobytes() == books[w] for w in keys)
        if len(records) in (12, 756, 1476, 2196):
            print("Native stops", len(records), flush=True)
    assert len(records) == (34 if follow else 2196)
    return json.dumps(records, separators=(",", ":")).encode()


def issue_count(page):
    return len(page.translate(None, b"\x03\x04\x05"))


def play(chart, state, word, pre=None, signed=None):
    """Calculate offers and, when supplied, check both signed entries and ordinals."""
    available = dict(state)
    edits = defaultdict(bytes)
    replies = []
    expected = []
    for letter in word:
        w = ACT[letter]
        n, d = available[w]
        if not n:
            replies.append(None)
            expected.append(None)
            continue
        v = chart[w][0][d]
        replies.append(v)
        available[w] = n - 1, (d + 1) % 3
        if v in available:
            spare, door = available[v]
            available[v] = spare + 1, door
        if signed is not None:
            slot = chart[v][1].index(w) + 3
            src = pre[w] + edits[w]
            dst = pre[v] + edits[v]
            assert src.count(d) == dst.count(slot)
            expected.append(
                [w, v, d, slot, issue_count(src) + 1, len(dst) - issue_count(dst) + 1]
            )
            edits[w] += bytes([d])
            edits[v] += bytes([slot])
    if signed is not None:
        assert signed == [expected, {str(w): page.hex() for w, page in edits.items()}]
    return tuple(replies), available


def read_c(chart, page):
    """Read only the first payer and first payee in C's fresh book."""
    incoming = next((chart[C][1][b - 3] for b in page if b >= 3), None)
    outgoing = next((chart[C][0][b] for b in page if b < 3), None)
    return incoming, outgoing


def earlier_c(chart, sample):
    """Hide the last offer before reading C's new book."""
    jobs, edits = sample
    page = bytes.fromhex(edits.get(str(C), ""))
    length = sum(bool(job and C in job[:2]) for job in jobs[:6])
    return read_c(chart, page[:length])


def one_book_bound(chart, original):
    """A fixed schedule and C's new signed contacts, without offer numbers."""
    for length in range(1, 4):
        for word in product(ACT, repeat=length):
            classes = defaultdict(set)
            for state, paid in original:
                replies, _ = play(chart, state, word)
                local = tuple(
                    (ACT[w], v)
                    for w, v in zip(word, replies, strict=True)
                    if v is not None and C in (ACT[w], v)
                )
                classes[local].add(paid)
            assert any(len(values) == 2 for values in classes.values())


def lower_bound(chart, spent):
    """Every possible first offer admits a reply defeating every second choice."""
    for first in ACT:
        after = defaultdict(list)
        for state, paid in spent:
            (reply,), next_state = play(chart, state, first)
            after[reply].append((next_state, paid))
        blocked = set()
        for reply, group in after.items():
            for second in ACT:
                classes = defaultdict(set)
                for state, paid in group:
                    pair, _ = play(chart, state, second)
                    classes[pair].add(paid)
                if not any(len(values) == 2 for values in classes.values()):
                    break
            else:
                blocked.add(reply)
        assert blocked
        print("First offer", first, "ambiguous after any second choice", blocked)


def verify():
    chart = Q["F"]["layout"]()[0]
    rows = iter(load(FILE, REPEAT_HASH))
    follow = iter(load(FOLLOW, NATIVE_FOLLOW_HASH))
    cases = set()
    original = []
    spent = []
    counts = defaultdict(Counter)
    suffix = Counter()
    replies = Counter()
    selected = defaultdict(set)
    for label, start, books, stops in inputs():
        case, site, extra, arm = label
        small = len(stops) == 1
        for k, lengths, tests in stops:
            *key, samples = next(rows)
            assert key == [*label, k]
            pre, status = Q["recover"](
                chart, sorted(books), start, site, extra, arm, books, lengths
            )
            past = list(Q["intakes"](chart, pre[U]))
            assert P in past[-1] and sum(P in group for group in past) == k
            assert pre[U][-1] >= 3 and books[U][len(pre[U])] < 3
            state = {w: status[w] for w in ACT.values()}
            assert samples[2:] == tests[2:]
            assert samples[1][0][:7] == samples[2][0]
            _, (twice, _), (first, post), (control, swapped) = [
                play(chart, state, word, pre, sample)
                for word, sample in zip(PLANS, samples, strict=True)
            ]
            answer = first[-1]
            pair = read_c(chart, bytes.fromhex(samples[0][1].get(str(C), "")))
            assert {(X, D): C, (D, X): Y}.get(pair) == answer
            assert pair == earlier_c(chart, samples[2]) == earlier_c(chart, samples[3])
            assert twice[:7] == first and twice[-1] is None and control[-1] is None
            assert post == swapped
            # Compare the full local additions and successful tickets.
            assert samples[2][1] == samples[3][1]
            signed = [
                [tuple(job) for job in sample[0] if job] for sample in samples[2:]
            ]
            assert sorted(signed[0]) == sorted(signed[1])
            if answer is not None:
                assert signed[0] == signed[1] and control[5] == answer
            counts["selected" if small else extra][answer] += 1
            if small:
                a = tests[0][0][-1]
                b = tests[1][0][-1]
                assert (pair[1] == D, pair[0] == D) == (
                    bool(a and a[1] == D),
                    bool(b and b[1] == C),
                )
                selected[case].add(pair)
            else:
                replies[pair] += 1

            # A second experiment, scored only on replies after the first seven.
            kind = tuple(state.values())
            if small or kind not in cases:
                *index, signature = next(follow)
                assert index == key and signature[0][:7] == samples[2][0]
                ten, _ = play(chart, state, J + "UCX", pre, signature)
                if not small:
                    cases.add(kind)
                    original.append((state, answer is not None))
                    spent.append((post, answer is not None))
            else:
                ten = None
            triple, _ = play(chart, post, "UCX")
            assert ten is None or ten[7:] == triple
            assert {(S, U, 65155): C, (C, U, 65155): Y}.get(triple) == answer
            before, _ = play(chart, state, "UCX")
            assert before[1] != U
            if not small:
                suffix[triple] += 1
    assert next(rows, None) is next(follow, None) is None
    assert set(selected) == {54, 71, 84}
    assert all(pairs == set(product((X, D), repeat=2)) for pairs in selected.values())
    assert counts["selected"] == {C: 3, Y: 3, None: 6}
    assert sum((counts[i] for i in (3, 6, 9)), Counter()) == {
        C: 499,
        Y: 482,
        None: 1203,
    }
    assert suffix[C, U, Q["H"]] == 21
    assert sum(n for (_, v, _), n in suffix.items() if v == U) == 981 + 21
    assert len(spent) == len(cases) == 22
    print("First result", dict(counts))
    print("C's first contacts", replies)
    print("UCX suffix after J", suffix)
    one_book_bound(chart, original)
    lower_bound(chart, spent)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in (
        [],
        ["--record"],
        ["--renew"],
        ["--record-follow"],
        ["--renew-follow"],
    ):
        raise SystemExit("Enable assertions. Use --record once or --renew to compare.")
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN_HASH
    assert sha256((HERE / "FOLLOW.md").read_bytes()).hexdigest() == FOLLOW_HASH
    if sys.argv[1:]:
        follow = sys.argv[1].endswith("-follow")
        path = FOLLOW if follow else FILE
        raw = acquire(follow)
        if sys.argv[1].startswith("--record"):
            with path.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw
        print("Native SHA-256", sha256(raw).hexdigest())
    else:
        verify()
