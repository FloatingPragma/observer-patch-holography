"""Read the two funded source reports, the stopping record and the parity ensembles."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
BEAMS = HERE.parents[3]
sys.path.insert(0, str(BEAMS))
from read_beams import AMP, after_source, book, incidence, load  # noqa: E402

sys.path.insert(0, str(AMP / "parity_report"))
from read_reports import A, B, local_reading, verify_turns  # noqa: E402

sys.path.insert(0, str(BEAMS / "boundary_range" / "free_return"))
from source_records import source_archive  # noqa: E402

DONORS = (4, 6, 0, 2)


def counts(state, before=None):
    net = {h: state[h]["debit"] - state[h]["credit"] for h in DONORS}
    if before is None:
        return {h: v - 3 for h, v in net.items()}
    return {
        h: v - (before[h]["debit"] - before[h]["credit"]) - 2 for h, v in net.items()
    }


def bits_match(state, mask, before=None):
    reading = counts(state, before)
    assert all(v in (0, 1) for v in reading.values())
    assert [reading[h] for h in (0, 2, 4, 6)] == [
        1 - ((mask >> i) & 1) for i in range(4)
    ]
    return reading


def regional_check(before, raw, bits):
    # The actual cut check reads both ends of every directed crossing.
    rows, _, _, issued, received, _, _ = incidence(before, book(raw))
    assert received.keys() <= issued.keys()
    for t in issued.keys() - received.keys():
        h, side, _ = t
        assert h not in A | B and before[h]["near"][side] not in before
    for region in (A, B):
        net = sum(
            int(h in region) - int(rows[idx][0] in region)
            for (h, _, _), idx in received.items()
        )
        assert net == sum(val for h, val in bits.items() if h in region)


def compare(state, raw, bits):
    main, echo = (book(raw[k]) for k in ("exchange", "reply"))
    joined = {h: main.get(h, b"") + echo.get(h, b"") for h in main.keys() | echo.keys()}
    rows, _, _, sent, got, _, _ = incidence(state, joined)
    assert sent.keys() == got.keys()
    cuts = raw["fundingCuts"]
    for region, root in ((A, 15), (B, 30)):
        verify_turns(state, region, root, main, state, cuts, bits)
    xy = [sum(bits.get(h, 0) for h in region) for region in (A, B)]
    agree = sum(xy) % 2 == 0
    report = {}
    for h, peer, local in ((15, 30, xy[0]), (30, 15, xy[1])):
        start = state[h]["credit"] + state[h]["debit"]
        dates = cuts[str(h)]
        assert [v for _, paid in dates for v in paid] == [13, 1, 1, 1]
        local_record = local_reading(state[h], peer, start, dates, joined[h], local)
        assert local_record["counts"] == xy
        assert local_record["parityAnswers"] == [int(agree)] * 2
        shared_tickets = [t for t in sent if t[0] == h and rows[got[t]][0] == peer]
        last = max(shared_tickets, key=lambda t: rows[sent[t]][1])
        report[str(h)] = dict(
            **local_record,
            lastTicket=last,
            issueCredit=rows[sent[last]][2],
            receiptCredit=rows[got[last]][2],
        )
    return after_source(state, joined), int(agree), report


def pair_readings(cold, archive):
    true, forget, signs, examples = {}, {}, {}, {}
    stored = load(HERE / "books.json.gz")
    assert set(stored) == {str(m) for m in range(16)}
    for m in range(16):
        first = after_source(cold, book(archive[str(m)]["words"]))
        b1 = bits_match(first, m)
        regional_check(cold, archive[str(m)]["words"], b1)
        signs[m] = (-1) ** sum(b1.values())
        mark = after_source(first, book(stored[str(m)]["separator"]))
        pairs = stored[str(m)]["pairs"]
        assert set(pairs) == {str(n) for n in range(16)}
        for n in range(16):
            arm = pairs[str(n)]
            second = after_source(mark, book(arm["second"]))
            b2 = bits_match(second, n, first)
            regional_check(mark, arm["second"], b2)
            difference = {h: b1[h] ^ b2[h] for h in DONORS}
            _, val, dates = compare(second, arm["comparison"], difference)
            true[m, n] = val
            if m in (0, 1) and n in (0, 1):
                examples[f"{m}/{n}"] = dates
            if m in (0, 1):
                _, forget[m, n], _ = compare(second, arm["forget"], b2)

    def probability(mask, t):
        return (1 + signs[mask] * t) / 16

    assert len(true) == 256 and len(forget) == 32
    assert all(val == (signs[m] == signs[n]) for (m, n), val in true.items())
    assert all(val == (signs[n] == 1) for (m, n), val in forget.items())
    means = {}
    for t, u in product((Q(-1, 2), Q(0), Q(1, 2)), repeat=2):
        value = sum(
            probability(m, t) * probability(n, u) * val for (m, n), val in true.items()
        )
        assert value == (1 + t * u) / 2
        means[f"{t}/{u}"] = str(value)
    # A coupled comparison can produce a different response with the same marginals.
    assert all(true[m, m] for m in signs)
    return dict(
        heldPairs=len(true),
        firstForgotten=len(forget),
        independentAgreement=means,
        repeatingFirstAgreement="1",
        ticketExamples=examples,
    )


def stream_readings(cold, archive):
    result = {}
    for path, stages in load(HERE / "stream-books.json.gz").items():
        masks = list(map(int, path.split("/")))
        st = after_source(cold, book(archive[str(masks[0])]["words"]))
        original = bits_match(st, masks[0])
        work = []
        notes = []
        for j, (mask, stage) in enumerate(zip(masks[1:], stages, strict=True), 1):
            mark = after_source(st, book(stage["separator"]))
            second = after_source(mark, book(stage["source"]))
            next_bits = bits_match(second, mask, st)
            regional_check(mark, stage["source"], next_bits)
            changed = {h: original[h] ^ next_bits[h] for h in DONORS}
            pre, agree, _ = compare(second, stage["comparison"], changed)
            w = book(stage["work"])
            rows, _, _, paid, got, _, _ = incidence(pre, w)
            assert paid.keys() == got.keys() and all(h == 15 for h, _, _ in paid)
            reached = [t for t, idx in got.items() if rows[idx][0] == 30]
            n = len(reached)
            assert n == (0 if agree else 6 // j) and len(paid) == 3 * n
            work.append(n)
            notes.append([list(t) for t in sorted(reached)])
            if "clear" in stage:
                assert not agree and j < 3
                st = after_source(after_source(pre, w), book(stage["clear"]))
            else:
                assert agree or j == 3
                assert j == len(stages)
        result[path] = dict(
            paidTo30=work,
            harmonicScore=str(Q(sum(work), 6)),
            stoppedOnMatch=bool(agree),
            ticketsAt30=notes,
        )
    scores = {v["harmonicScore"] for v in result.values()}
    assert scores == {"0", "1", "3/2", "11/6"}
    return result


def check():
    raw = source_archive(1501)
    cold = {int(k): v for k, v in raw["sites"].items()}
    archive = raw["modes"]["location"]["runs"]
    recurrence = stream_readings(cold, archive)
    # The four random starting phases of ++-- cover all adjacent sign pairs
    # once. The actual paid histories supply one witness per stopping word.
    cycle = ("0/0", "0/1/2/0", "1/1", "1/0/3/1")
    phase_words = [
        tuple(int(x).bit_count() % 2 for x in entry.split("/")) for entry in cycle
    ]
    assert {word[:2] for word in phase_words} == set(product((0, 1), repeat=2))
    assert sum(len(word) for word in phase_words) == 12
    scores = [Q(recurrence[entry]["harmonicScore"]) for entry in cycle]
    cyc = sum(scores) / 4
    iid = sum(Q(1, 2**j * j) for j in (1, 2, 3))
    assert (cyc, iid) == (Q(3, 4), Q(2, 3))
    return dict(
        pair=pair_readings(cold, archive),
        recurrence=recurrence,
        equalAdjacentSignDistributions=dict(
            cycle=cycle, periodic=str(cyc), independent=str(iid)
        ),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    data = json.dumps(check(), indent=2) + "\n"
    receipt = HERE / "readings.json"
    if args.record:
        receipt.write_text(data)
    assert data == receipt.read_text()
    print(
        "Independent reconstruction of the two local reports, paired controls and measured stopping rewards passed."
    )
