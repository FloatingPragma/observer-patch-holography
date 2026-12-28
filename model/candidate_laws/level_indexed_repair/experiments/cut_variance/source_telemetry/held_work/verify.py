"""Read the held payments, bilateral tasks and paid source answers from journals."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[1]
sys.path.insert(0, str(CUT.parent / "source_cone_geometry/pulse_diamond"))
from read import after_source, book, incidence, load  # noqa: E402

MASKS = (0, 4, 8, 12)
GATES = (10, 11)
FIELDS = {4: (6, 2, 4), 6: (24, 8, 16)}


def stripped(words):
    return {h: bytes(w & 7 for w in row) for h, row in words.items()}


def incoming(words):
    return sum((w & 7) >= 3 for w in words)


def work_phase(state, words, balances):
    records, _, _, issues, receipts, _, _ = incidence(state, words)
    assert issues.keys() == receipts.keys()
    assert all(h in GATES for h, _, _ in issues)
    tasks, all_doors, paired = [], [], []
    for h, payee, balance in zip(GATES, (23, 22), balances, strict=True):
        assert state[h]["near"][0] == payee and incoming(words.get(h, b"")) == 0
        start = state[h]["hand"]
        totals = [0, 0, 0]
        paid = []
        for t, idx in issues.items():
            if t[0] != h:
                continue
            sender, receiver = records[idx], records[receipts[t]]
            totals[t[1]] += 1
            if t[1] == 0:
                assert receiver[0] == payee
                paid.append([t[2], list(sender[1:3]), list(receiver[1:3])])
        q, r = divmod(balance, 3)
        assert totals == [q + int((side - start) % 3 < r) for side in range(3)]
        tasks.append(totals[0])
        all_doors.append(totals)
        paired.append(paid)
    return dict(allDoors=all_doors, namedTasks=tasks, namedTickets=paired)


def telemetry(state, source, cold, query, mask, tagged):
    """Track the first paid return for each reporter to its originating payer."""
    records, _, _, sent, received, _, _ = incidence(state, query)
    assert all(bool((w >> 3) & 1) == tagged for row in query.values() for w in row)
    centre = [r for r in records if r[0] == 0]
    answers = {}
    for h, (field, zero, one) in FIELDS.items():
        local = [r for r in records if r[0] == h]
        first = {}
        for row in records:
            if row[3] >= 3 and row[5] & field:
                first.setdefault(row[0], row)
        question = next((r for r in local if r[3] >= 3 and r[5] & 1), None)
        if question is None:
            assert not first
            continue
        assert question == local[0]
        prefix = cold[h] + source.get(h, b"")
        credited = incoming(prefix)
        count = len(prefix) - 2 * credited - 3
        assert (len(prefix) + 1, credited + 1) == question[1:3]
        assert count == int(not (mask & (4 if h == 4 else 8)))
        expected = one if count else zero
        assert all((r[5] & field) == expected for r in records if r[5] & field)
        location = next((i for i, r in enumerate(centre) if r[3] >= 3 and r[5] & field), None)
        trace = []
        if location is not None:
            row = centre[location]
            while True:
                ticket = row[4]
                payment = records[sent[ticket]]
                assert records[received[ticket]] == row and payment[5] == row[5]
                trace.append([list(ticket), list(payment[1:3]), row[0], list(row[1:3])])
                if payment[0] == h:
                    assert question[1] < payment[1]
                    break
                row = first[payment[0]]
                assert row[1] < payment[1]
        answers[str(h)] = dict(sourceCount=count, firstQuestionAt=list(question[1:3]),
                               returnedAtQueryEntry=None if location is None else location + 1,
                               returnTrace=trace[::-1])
    stop = list(centre[159][1:3]) if len(centre) >= 160 else None
    arrived = {h: a["returnedAtQueryEntry"] for h, a in answers.items()
               if a["returnedAtQueryEntry"] is not None}
    joint = at160 = None
    if len(arrived) == 2:
        last = max(arrived.values())
        # Decode from the two positive marks in 0's own book.
        values = {}
        for h, i in arrived.items():
            field, zero, one = FIELDS[int(h)]
            got = centre[i - 1][5] & field
            assert got in (zero, one)
            values[h] = int(got == one)
        mask_read = 4 * (1 - values["4"]) + 8 * (1 - values["6"])
        assert mask_read == mask
        joint = dict(mask=mask_read, queryEntry=last, at0=list(centre[last - 1][1:3]))
        if stop is not None and last <= 160:
            at160 = mask_read
    return dict(queryEntriesAt0=len(centre), stop160=stop, decodedAt160=at160,
                jointOnSecondReturn=joint, reporters=answers)


def summarize(arms, mount, query):
    rows = [arms[f"{m}/{mount}/{query}"] for m in MASKS]
    out = {}
    for name in ("gateBalances", "namedTasks"):
        pairs = [r[name] for r in rows]
        vectors = [pair + [sum(pair)] for pair in pairs]
        groups = {}
        for m, pair in zip(MASKS, pairs, strict=True):
            groups.setdefault(",".join(map(str, pair)), []).append(m)
        # t=P(equal), with uniform marginals.
        out[name] = dict(byMask=pairs, masksByReading=groups,
                         slope=[str(Fraction(a + d - b - c, 2))
                                for a, b, c, d in zip(*vectors, strict=True)])
    return out


def run():
    out = {}
    archived = load(HERE / "books.json.gz")
    assert set(archived) == {"1499", "1500", "1501"}
    for seed, experiment in archived.items():
        parent = CUT / "nested_sources" if seed == "1501" else CUT
        original = load(parent / f"books-202-{seed}.json.gz")
        sites = {int(h): v for h, v in original["sites"].items()}
        cold = book(experiment["coldBooks"])
        for h in FIELDS:
            assert len(cold[h]) == sites[h]["credit"] + sites[h]["debit"]
            assert incoming(cold[h]) == sites[h]["credit"]
            assert sites[h]["debit"] - sites[h]["credit"] == 3
        direct = work_phase(sites, book(experiment["calibration"]), [3, 3])
        assert direct["namedTasks"] == [1, 1]
        arms = {}
        for key, raw_source in experiment["source"].items():
            mask, mount = key.split("/")
            source = book(raw_source)
            incidence(sites, source)
            after = after_source(sites, source)
            is_early = mount == "early"
            assert not any(w >> 3 for row in source.values() for w in row)
            free = book(original["modes"]["location"]["runs"][mask]["words"])
            if not is_early:
                assert source == stripped(free)
            kept = []
            for g in GATES:
                local = source.get(g, b"")
                got = incoming(local)
                balance = 2 * got - len(local)
                assert balance == (got if is_early else 0)
                kept.append(balance)
            modes = ["blank", "ask"]
            if seed == "1501" or (seed, mount) in (("1499", "late"), ("1500", "early")):
                modes.append("mute")
            for mode in modes:
                arm = experiment["arms"][f"{key}/{mode}"]
                query, task_words = book(arm["query"]), book(arm["tasks"])
                if mode == "blank":
                    assert not query
                if mode == "mute":
                    marked = experiment["arms"][f"{key}/ask"]
                    assert query == stripped(book(marked["query"]))
                    assert task_words == stripped(book(marked["tasks"]))
                counts = [incoming(query.get(g, b"")) for g in GATES]
                assert counts == [len(query.get(g, b"")) for g in GATES]
                balance = [a + b for a, b in zip(kept, counts, strict=True)]
                work = work_phase(after_source(after, query), task_words, balance)
                t = telemetry(after, source, cold, query, int(mask), mode == "ask")
                arms[f"{key}/{mode}"] = dict(sourceHeld=kept, queryHeld=counts, gateBalances=balance,
                                              **work, **t)
        assert set(arms) == set(experiment["arms"])
        assert {k.split("/")[0] for k in experiment["source"]} == {str(m) for m in MASKS}
        out[seed] = dict(calibration=direct, arms=arms, comparison={
            f"{mount}/{query}": summarize(arms, mount, query)
            for mount in ("early", "late") for query in ("blank", "ask")})
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    raw = json.dumps(run(), separators=(",", ":"), sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
