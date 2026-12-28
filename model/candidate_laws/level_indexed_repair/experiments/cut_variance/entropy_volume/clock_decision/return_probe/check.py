"""Read both observers' original paid words, independently of the native replay."""

import json
from fractions import Fraction
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
MATERIAL = HERE.parents[1] / "material_probe"
sys.path.insert(0, str(MATERIAL))
from read_probe import MASKS, after_source, book, load, transfers  # noqa: E402


def dates(state, raw, rank):
    """Select requests by sender ordinal, and the first later direct reply by local order."""
    out = transfers(raw, state, 45, 66)[rank - 1]
    back = next((p for p in transfers(raw, state, 66, 45) if p[1] > out[3]), None)
    if back is None:
        return out, None
    request_side = state[45]["near"].index(66)
    answer_side = state[66]["near"].index(45)
    assert back[3] > out[1]
    return out, dict(
        request=[45, request_side, out[0]],
        reply=[66, answer_side, back[0]],
        caller=[out[2], back[4]],
        responder=[out[4], back[2]],
        elapsed=back[4] - out[2],
        waiting=back[2] - out[4],
    )


def first_marked(state, raw, bit):
    home = state[45]
    credit, debit = home["credit"], home["debit"]
    ordinals = {
        src: state[src]["sent"][state[src]["near"].index(45)]
        for src in home["priority"]
    }
    for entry, word in enumerate(raw[45], credit + debit + 1):
        op, mask = word & 7, word >> 3
        if op < 3:
            continue
        credit += 1
        src = home["priority"][op - 3]
        side = state[src]["near"].index(45)
        ordinals[src] += 1
        if mask & bit:
            return [entry, credit, "receive", src, [src, side, ordinals[src]], mask]
    return None


def caller_payers(state, raw, issued, received):
    start = state[45]["credit"] + state[45]["debit"]
    return [
        state[45]["priority"][(w & 7) - 3]
        for w in raw[45][issued - start : received - start]
        if (w & 7) >= 3
    ]


def verify():
    results = json.loads((HERE / "returns.json").read_text())
    for seed in (1500, 1501):
        base = MATERIAL.parents[1]
        parent = base if seed == 1500 else base / "nested_sources"
        src = load(parent / f"books-202-{seed}.json.gz")
        archive = load(MATERIAL / f"paired-{seed}.json.gz")
        sites = {int(h): row for h, row in src["sites"].items()}
        print(
            "opening placement ordinary RTTs (7/8/9) first marked arrival from (8/9) funded RTTs (8/9)"
        )
        elapsed_by_rank = {8: [], 9: []}
        any_route = {7: [], 8: [], 9: []}
        for mask in MASKS:
            setting = str(mask)
            state = after_source(
                sites, book(src["modes"]["location"]["runs"][setting]["words"])
            )
            original = book(archive[setting]["11+10"])
            row = results[str(seed)][setting]
            books = {arm: book(words) for arm, words in row["endpointBooks"].items()}
            passive = row["passive"]
            for rank, bit in ((7, 4), (8, 8), (9, 16)):
                rec = passive[str(rank)]
                out, reply = dates(state, original, rank)
                assert rec["direct"] == reply
                first = rec["firstMarkedAtCaller"]
                any_route[rank].append(first[1] - out[2] if first else None)
                if rank == 8:
                    assert reply["waiting"] == 2
                assert (rec["enteredAt"], rec["sourceReceipt"], rec["callerIssue"]) == (
                    out[3],
                    out[4],
                    out[2],
                )
                if rank >= 8:
                    elapsed_by_rank[rank].append(reply["elapsed"] if reply else None)
                if seed == 1500 and mask == 11 and rank in (8, 9):
                    reply_entry = next(
                        p[3]
                        for p in transfers(original, state, 66, 45)
                        if p[0] == reply["reply"][2]
                    )
                    assert caller_payers(state, original, out[1], reply_entry) == (
                        [68, 26, 68, 66] if rank == 8 else [66]
                    )
                baseline = None
                for arm, mark in (
                    ("ordinary", bit),
                    ("swapped", 64 // bit),
                    ("silent", 0),
                ):
                    raw = books[arm]
                    for h in (45, 66):
                        assert [w & 7 for w in raw[h]] == [w & 7 for w in original[h]]
                    assert dates(state, raw, rank) == (out, reply)
                    arrival = first_marked(state, raw, mark)
                    if arm == "ordinary":
                        assert arrival == rec["firstMarkedAtCaller"]
                        baseline = arrival[:5] if arrival else None
                    elif arm == "swapped":
                        assert (arrival[:5] if arrival else None) == baseline
                    else:
                        assert all(
                            w >> 3 & 28 == 0 for page in raw.values() for w in page
                        )
                if rank == 7:
                    continue
                raw = books[f"funded{rank}"]
                request, funded = dates(state, raw, rank)
                paid = row["funded"][str(rank)]
                assert request == out
                assert (
                    paid["direct"] == funded
                    and funded["responder"][1] == paid["armedAtResponderCredit"]
                )
                assert paid["firstMarkedAtCaller"] == first_marked(state, raw, bit)
                direct_arrival = funded["caller"][1]
                assert paid["firstMarkedAtCaller"][1] <= direct_arrival
                assert (funded["elapsed"], funded["waiting"]) == (1, 0)
                reply_entry = next(
                    p[3]
                    for p in transfers(raw, state, 66, 45)
                    if p[0] == funded["reply"][2]
                )
                assert caller_payers(state, raw, request[1], reply_entry) == [66]
            direct = [passive[str(n)]["direct"] for n in (7, 8, 9)]
            arrivals = [passive[str(n)]["firstMarkedAtCaller"] for n in (8, 9)]
            print(
                seed,
                mask,
                [x["elapsed"] if x else None for x in direct],
                [x[3] if x else None for x in arrivals],
                [row["funded"][str(n)]["direct"]["elapsed"] for n in (8, 9)],
            )
        if seed == 1500:
            assert any_route == {7: [2] * 8, 8: [2] * 4 + [1] * 4, 9: [1] * 8}
            assert [m for m, t in zip(MASKS, elapsed_by_rank[8]) if t == 4] == [11]
            assert [
                (m, t) for m, t in zip(MASKS, elapsed_by_rank[9]) if t is not None
            ] == [(11, 1), (15, 3)]
        else:
            assert any_route == {
                7: [2] * 8,
                8: [1] * 8,
                9: [None, None, 1, 1, None, None, 1, 1],
            }
            assert elapsed_by_rank[8] == [2] * 8
            assert elapsed_by_rank[9].count(1) == elapsed_by_rank[9].count(None) == 4
        # A half-credit uniform residual is attained on the whole rank-eight
        # dataset with f(0)=0, f(2)=2. ReturnContrast proves the lower bound.
        for ordinary in elapsed_by_rank[8]:
            offset = Fraction(ordinary - 1, 2)
            assert max(abs(1 - offset), abs(ordinary - offset - 2)) <= Fraction(1, 2)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification needs assertions")
    verify()
