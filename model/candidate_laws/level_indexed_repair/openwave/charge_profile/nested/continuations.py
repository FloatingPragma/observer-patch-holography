"""Audit which future readings remain equal on each matched native cut."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from acquire import FIELDS, advance_reserved, apparatus, fund, mounted, prepare, records, station_map  # noqa: E402 — load the repository-local implementation.


def fresh(bank, u, cut):
    return list(bank.journal(u))[int(cut[u]) + 1:]


def adaptive(cut, first, doors):
    """One enrolled feedback example (the statement for all protocols is by induction)."""
    u = first
    bank = cut
    transcript = []
    for turn in range(5):
        previous = bank.debit + bank.credit
        bank = fund(bank, u, 1 + turn % 2)
        code = mounted(bank, u)
        assert code in (0, 8)
        advance_reserved(bank, reverse=bool(turn % 2))
        words = records(bank, previous)
        transcript.append((u, code, words))
        local_words = bytes.fromhex(words.get(str(u), ""))
        # Next intervention depends only on the observed success and fresh local words.
        sides = [b % 8 for b in local_words if b % 8 < 3]
        reached = doors[u][sides[-1]] if sides else first
        u = reached if reached < 38 else first
    return bank, transcript


def check(reverse):
    a = prepare(0, seed=1879, placement=1, stock=1, reverse_priority=reverse)
    doors = station_map(a)
    assert a.bea == 11
    results = {}
    for c in (8, 0, 16):
        setups = {u: blank for u, blank, _ in apparatus(a, doors, c)}
        for s in doors[c]:
            via, sham = fund(setups[None], s, 1, release=True), fund(setups[s], c, 1, release=True)
            cuts = [v.debit + v.credit for v in (via, sham)]
            changed = sorted(k for k in FIELDS if not np.array_equal(getattr(via, k), getattr(sham, k)))
            expected = {"start", "tape", "sent", "credit", "debit", "progress"}
            if c == 0:
                expected.add("known")
                if s == a.bea:
                    expected.add("first")
            assert set(changed) == expected
            assert np.flatnonzero(via.credit - sham.credit).tolist() == [c] and via.credit[c] == 1
            assert np.flatnonzero(via.debit - sham.debit).tolist() == [s] and via.debit[s] == 1
            assert np.argwhere(via.sent - sham.sent).tolist() == [[s, doors[s].index(c)]]
            assert via.progress.tolist() == [6, 2] and sham.progress.tolist() == [4, 2]
            assert not via.mask.any() and not via.page.any()
            assert set(via.funding_log) == {(s, 0)} and set(sham.funding_log) == {(c, 0)}
            assert via.remaining == sham.remaining == {}
            # A neighbouring payer different from the exposed station faces the centre
            # on both cuts and can advance the centre's receipt clock once.
            r = next(u for u in doors[c] if u != s)
            centre_rows = []
            for parent, lengths in zip((via, sham), cuts):
                child = fund(parent, r, 1)
                assert mounted(child, r) == 0
                row, = fresh(child, c, lengths)
                centre_rows.append(row)
            assert [r["clock"]["credit"] for r in centre_rows] == [2, 1]
            assert centre_rows[0]["contact"] == centre_rows[1]["contact"]
            result = {
                "differingNativeArrays": changed, "centreProbeIssuer": r,
                "centreAbsoluteCreditsAfterOneFreshReceipt": [2, 1],
            }
            children = [adaptive(v, c, doors) for v in (via, sham)]
            assert children[0][1] == children[1][1]
            if c != 0:
                for u in set(range(38)) - {c, s}:
                    assert fresh(children[0][0], u, cuts[0]) == fresh(children[1][0], u, cuts[1])
            else:
                witness = []
                windows = []
                for parent, lengths in zip((via, sham), cuts):
                    b = fund(parent, 0, 1)
                    assert mounted(b, 0) == 0
                    row, = fresh(b, a.bea, lengths)
                    witness.append(row)
                    windows.append(records(b, lengths))
                assert windows[0] == windows[1]
                assert all(row["clock"]["credit"] == 1 for row in witness)
                assert witness[0]["contact"] == witness[1]["contact"]
                assert [row["latestForeignCredit"] for row in witness] == [1, 0]
                result["freshAtObserver11"] = {
                    "matchingContact": witness[0]["contact"],
                    "equalCompactWords": windows[0],
                    "localCredits": [1, 1], "deliveredObserver0Marks": [1, 0]
                }
            results[f"{s}-to-{c}"] = result
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    result = {key: check(rev) for key, rev in (("ordinary", False), ("reversed", True))}
    text = json.dumps(result, indent=2, sort_keys=True) + "\n"
    file = HERE / "continuations.json"
    if args.record:
        file.write_text(text)
    assert file.read_text() == text
    print("18 cut pairs with equal payment coordinates; equal adaptive payment transcripts.")
    print("Each of the 6 observer-0 cut pairs delivers 1 versus 0 to observer 11 at its credit 1.")
