"""Read the interior class on observer 0's one paid issue and one received report."""

from argparse import ArgumentParser
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def run(ann):
    cut = ann.parents[1]
    d = load(cut / "books-202-1500.json.gz")
    sites = {int(h): v for h, v in d["sites"].items()}
    inside = list(run_path(str(cut / "shared/measure.py"))["rims"](sites, d["sink"]))[
        3
    ][0]
    older = load(ann / "books.json.gz")["1502"]["arms"]
    known = load(ann / "exit_aperture/probe-books.json.gz")["cases"]
    new = load(HERE / "books.json.gz")
    exterior = ann / "regional_algebra/stock/exterior"
    ext = run_path(str(exterior / "read.py"))
    originals4 = load(exterior / "books.json.gz")
    final_interiors = {}
    pairs = {}
    assert new.keys() == older.keys()
    history = {}
    pooled = {}
    posts = {}
    readings = {}
    for key, arm in new.items():
        mask, donor = map(int, key.split("/"))
        original = older[key]
        history[key] = tuple(original.get(str(h), "") for h in sorted(inside))
        pooled[key] = (original.get("0", ""), original.get("9", ""))
        posts[key] = tuple(sorted(arm["cases"]["enabled"].items()))
        witnesses = {}
        for mode, words in arm["cases"].items():
            legs = Counter()
            landing = Counter()
            for home, raw in words.items():
                h = int(home)
                assert h in inside
                for w in bytes.fromhex(raw):
                    op = w & 7
                    if op < 3:
                        leg = (h, sites[h]["near"][op], w >> 3)
                        legs[leg] += 1
                    else:
                        leg = (sites[h]["priority"][op - 3], h, w >> 3)
                        landing[leg] += 1
                    assert leg[0] in inside and leg[1] in inside
            assert legs == landing
            assert legs[9, 18, 31] == (mask & 1)
            assert (
                legs[18, 7, 31]
                == legs[7, 0, 31]
                == int(bool(mask & 1) and mode != "held18")
            )
            assert legs[5, 0, 31] == int(mode != "heldMarker")
            zero = bytes.fromhex(words["0"])
            first = zero[0] & 7
            assert first < 3 and all(w & 7 >= 3 for w in zero[1:])
            assert zero[0] == bytes.fromhex(known["1502/" + key]["walks"]["0"]["0"])[0]
            initial, _, armed, debit = arm["clocks"]["0"]
            prior0 = bytes.fromhex(original.get("0", ""))
            assert armed - initial == sum(w & 7 >= 3 for w in prior0)
            first_read = (sites[0]["near"][first], armed - initial)
            if first_read == (3, 0):
                candidate, optional_6 = 0, None
            elif first_read == (7, 0):
                candidate, optional_6 = 3, False
            elif first_read == (3, 1):
                candidate, optional_6 = 3, True
            else:
                raise AssertionError(first_read)
            assert candidate == donor and optional_6 == (
                bool(mask & 4) if donor == 3 else None
            )
            payers = [sites[0]["priority"][(w & 7) - 3] for w in zero[1:]]
            if mode == "enabled":
                assert payers == ([7, 5] if mask & 1 else [5])
            elif mode == "held18":
                assert payers == [5]
            else:
                assert payers == ([7] if mask & 1 else [])
            first_report = payers[0] if payers else None
            optional_9 = None if first_report is None else first_report == 7
            witnesses[mode] = dict(
                answer=[candidate, optional_9, optional_6],
                issuePayee=first_read[0],
                issuePage=armed + debit + 1,
                issueCredit=armed,
                issueSinceOpening=first_read[1],
                reportPayer=first_report,
                reportCredit=armed + 1 if first_report is not None else None,
                receipts=payers,
            )
        joint = arm["joint"]
        second = joint["exteriorWords"]
        assert second == originals4[f"1502/{key}"]["books"]["report"]
        for h in (0, 4):
            assert joint["combined"][str(h)] == arm["cases"]["enabled"].get(
                str(h), ""
            ) + second.get(str(h), "")
        assert not second.get("0") and not arm["cases"]["enabled"].get("4")
        fresh = ext["books"](second)
        ext["check_tickets"](fresh, sites)
        # Decode using ONLY 4's own concatenated book. Interior stage never paid 4.
        answer4, marks = ext["decode"](
            {4: bytes.fromhex(joint["combined"]["4"])}, sites, joint["credit4"]
        )
        assert answer4 == (bool(mask & 2), bool(mask & 4))
        cert0 = tuple(witnesses["enabled"]["answer"])
        pairs[key] = (cert0, answer4)
        final_interiors[key] = tuple(
            original.get(str(h), "")
            + arm["cases"]["enabled"].get(str(h), "")
            + second.get(str(h), "")
            for h in sorted(inside)
        )
        witnesses["jointAfterInside"] = dict(
            answerAt0=cert0, answerAt4=answer4, markerCreditsAt4=marks
        )
        readings[key] = witnesses
    for a in history:
        for b in history:
            same = history[a] == history[b]
            assert (pooled[a] == pooled[b]) == same
            assert (posts[a] == posts[b]) == same
            assert (final_interiors[a] == final_interiors[b]) == same
            assert (
                readings[a]["enabled"]["answer"] == readings[b]["enabled"]["answer"]
            ) == same
    # Home 4 is exterior to this cut. Reading its original book is optional
    # post-analysis; it plays no role in the interior apparatus or decoder.
    assert 4 not in inside
    with_exterior = {}
    for key in history:
        signature = (tuple(readings[key]["enabled"]["answer"]), older[key].get("4", ""))
        with_exterior.setdefault(signature, []).append(key)
    assert len(with_exterior) == 12
    assert {
        tuple(sorted(group)) for group in with_exterior.values() if len(group) > 1
    } == {(f"{mask}/0", f"{mask + 4}/0") for mask in range(4)}
    assert len(set(history.values())) == 6
    assert len(set(pairs.values())) == 16
    for donor, widths in ((0, [4, 4]), (3, [2, 2, 2, 2])):
        grouped = {}
        for k, (zero, four) in pairs.items():
            if zero[0] == donor:
                grouped.setdefault(zero, set()).add(four)
        assert sorted(len(g) for g in grouped.values()) == widths
    return readings


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--area", type=Path)
    cli.add_argument("--record", action="store_true")
    o = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    ann = o.area or next(p for p in HERE.parents if p.name == "annular_balance")
    raw = json.dumps(run(ann.resolve()), sort_keys=True, indent=2) + "\n"
    path = HERE / "readings.json"
    if o.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print(
        "Observer 0 reads all six interior classes on two local pages; all 16 joint 0/4 readings on continuing banks verified."
    )
