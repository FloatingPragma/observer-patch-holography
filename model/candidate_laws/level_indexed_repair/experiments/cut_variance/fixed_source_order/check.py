"""Verify ordinary funding, bilateral source witnesses, and separately paid exterior measurements."""

import argparse
from collections import Counter
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parent
sys.path.insert(0, str(CUT / "exterior/free_probe"))
from read import after_source, book, load, trace  # noqa: E402
from read_probe import transfers  # noqa: E402


def local(state, raw, h):
    st = state[h]
    credit = st["credit"]
    rows = []
    for i, b in enumerate(raw.get(h, b""), st["credit"] + st["debit"] + 1):
        op = b & 7
        if op < 3:
            rows.append([i, credit, "pay", st["near"][op], b >> 3])
        else:
            credit += 1
            rows.append([i, credit, "hear", st["priority"][op - 3], b >> 3])
    return rows


def tag_at(state, raw, h, index):
    return raw[h][index - state[h]["credit"] - state[h]["debit"] - 1] >> 3


def source(common, arm):
    prefix = book(arm["atAdmission"])
    if not arm["eligible"]:
        assert not any(row[2] == "hear" for row in local(common, prefix, 1))
        return None
    received = [r for r in local(common, prefix, 1) if r[2] == "hear"]
    assert len(received) == 1
    row = received[0]
    payer = row[3]
    (proof,) = transfers(prefix, common, payer, 1)
    assert proof[3:] == row[:2]
    report = book(arm["report"])
    reply = next(r for r in local(common, report, 1) if r[2] == "pay" and r[0] > row[0])
    expected = {4: 4, 6: 8}.get(payer, 16)
    assert reply[4] & 28 == expected
    witness = next(
        r for r in transfers(report, common, 1, reply[3]) if r[1] == reply[0]
    )
    return dict(
        payer=payer,
        sourceTicket=proof,
        answerTo=reply[3],
        answerTicket=witness,
        answerCode=expected,
    )


def meter(state, words):
    raw = book(words)
    times = transfers(raw, state, 45, 66)
    a = times[0]
    assert tag_at(state, raw, 45, a[1]) & 8 and not tag_at(state, raw, 45, a[1]) & 16
    answers = transfers(raw, state, 66, 45)
    b = next((r for r in answers if r[1] > a[3]), None)
    if b:
        assert tag_at(state, raw, 66, b[1]) & 16 and b[3] > a[1]
    first = next(
        (e for e in local(state, raw, 45) if e[2] == "hear" and e[4] & 16), None
    )
    anyticket = (
        next((r for r in transfers(raw, state, first[3], 45) if r[3] == first[0]), None)
        if first
        else None
    )
    assert bool(anyticket) == bool(first)
    return dict(
        request=a,
        direct=b,
        sourceToIssue=a[2] - state[45]["credit"],
        toResponder=a[4] - state[66]["credit"],
        wait=b[2] - a[4] if b else None,
        elapsed=b[4] - a[2] if b else None,
        earliestPeer=first[3] if first else None,
        earliestTicket=anyticket,
        earliestElapsed=first[1] - a[2] if first else None,
    )


def comparison(state1, words1, state2, words2, h):
    raws = (book(words1), book(words2))
    rows = [local(s, b, h) for s, b in zip((state1, state2), raws)]
    # A positive difference in payer identities at a common local receipt
    # deadline; both trials must reach the deadline.
    heard = [[r for r in events if r[2] == "hear"] for events in rows]
    for i, (a, b) in enumerate(zip(*heard), 1):
        if a[3] == b[3]:
            continue
        proof = []
        for s, raw, x in zip((state1, state2), raws, (a, b)):
            p = next(t for t in transfers(raw, s, x[3], h) if t[3] == x[0])
            proof.append(dict(payer=x[3], ticket=p))
        return dict(receipt=i, proof=proof)
    return None


def verify():
    data = load(HERE / "books.json.gz")
    results = {}
    for seed, s in sorted(data.items()):
        common = {int(h): r for h, r in s["sites"].items()}
        states = {}
        details = {}
        gross = {}
        for k, arm in s["arms"].items():
            raw = book(arm["source"])
            counts = Counter(
                {
                    h: sum(1 if w & 7 < 3 else -1 for w in words)
                    for h, words in raw.items()
                }
            )
            assert counts == Counter({4: 1, 6: 1})
            gross[k] = {
                h: tuple(sum((w & 7) == op for w in words) for op in range(6))
                for h, words in raw.items()
            }
            click = source(common, arm)
            prefix = book(arm["atAdmission"])
            inventory = {4: 1, 6: 1}
            for h, words in prefix.items():
                inventory[h] = inventory.get(h, 0) + sum(
                    1 if w & 7 >= 3 else -1 for w in words
                )
            spendable = {h: n for h, n in inventory.items() if n}
            if click:
                second = 6 if k == "4" else 4
                assert spendable == {1: 1, second: 1}
            phases = states[k] = {
                phase: after_source(common, book(arm[key]))
                for phase, key in (("early", "atAdmission"), ("late", "source"))
            }
            flight, _ = trace(phases["late"], arm["flight"], 45, s["sink"])
            details[k] = dict(
                gate=click,
                spendableAfterAdmission=spendable,
                flightLength=len(flight),
                terminal=flight[-1],
                echoes={
                    phase: {d: meter(phases[phase], r) for d, r in arm[phase].items()}
                    for phase in ("early", "late")
                },
            )
        assert gross["4"] == gross["6"] and states["4"]["late"] == states["6"]["late"]
        left, right = (s["arms"][k] for k in ("4", "6"))
        assert left["flight"] == right["flight"] and left["late"] == right["late"]
        differences = {}
        if left["eligible"] and right["eligible"]:
            for d in ("0", "3"):
                differences[d] = {
                    str(h): comparison(
                        states["4"]["early"],
                        left["early"][d],
                        states["6"]["early"],
                        right["early"][d],
                        h,
                    )
                    for h in (45, 66)
                }
        results[seed] = dict(arms=details, earlyPayerComparisons=differences)
        print(
            seed,
            [
                (
                    v["gate"] and (v["gate"]["payer"], v["gate"]["answerTo"]),
                    {
                        phase: [(m["elapsed"], m["wait"]) for m in ds.values()]
                        for phase, ds in v["echoes"].items()
                    },
                )
                for v in details.values()
            ],
            differences,
            flush=True,
        )
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification needs assertions")
    data = json.dumps(verify(), indent=2, sort_keys=True) + "\n"
    dest = HERE / "readings.json"
    if args.record:
        dest.write_text(data)
    else:
        assert dest.read_text() == data
