"""Read ternary source inventories and test the two gate journals against them."""

import argparse
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from weights import calibration, instrument, response  # noqa: E402
from find_control import select  # noqa: E402


def archive(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def signed(x):
    return (x + 1) % 3 - 1


def decode(words, ids, edges, priority, pos):
    """Compare actual journal payloads in order on each working contact."""
    issues = defaultdict(list)
    receipts = defaultdict(list)
    hands = defaultdict(list)
    received = Counter()
    for name, history in words.items():
        u = int(name)
        i = pos[u]
        for word in bytes.fromhex(history):
            slot = word % 8
            if slot < 3:
                j = edges[i][slot]
                v = ids[j] if j < len(ids) else -1
                issues[u, v].append(word // 8)
                hands[u].append(slot)
            else:
                assert slot < 6
                v = priority[i][slot - 3]
                receipts[v, u].append(word // 8)
                received[u] += 1
    assert {k: v for k, v in issues.items() if k[1] >= 0} == receipts
    return hands, received


def first_issues(words, sites, ids, edges, priority, pos):
    out, _ = decode(words, ids, edges, priority, pos)
    assert set(out) == set(sites) and all(len(sides) == 1 for sides in out.values())
    return {u: a[0] for u, a in out.items()}


def test_reopened_gate(old, ids, edges):
    _, _, free, w = response((0, 5))
    residuals = {}
    for g in (0, 5):
        residuals[g] = {k: sum(w[j].get(k, 0) for j in edges[g]) % 3 for k in free}
    assert not any(residuals[0].values()) and any(residuals[5].values())
    assert len(free) == len(response()[2]) + 1
    choices = [
        (g, k, r) for g, table in residuals.items() for k, r in table.items() if r
    ]
    g, k, r = choices[0]
    trial = next(
        t
        for t in old["trials"]
        if t["source"] == 3
        and t["dose"]
        and t["release"][0] == g
        and len(t["release"]) == 2
    )
    books = trial["phases"][1]["gateNeighbourBooks"]
    words = bytes.fromhex(books[str(g)])
    credits = trial["phases"][0]["gateEndCredits"][(0, 5).index(g)]
    payments = []
    for word in words:
        if word % 8 >= 3:
            credits += 1
        else:
            v = ids[edges[g][word % 8]]
            side = old["priority"][ids.index(v)].index(g)
            matched = [
                a // 8 for a in bytes.fromhex(books[str(v)]) if a % 8 == 3 + side
            ]
            assert matched[0] == word // 8
            payments.append(dict(paid=v, credit=credits))
            if len(payments) == 3:
                break
    assert len({p["paid"] for p in payments}) == 3
    return dict(
        heldDimension=len(free),
        gate=g,
        freeCoordinate=ids[k],
        firstThreePayments=payments,
        inventoryChange=signed(r),
    )


def read():
    ids, edges, q, offsets, reporters, enrolled = instrument()
    _, _, free, w = response()
    _, _, _, _, _, _, survey = calibration()
    raw = archive(HERE / "books.json.gz")
    old = archive(HERE.parent / "books.json.gz")
    assert raw["parent"] == old["parentDigest"] == survey["parent"]["postflight"]
    assert raw["gates"] == old["gates"] == [0, 5]
    assert raw["openingCredits"] == old["openingGateCredits"]
    priority = old["priority"]
    sites = [ids[i] for i in reporters]
    pos = {u: i for i, u in enumerate(ids)}
    assert sites == raw["reporters"]
    assert len(free) == 62 and sum(map(bool, w)) == 3014
    assert not any(w[pos[u]] for u in (3, 5, 7, 18))
    (ref,) = w[0]

    def forced(u):
        row = w[pos[u]]
        if row.keys() <= {ref}:
            return signed(q[pos[u]])
        return None

    blank, *shots = raw["trials"]
    assert blank["donor"] is None and blank["dose"] == 0 and not blank["shot"]
    previous = first_issues(blank["assay"], sites, ids, edges, priority, pos)
    assert all(a == old["openingHand"][pos[u]] for u, a in previous.items())
    assert [(t["donor"], t["dose"]) for t in shots] == [
        (u, n) for u in enrolled for n in (1, 2, 3)
    ]
    control = archive(HERE / "control.json.gz")
    assert all(control[k] == raw[k] for k in raw if k != "trials")
    dose, donors, incoming = select()
    assert [(t["donor"], t["dose"]) for t in control["trials"]] == [
        (u, dose) for u in donors
    ]
    transfer = archive(HERE / "transfer.json.gz")
    assert all(transfer[k] == raw[k] for k in raw if k != "trials")
    assert [(t["donor"], t["dose"]) for t in transfer["trials"]] == [
        (u, dose) for u in enrolled if u not in donors
    ]
    outside = sorted(set(ids) - set(enrolled) - {0, 5})

    def passive_count(t, u):
        return sum(b % 8 >= 3 for b in bytes.fromhex(t["shot"].get(str(u), "")))

    observer = next(
        u for u in outside if len({passive_count(t, u) for t in control["trials"]}) == 3
    )
    assert observer == 61
    outcomes = []
    followups = []
    local_sources = [s for s in enrolled if q[pos[s]]]
    for t in shots + control["trials"] + transfer["trials"]:
        source, dose = t["donor"], t["dose"]
        out, ins = decode(t["shot"], ids, edges, priority, pos)
        for u in set(ins) | set(out) | {source}:
            delta = ins[u] - len(out.get(u, ())) + (dose if u == source else 0)
            assert delta == (ins[u] if u in (0, 5) else 0)
        assert not out.get(0) and not out.get(5)
        after = first_issues(t["assay"], sites, ids, edges, priority, pos)
        turn = 0
        for i in reporters:
            u = ids[i]
            assert after[u] == (previous[u] + len(out.get(u, ()))) % 3
            turn += offsets[i][after[u]] - offsets[i][previous[u]]
        measured = signed(turn + q[0] * ins[0] + q[5] * ins[5])
        assert measured == signed(q[pos[source]] * dose)
        local_assay = signed(
            sum(q[pos[s]] * (len(out.get(s, ())) - ins[s]) for s in local_sources)
        )
        assert local_assay == measured
        outcomes.append(
            dict(
                station=source,
                dose=dose,
                sourceUnit=forced(source),
                assay=measured,
                handChange=signed(turn),
                passiveCount=ins[observer],
                held=[ins[0], ins[5]],
                books=[t["shot"].get(str(u), "") for u in (0, 5)],
            )
        )

        if "tasks" in t:
            item = outcomes[-1]
            assert (
                tuple(
                    tuple(
                        priority[pos[g]][word % 8 - 3] for word in bytes.fromhex(book)
                    )
                    for g, book in zip((0, 5), item["books"])
                )
                == incoming
            )
            tasks = []
            for g in (0, 5):
                task = t["tasks"][str(g)]
                issued, delivered = decode(task, ids, edges, priority, pos)
                assert set(issued) == {g} and len(issued[g]) == 1
                dest = ids[edges[pos[g]][issued[g][0]]]
                assert ins[g] == 1 and delivered == {dest: 1}
                tasks.append(
                    dict(
                        payer=g,
                        payee=dest,
                        credit=raw["openingCredits"][(0, 5).index(g)] + ins[g],
                    )
                )
            followups.append(
                dict(
                    station=source,
                    dose=dose,
                    compactGateWords=item["books"],
                    receipts=item["held"],
                    inventory=measured,
                    doorContribution=signed(turn),
                    tasks=tasks,
                )
            )
    assert [t["inventory"] for t in followups] == [-1, 0, 1]
    assert len({tuple(t["compactGateWords"]) for t in followups}) == 1
    assert all(t["tasks"] == followups[0]["tasks"] for t in followups)
    assert all(t["tasks"] == control["trials"][0]["tasks"] for t in control["trials"])
    training = outcomes[len(shots) : len(shots) + len(donors)]
    lookup = {t["passiveCount"]: t["assay"] for t in training}
    assert lookup == {5: -1, 6: 0, 4: 1}
    held = outcomes[-len(transfer["trials"]) :]

    def evaluate(rows):
        scores = Counter()
        for s in rows:
            guess = lookup.get(s["passiveCount"])
            scores[
                "unseen"
                if guess is None
                else "correct"
                if guess == s["assay"]
                else "wrong"
            ] += 1
        return dict(scores)

    # Compare complete local payload/door sequences at fixed funding. Require
    # real arrivals and source signs invariant under every normalized inventory.
    classes = defaultdict(list)
    for t in outcomes[: len(shots)]:
        if t["sourceUnit"] is not None:
            classes[t["dose"], tuple(t["books"])].append(t)
    examples = []
    for (dose, key), group in classes.items():
        choices = {}
        for t in group:
            choices.setdefault(str(t["assay"]), t["station"])
        if key[0] and len(choices) >= 2:
            examples.append(
                dict(
                    dose=dose,
                    gateBooks=key,
                    readings=choices,
                    receipts=group[0]["held"],
                )
            )
    enrolled_signs = {str(s): forced(s) for s in enrolled}
    return dict(
        ordinaryDimension=len(free),
        sitesWithSomeNonzeroWeight=sum(map(bool, w)),
        calibratedCoordinate=ids[ref],
        reporters=len(reporters),
        localSourceReporters=local_sources,
        passive=dict(
            observer=observer,
            lookup=lookup,
            all=evaluate(held),
            forced=evaluate([v for v in held if v["sourceUnit"] is not None]),
            calibrationDependent=evaluate([v for v in held if v["sourceUnit"] is None]),
        ),
        sourceCounts={
            str(s): sum(x == s for x in enrolled_signs.values())
            for s in (1, 0, -1, None)
        },
        gateOpeningCredits=raw["openingCredits"],
        reopening=test_reopened_gate(old, ids, edges),
        trials=len(raw["trials"]),
        selectedControl=followups,
        returningPayers=incoming,
        bestEqualPriorGateOnlyAccuracy="1/3",
        gateCollisions=examples,
        shots=outcomes,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    result = read()
    raw = json.dumps(result, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print({k: v for k, v in result.items() if k != "shots"})
