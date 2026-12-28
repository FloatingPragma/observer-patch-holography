"""Rebuild the observer trials from the bundled opening and public native service."""

from hashlib import sha256
from copy import deepcopy
from pathlib import Path
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
from continuation import advance_reserved, reserve
from engine import Settlement, prepare
from check import digest, load
from cold import predict as predict_cold, compare as compare_cold
from field import OccupationCircuit, local_books, reread
from geometry import concatenate


def snapshot(bank):
    return bank.credit.copy(), bank.debit.copy(), bank.sent.copy()


def books(bank, previous):
    credits, debits, issues = previous
    current = bank.debit + bank.credit
    result = {}
    for home in map(int, np.flatnonzero(current > credits + debits)):
        start = bank.start[home]
        result[str(home)] = dict(
            credit=int(credits[home]),
            debit=int(debits[home]),
            sent=issues[home].tolist(),
            near=bank.near[home].tolist(),
            priority=bank.priority[home].tolist(),
            words=bank.tape[
                start + credits[home] + debits[home] : start + current[home]
            ]
            .tobytes()
            .hex(),
        )
    return result


def pay(bank, grants):
    snap = snapshot(bank)
    advance_reserved(bank, grants)
    assert bank.settled and np.all(bank.stock[bank.a.active] == 1)
    return books(bank, snap)


def field_and_flight(muted=False):
    capture = load("reserve-trials.json.gz")
    provenance = load("recoil.json")["preparation"]
    expected = load("field.json")["arms"]
    label_report = load("muted-readings.json")
    params = dict(level=202, placement=1, seed=1499, stock=4, reverse_priority=True)
    mesh = prepare(**params, mute_fifth=muted)
    cold_words = predict_cold(mesh, [0, mesh.bea], 256)
    root = Settlement(mesh).advance()
    opening = "muted" if muted else "unmuted"
    expected_opening = label_report["mutedOpening"] if muted else provenance["root"]
    assert root.fingerprint() == expected_opening
    cold_result = compare_cold(root, cold_words, 256)
    assert (
        json.loads(json.dumps(cold_result))
        == label_report["coldPredictionsThroughCredit256"][opening]
    )
    if muted:
        other = Settlement(prepare(**params)).advance()
        assert np.array_equal(root.tape, other.tape & 127)
        assert len(root.tape) == label_report["initialWordsChecked"]
        print("Both initial settlements match bit projection on all 13,268,956 words.")
        del other
    shell = [int(v) for home in (0, 2) for v in mesh.near[home]]
    assert shell == provenance["externalShell"]
    parents = capture["cases"]["15"]
    initial = OccupationCircuit(mesh, root)
    initial.release(shell)
    for _ in range(14):
        initial.release([0])
    post = None
    for mode, extra in (("withheld", []), ("funded", [19]), ("mixed", [8])):
        bank = reserve(root, shell + [0] * 15 + extra)
        advance_reserved(bank, shell)
        for _ in range(14):
            advance_reserved(bank, [0])
        start = snapshot(bank)
        payer, side, ordinal = provenance["triggerTicket"]
        assert mesh.near[payer, side] == 8 and bank.sent[payer, side] == ordinal - 1
        advance_reserved(bank, [0], limit=1)
        while bank.sent[payer, side] < ordinal:
            assert not bank.settled
            advance_reserved(bank, limit=1)
        assert bank.stock[8] == 2 and bank.stock[19] == 1
        trigger = snapshot(bank)
        if not muted:
            assert books(bank, start) == parents["prefix"]
        advance_reserved(bank, extra)
        actual = books(bank, start)
        if muted:
            assert actual == load("muted-books.json.gz")[mode]
        else:
            assert books(bank, trigger) == parents["arms"][mode]
            assert actual == concatenate(parents["prefix"], parents["arms"][mode])
        predicted = deepcopy(initial)
        events, ticket, collected = predicted.release([0], mode)
        assert local_books(initial, events) == actual
        if muted:
            assert digest(actual) == label_report["arms"][mode]["nativeBookSHA256"]
        else:
            assert digest(actual) == expected[mode]["booksSHA256"]
        assert collected == expected[mode]["collections"]
        observations = reread(initial, actual, events, ticket, mode)
        assert all(expected[mode][k] == v for k, v in observations.items())
        if mode == "funded":
            if not muted:
                assert bank.fingerprint() == provenance["postflight"]
            post = bank
    assert post is not None
    print(
        f"{opening.capitalize()} cold prefix, grant-15 arms and all 23,083 future words regenerated."
    )
    return post


def recoil(parent):
    raw = load("recoil-books.json.gz")
    reports = load("recoil.json")["runs"]
    pair = ("34-for-8", "8-for-34")
    stopped = {}
    for name, menu in raw.items():
        doses = [s for batch in menu["exposures"] for s in batch]
        bank = reserve(parent, doses + [19])
        for batch, expected in zip(menu["exposures"], menu["trials"], strict=True):
            assert pay(bank, batch) == expected
        mechanical = (
            bank.stock[bank.a.active].tobytes() + bank.hand[bank.a.active].tobytes()
        )
        assert sha256(mechanical).hexdigest() == reports[name]["workingMechanicsSHA256"]
        assert pay(bank, [19]) == menu["probe"]
        if name in pair:
            # Use a full, unpadded stopped bank for independent further continuations.
            state = reserve(parent, doses)
            for batch in menu["exposures"]:
                advance_reserved(state, batch)
            stopped[name] = state
    x, y = [stopped[key] for key in pair]
    for k in (
        "near",
        "priority",
        "stock",
        "hand",
        "mask",
        "page",
        "offer",
        "ack",
        "known",
        "direct",
        "first",
    ):
        assert np.array_equal(getattr(x, k), getattr(y, k))
    assert x.progress[0] % 2 == y.progress[0] % 2 and x.progress[1] == y.progress[1]
    assert all(x.mask[x.a.active] == 31)
    frozen = load("passive-report.json")
    changed = []
    for u in map(int, np.flatnonzero(x.a.active)):

        def prior_books(bank):
            start = bank.start[u]
            return bank.tape[start : start + bank.credit[u] + bank.debit[u]].tobytes()

        if prior_books(x) != prior_books(y):
            changed.append(u)
    assert changed == frozen["changedPriorLocalCompactBooks"]
    assert 0 not in changed and 5 not in changed
    for k in ("credit", "debit", "sent"):
        offsets = getattr(x, k) - getattr(y, k)
        assert {str(i): v.tolist() for i, v in enumerate(offsets) if v.any()} == frozen[
            "firstMinusSecondAbsoluteOffsets"
        ][k]
    for i, u in enumerate((0, 5)):
        assert x.credit[u] == y.credit[u] and x.debit[u] == y.debit[u]
        assert np.array_equal(x.sent[u], y.sent[u])
        assert np.array_equal(x.front[i, : x.credit[u]], y.front[i, : y.credit[u]])
    futures = []
    for tag, state in zip(pair, (x, y), strict=True):
        driven = reserve(state, [19, 8, 0, 5])
        first = pay(driven, [19, 8])
        donor = 0 if bytes.fromhex(first["19"]["words"])[0] & 7 == 2 else 5
        second = pay(driven, [donor])
        future = [
            {u: b["words"] for u, b in event.items()} for event in (first, second)
        ]
        futures.append(future)
        assert [digest(w) for w in future] == frozen["commonAdaptiveControl"][
            "identicalCompactSHA256"
        ]
        assert donor == frozen["commonAdaptiveControl"]["nextDonor"]
        prior = next(book["19"] for book in raw[tag]["trials"] if "19" in book)
        first_donor = prior["priority"][(bytes.fromhex(prior["words"])[0] & 7) - 3]
        target = next(
            row
            for row in frozen["announcedDifference"]
            if row["firstDonorAt19"] == first_donor
        )
        grants = [19] if first_donor == 34 else []
        driven = reserve(state, [*grants, 0])
        if grants:
            assert pay(driven, grants) == raw[tag]["probe"]
        probe = pay(driven, [0])["0"]
        op = bytes.fromhex(probe["words"])[0] & 7
        assert (
            op < 3
            and dict(
                ownIssueVersion=probe["credit"] + probe["debit"] + 1,
                ownIssueCredit=probe["credit"],
                firstPayee=probe["near"][op],
            )
            == target["adaInterrogation"]
        )
    assert futures[0] == futures[1]
    print(
        "All nine recoil preparations regenerated, including the 1,733-transfer control and the announcements at credits 1,961 / 1,958."
    )


def shared_door(parent):
    from current_mount import measured_edges

    certified = load("green-certificate.json.gz")
    forecast = load("door-forecast.json")
    ids, edges, coverage = measured_edges(parent.a, parent)
    assert ids == certified["ids"] and edges == certified["edges"]
    assert coverage == forecast["coverage"]
    print(
        "Reconstructed all working contacts from the prior books, with 6,639,699 bilateral comparisons."
    )
    full = load("door-books.json.gz")
    metered = load("funding-books.json.gz")
    for name, trial in metered.items():
        batches = [item["sources"] for item in trial["injections"]]
        bank = reserve(parent, [u for batch in batches for u in batch])
        initial = snapshot(bank)
        pair = (
            (0, bank.near[0].tolist().index(5)),
            (5, bank.near[5].tolist().index(0)),
        )

        def crosses():
            return sum(int(bank.sent[u, j]) for u, j in pair)

        for batch, logged in zip(batches, trial["injections"], strict=True):
            before = crosses()
            advance_reserved(bank, batch)
            assert bank.settled and np.all(bank.stock[bank.a.active] == 1)
            assert crosses() - before == logged["crossings"]
        actual = books(bank, initial)
        assert {key: actual[key] for key in ("0", "5")} == trial["books"]
        if name in full:
            assert actual == full[name]
    print(
        "Native source continuations reproduce both complete door books and all four funding meters."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to reacquire the receipts.")
    source = field_and_flight()
    field_and_flight(muted=True)
    recoil(source)
    shared_door(source)
