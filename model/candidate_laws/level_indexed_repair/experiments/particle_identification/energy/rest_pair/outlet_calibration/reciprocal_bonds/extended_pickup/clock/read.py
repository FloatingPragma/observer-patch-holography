"""Predict the local books from receiver receipts and paid opening-door surveys."""

import gzip
import json
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
N, K = 32674335, 32674328
PEER = {N: K, K: N}


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def reads(raw, site):
    page = bytes.fromhex(raw.get(str(site), ""))
    assert all(w in range(3, 6) for w in page)
    return len(page)


def inspect(trial, faces, paid, warm, start, hold, align):
    hand = {}
    for fee, u, v, out, rep in trial["surveys"]:
        assert fee == 2 and faces[u][0][out] == v and faces[v][1][rep - 3] == u
        hand[u] = out
    assert set(hand) == set(PEER)
    opening = {u: reads(paid, u) for u in PEER}
    if hold:
        assert opening[hold] > 0
        opening[hold] -= 1
    predicted = defaultdict(bytearray)

    def issue(u):
        slot = hand[u]
        target = faces[u][0][slot]
        predicted[u].append(slot)
        predicted[target].append(3 + faces[target][1].index(u))
        hand[u] = (slot + 1) % 3
        return target

    def match(record):
        assert {str(u): words.hex() for u, words in predicted.items()} == record

    if align:
        assert issue(K) != N and issue(K) != N
    match(trial["setup"])
    first_cost = {u: 1 + (faces[u][0].index(PEER[u]) - hand[u]) % 3 for u in PEER}
    other = PEER[start]
    rounds_from_fuel = max(
        0,
        1
        + min(
            opening[start] - first_cost[start], opening[other] + 1 - first_cost[other]
        )
        // 2,
    )
    cuts = {
        u: reads(paid, u) + reads(warm, u) + len(predicted.get(u, b"")) for u in PEER
    }
    assert [cuts[N], cuts[K]] == trial["cuts"]
    predicted.clear()
    fuel = opening.copy()
    payer = start
    while fuel[payer]:
        fuel[payer] -= 1
        destination = issue(payer)
        if destination == PEER[payer]:
            fuel[destination] += 1
            payer = destination
    assert trial["stopped"] == payer and trial["denied"] == 8
    match(trial["books"])
    # Each address recognizes its own issues and the other clock's receipts.
    clocks = {}
    for u in PEER:
        word = bytes.fromhex(trial["books"].get(str(u), ""))
        issue_slot = faces[u][0].index(PEER[u])
        receipt_slot = 3 + faces[u][1].index(PEER[u])
        local = [
            ("out" if w == issue_slot else "in", cuts[u] + i + 1)
            for i, w in enumerate(word)
            if w in (issue_slot, receipt_slot)
        ]
        assert all(
            kind == ("out" if (i % 2 == 0) == (u == start) else "in")
            for i, (kind, _) in enumerate(local)
        )
        clocks[u] = local
    assert len(clocks[N]) == len(clocks[K])
    rounds = sum(kind == "in" for kind, _ in clocks[start])
    assert rounds == rounds_from_fuel
    return rounds, clocks


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = load(HERE / "books.json.gz")
    source = load(HERE.parent / "books.json.gz")
    redemption = load(HERE.parent / "redemption.json.gz")
    assert (
        set(data)
        == set(source)
        == set(redemption)
        == {f"{w}/{p}/{r}" for w in (3, 5) for p in (0, 1) for r in (0, 1)}
    )
    registered = {f"batch/{s}/{h}/0" for s in PEER for h in (0, K)}
    registered.update(f"blank/{N}/0/{a}" for a in (0, 1))
    registered.update(
        f"{arm}/{N}/{h}/{a}"
        for arm in ("flight", "local")
        for h in (0, N)
        for a in (0, 1)
    )
    for setting, trials in data.items():
        assert set(trials) == registered
        wit = redemption[setting]
        faces = {int(u): p for v in wit.values() for u, p in v["faces"].items()}
        for key, trial in trials.items():
            arm, s, h, a = key.split("/")
            start, hold, align = int(s), int(h), int(a)
            if arm == "batch":
                paid = source[setting]["paid"]
                warm = source[setting]["warm"]
            else:
                paid = source[setting]["singles"][arm]["paid"]
                warm = {}
            rounds, clocks = inspect(trial, faces, paid, warm, start, hold, align)
            if arm == "batch":
                expected = 72 if hold == K and start == K else 73
            else:
                expected = int(bool(align) and arm != "blank" and not hold)
            assert rounds == expected
            if arm != "batch" and not align and arm != "blank" and not hold:
                assert (
                    len(clocks[N]) == 1
                    and clocks[N][0][0] == "out"
                    and clocks[K][0][0] == "in"
                )
            if setting == "3/0/0" and arm != "local":
                print(
                    key,
                    rounds,
                    "returns, first four N and K peer entries:",
                    clocks[N][:4],
                    clocks[K][:4],
                )
        assert trials == data["3/" + setting.split("/", 1)[1]]
    print("All local books, dates and fuel-withholding controls reproduced.")


if __name__ == "__main__":
    main()
