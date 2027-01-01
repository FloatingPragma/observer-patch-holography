"""Pair sponsor windows from the peer marks on the actual payments."""

from collections import Counter
from dataclasses import replace
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
OFFSET = run_path(str(HERE / "offset.py"))
E = run_path(str(HERE.parent.parent / "echo.py"))
SHA = {
    "offset": "093e09e3d8e3006a5a70a7c18157c26771d81c2bf95180b4858e017858d6b3e1",
    "books": OFFSET["R"]["SHA"],
}


def releases():
    for name in ("offset", "books"):
        data = decompress((HERE / (name + ".json.gz")).read_bytes())
        assert sha256(data).hexdigest() == SHA[name]
        for n, row in enumerate(json.loads(data)):
            if name == "offset":
                pr, logs, words = row
                initial = OFFSET["PLAN"]
                pulses = OFFSET["PULSES"]
            else:
                pr, initial, logs, words = row
                pulses = OFFSET["B"]["PULSES"]
            yield name, n, pr, initial, pulses, logs, tuple(map(bytes.fromhex, words))


def register(api, a, plan, pr, pulses, logs, books, front):
    N, P, S = api
    expected, grants = P["simulate"](plan, pulses, pr)
    assert expected == books
    stock = a.stock.copy()
    for u in plan:
        stock[u] += 1
    reg, idx = S(replace(a, stock=stock), 40, 19)
    assert reg.bea == idx[19] and idx[40] == 0
    ids = {u: int(idx[u]) for u in P["IDS"]}
    assert all(a.address(u) == reg.address(v) for u, v in ids.items())
    for rev in (False, True):
        budget = Counter(ids[u] for pulse in pulses for u in pulse)
        bank = N["reserve"](N["Settlement"](reg), budget)
        end = 2 * P["TURNS"]
        bank.advance(limit=grants[0][0], reverse=rev)
        for (t, g), (z, _) in zip(grants, grants[1:] + [(end, [])], strict=True):
            assert bank.progress[0] == t
            N["advance_reserved"](bank, [ids[u] for u in g], limit=z - t, reverse=rev)
        assert bank.progress[0] == end and not bank.settled and not bank.remaining
        names = {v: u for u, v in ids.items()}
        assert (
            sorted(
                [names[int(u)], int(n)]
                for (u, n), pmt in bank.funding_log.items()
                for k in pmt
                if k == 1
            )
            == logs
        )
        assert tuple(bank.words(u).tobytes() for u in ids.values()) == books
        assert front == [
            bank.front[j, : int(bank.credit[ids[u]])].tolist()
            for j, u in enumerate((40, 19))
        ]


def received(b, pr):
    h, z = E["propagate"](pr, b)
    left = [((p - k + 1) // 3, k, other) for p, k, other in h]
    right = [((p - other + 1) // 3, other, k) for p, k, other in z]
    return left, right


def windows(channel):
    rows = [[] for _ in range(100)]
    for n, k, other in channel:
        slot, pos = divmod(n - 1, 64)
        if 24 <= pos < 44:
            rows[slot].append((pos - 24, k, other))
    assert all(len(row) == 10 for row in rows)
    return rows


def match(groups, other):
    """Accept excerpts in arbitrary order, with only within-excerpt turns."""
    by_id = {k: (group, t, peer) for group in other for t, k, peer in group}
    assert len(by_id) == sum(map(len, other))
    for group in groups:
        # Just one report suffices. No remote turn number is needed.
        partner = by_id[group[4][2]][0]
        assert all(by_id[peer][0] is partner for _, _, peer in group[4:])
        # Pairing also works in reverse. Check the fourth-receipt control.
        turns = {k: t for t, k, _ in group}
        assert partner[4][2] in turns
        fourth = by_id.get(group[3][2])
        assert fourth is None or fourth[0] is partner
        # Follow the reported credit back once more. The resulting
        # bracket uses only local turn differences and credit identity.
        spans = []
        for t, k, peer in group[5:]:
            _, _, prior = by_id[peer]
            assert prior < k
            spans.append(t - turns[prior] if prior in turns else None)
        assert all(spans[1:])
        yield partner, fourth is None, spans[0] is None, spans[-1]


def check(native=False):
    if native:
        M = run_path(str(HERE / "acquire.py"))
        SWAP = run_path(str(HERE.parent.parent / "register.py"))["SWAP"]
        setup = M["A"]["apparatus"]
        api = M["A"]["N"], M["P"], SWAP
        apps = {pr: setup(pr) for pr in (False, True)}
        assert all(a.bea == 5 and tuple(a.sources) == (19, 40) for a in apps.values())
    counts = Counter()
    for name, ix, pr, initial, pulses, logs, b in releases():
        a, z = received(b, pr)
        # A distinct, conditional comparison. Set 19's origin to zero and
        # assume a common constant rate, dating 40's receipts by t + d.
        # Each carried credit precedes the receipt at which it is known.
        lo = max(a[peer - 1][0] - t for t, _, peer in z if peer)
        hi = min(t - z[peer - 1][0] for t, _, peer in a if peer)
        assert (lo, hi) == (-3, 2)
        if native:
            front = [[w for _, _, w in row] for row in (z, a)]
            register(api, apps[pr], initial, pr, pulses, logs, b, front)
        for sponsor, local, peer in ((19, a, z), (40, z, a)):
            groups, other = windows(local), windows(peer)
            for i, (paired, miss, short, width) in enumerate(
                match(groups, other[::-1])
            ):
                # Only the scorer can see the original pairing.
                assert paired is other[i]
                counts[sponsor, "paired"] += 1
                counts[sponsor, "fourth missed"] += miss
                counts[sponsor, "sixth unbracketed"] += short
                counts[sponsor, width] += 1
                if name == "offset" and ix == 0 and i == 5:
                    print(sponsor, groups[i], width, flush=True)
    for sponsor, miss, short in ((19, 56, 522), (40, 668, 524)):
        assert counts[sponsor, "paired"] == 16200
        assert counts[sponsor, "fourth missed"] == miss
        assert counts[sponsor, "sixth unbracketed"] == short
        assert {w for (s, w) in counts if s == sponsor and isinstance(w, int)} == set(
            range(5, 13)
        )
        print(sponsor, {k: v for (s, k), v in counts.items() if s == sponsor})


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check("--native" in sys.argv)
