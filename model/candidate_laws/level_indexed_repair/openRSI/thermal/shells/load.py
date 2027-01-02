"""Check the work assay, loaded prediction and restored probe chains in WORK_LOAD.md."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DIGEST = "f3a27ee1ff73f3aa979bd28a8b4adc6270eb3c68db7efceba734e442b946f1fe"
PLAN = run_path(str(HERE / "acquire_load.py"))
M = run_path(str(HERE / "moments.py"))
P = run_path(str(HERE / "prediction.py"))


def source(before, rev, links, inner, rim):
    # Only the signed rim books and a cyclic report per interior worker.
    signed = [[v, before[v].hex()] for v in sorted(rim)]
    reports = []
    for u in sorted(inner):
        issued = [w % 8 for w in before[u] if w % 8 < 3]
        reports.append([u, issued[0], (issued[0] + len(issued)) % 3])
    _, _, w = M["read"]((signed, reports), rev, links, inner, rim)
    mu = M["sweep"](w, links, inner, rim)
    assert min(mu.values()) > 0
    return mu


def loaded(mu, links, hand, inner, seats, sink):
    q = P["reduce_profile"](mu, links, inner)
    # The first arriving unit at each empty load cannot be spent.
    unfilled = set(seats)
    stack = [u for u, n in q.items() for _ in range(n)]
    paid = Counter()
    leak = 0
    while stack:
        u = stack.pop()
        while u != sink and u not in unfilled:
            k = (hand[u] + paid[u]) % 3
            paid[u] += 1
            u = links[u][k]
        if u == sink:
            leak += 1
        else:
            unfilled.remove(u)
    assert min(paid[u] for u in inner) > 0
    # Certify last paid doors. A last issue to a newly filled load can
    # terminate a path even though the load is not the collector.
    checked = set()
    for u in paid:
        seen = set()
        while u in paid and u not in checked:
            assert u not in seen
            seen.add(u)
            u = links[u][(hand[u] + paid[u] - 1) % 3]
        checked.update(seen)
    jobs = {u: links[u][(hand[u] + paid[u]) % 3] for u in seats - unfilled}
    assert sink not in jobs.values() and len(jobs) + leak == sum(mu.values())
    return paid, jobs, leak


def contacts(books, links, slots, hand, prior):
    # Match the directed ordinal and carried mask for every internal payment.
    sent, received = defaultdict(bytearray), defaultdict(bytearray)
    paid = Counter()
    leak = 0
    for u, book in books.items():
        for w in book:
            mask, k = divmod(w, 8)
            if k < 3:
                assert k == (hand[u] + prior[u] + paid[u]) % 3
                paid[u] += 1
                v = links[u][k]
                if v in links:
                    sent[u, v].append(mask)
                else:
                    leak += 1
            else:
                received[slots[u][k - 3], u].append(mask)
    assert sent == received
    return paid, leak


def check():
    PLAN["forecast"]()
    raw = decompress((HERE / "load.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    sink, links, hand, inner, arrays, menu = PLAN["setup"]()
    rim = {v for u in inner for v in links[u]} - inner
    outside = set(links) - inner
    assert len(rim) == 50 and len(arrays[7]) == 205 and len(arrays[9]) == 265
    assert all(all(v in links and v % 2 for v in links[u]) for u in arrays[9])
    clean = decompress((HERE / "moments.json.gz").read_bytes())
    assert sha256(clean).hexdigest() == M["DIGEST"]
    references = json.loads(clean)
    results = {}
    for rev, (flag, trials), (priority, ref) in zip(
        (False, True), json.loads(raw), references, strict=True
    ):
        assert rev == flag == priority
        slots = {
            u: sorted((v for v in row if v in links), reverse=rev)
            for u, row in links.items()
        }
        for (r, name), (radius, key, rows, chains) in zip(
            PLAN["TRIALS"], trials, strict=True
        ):
            assert (r, name) == (radius, key)
            seats = arrays[r]
            before = dict.fromkeys(links, b"")
            after = before.copy()
            assert len(rows) == len({u for u, _, _ in rows})
            for u, n, h in rows:
                w = bytes.fromhex(h)
                assert u in links and 0 <= n <= len(w)
                before[u], after[u] = w[:n], w[n:]
            if name == "blank":
                assert not any(before.values()) and not any(after.values())
                assert list(map(len, chains)) == [2876, 1178, 3072, 252]
                continue

            # Predict without the grant list, new load issues or probe records.
            mu = source(before, rev, links, inner, rim)
            paid, forecast, loss = loaded(mu, links, hand, inner, seats, sink)
            counts, prediction = P["predict"](mu, inner, links, hand)

            # Only each load's first new sign can earn a job.
            jobs = {
                u: links[u][after[u][0] % 8]
                for u in seats
                if after[u] and after[u][0] % 8 < 3
            }
            assert jobs == forecast and prediction == chains
            first, leak = contacts(before, links, slots, hand, Counter())
            second, drained = contacts(after, links, slots, hand, first)
            assert all(first[u] == paid[u] for u in outside)
            assert all(first[u] + second[u] == counts[u][1] for u in outside)
            assert all((first[u] - paid[u]) % 3 == 0 for u in inner)
            assert loss == leak and drained == len(jobs)
            if name in ref:
                _, _, w = M["read"](ref[name], rev, links, inner, rim)
                assert mu == M["sweep"](w, links, inner, rim)

            # Audit the intervention after reading all held outcomes.
            grants = menu[name]
            assert set(grants) <= inner and sum(grants.values()) == sum(mu.values())
            for u in links:
                net = len(before[u]) - 2 * first[u] + grants.get(u, 0)
                assert net == int(u in jobs)
                assert net + len(after[u]) - 2 * second[u] == 0
            assert results.setdefault((r, name), jobs) == jobs
            print(
                r,
                name,
                len(jobs),
                leak,
                sum(first[u] for u in seats),
                list(map(len, chains)),
            )

    north = results[9, "north"]
    inside = results[9, "inside"]
    assert len(north) == 187 and north.keys() == inside.keys()
    assert {u: (v, inside[u]) for u, v in north.items() if inside[u] != v} == {
        1344: (1251, 1231),
        1580: (1709, 1457),
        1584: (1713, 1461),
    }
    low = results[9, "low"]
    assert set(north) - set(low) == {1350} and len(low) == 186 and north[1350] == 1471
    thin = results[7, "north"]
    moved = results[7, "inside"]
    assert len(thin) == 183 and len(moved) == 182
    assert set(thin) - set(moved) == {1854} and thin[1854] == 1721


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
