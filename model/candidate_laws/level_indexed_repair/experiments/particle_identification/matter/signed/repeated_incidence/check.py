"""Read the tested work bond and the two signed inventories from witnessed payments."""

import argparse
from collections import Counter, deque
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
common = runpy.run_path(
    str(HERE.parents[3] / "collective_current/signed_source/two_turns/read.py")
)
meter, read_books = common["meter"], common["read_books"]


def signed(n):
    return (n + 1) % 3 - 1


def trace(books, issuer, roster):
    local, paid = read_books(books, roster)
    pending = {
        z: deque(v for k, v, _ in events if k == "out") for z, events in local.items()
    }
    path = [issuer]
    while pending.get(path[-1]):
        path.append(pending[path[-1]].popleft())
    assert len(path) == 1 + sum(paid.values()) and all(t == 0 for u, v, t in paid)
    return path, local, paid


def assay(probe, roster, offsets):
    local, _ = read_books(probe, roster)
    sides = {}
    for u, table in offsets.items():
        (payee,) = [z for k, z, t in local[u] if k == "out"]
        sides[u] = table[roster[str(u)][0].index(payee)]
    assert {
        u for u, actions in local.items() if any(k == "out" for k, _, _ in actions)
    } == set(offsets)
    return sides


def check():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    report = []
    pairs = {}
    cross = set()
    count = 0
    launched = []
    common_leads = {}
    for setup in data["settings"]:
        p = setup["priority"]
        v, a, b, u, tails = setup["mount"]
        broken = setup["broken"]
        roster = data["rosters"][p]
        q, offsets = meter(roster, data["support"], data["reporters"])
        base = assay(setup["blank"], roster, offsets)
        assert (
            len(q) == 36
            and len(base) == 85
            and [signed(q.get(z, 0)) for z in data["park"]] == [0, 1, -1]
        )
        charge = signed(q[v])
        assert charge == ({32670726: -1, 32674326: 1}[v])
        assert not any(q.get(z, 0) for z in (a, b, u))
        for row in setup["rows"]:
            emitter = row["src"]
            park = row["park"]
            leads = setup.get("leads")
            n = 1 if leads else (u, a, b).index(emitter)
            prefix = []
            if leads:
                assert park is None and len(set(map(len, leads))) == 1
                assert len(leads[0]) - 1 == ({32670726: 11, 32674326: 13}[v])
                assert [signed(q.get(lead[0], 0)) for lead in leads] == [0, 1, -1]
                lead = next(z for z in leads if z[0] == emitter)
                assert lead[-1] == a
                prefix = lead[:-1]
                if v == 32670726:
                    assert leads[1][1:] == leads[2][1:]
            # Full expected path BEFORE the common U→V issue, including actual returns to V.
            if n == 0:
                path = [u]
            elif n == 1:
                path = [a, v, a, *tails[0]]
            else:
                path = [b, v, a, v, b, *tails[1]]
            path = prefix + path + [v]
            assert len(row["legs"]) == 1 + int(broken)
            grants = Counter([emitter])
            spent = Counter()
            all_local = {}
            if park is not None:
                grants[park] += 1
            if broken:
                assert n > 0
                grants[u] += 1
            for j, block in enumerate(row["legs"]):
                seen, local, paid = trace(block, emitter if j == 0 else u, roster)
                expected = (path[:-2] if j == 0 else [u, v]) if broken else path
                assert seen == expected
                spent.update(paid)
                for z, events in local.items():
                    all_local.setdefault(z, []).extend(events)
            assert spent[u, v, 0] == 1
            ustory = all_local[u]
            assert ustory[-1] == ("out", v, 0)
            issue_credit = sum(k == "in" for k, _, _ in ustory)
            assert issue_credit == int(n != 0 and not broken)
            if n:
                assert spent[tails[n - 1][-2], u, 0] == int(not broken)
            # Only neighbours' issues up to and including the common event enter this count.
            crossings = sum(spent[z, v, 0] for z in (a, b, u))
            assert crossings == n + 1 and all_local[v][-1] == ("in", u, 0)
            before = signed((crossings - 1) * q[v])
            delta = grants.copy()
            for (src, dest, t), amount in spent.items():
                delta[src] -= amount
                delta[dest] += amount
            expected_delta = Counter([v])
            if park is not None:
                expected_delta[park] += 1
            if broken:
                expected_delta[tails[n - 1][-2]] += 1
            assert delta == expected_delta
            last = assay(row["inventory"], roster, offsets)
            total = signed(
                sum((last[z] - base[z] + q.get(z, 0) * delta[z]) for z in last)
            )
            local_after = signed(last[v] - base[v] + q[v] * delta[v])
            assert total == signed(
                q.get(emitter if leads else park, 0)
            ) and local_after == signed(before + charge)
            assert signed(last[v] - base[v]) == before
            hits = []
            payees = []
            for slot, task in enumerate(row["work"]):
                local, paid = read_books(task["books"], roster)
                assert task["funded"] == (slot == 2) and task["status"] == (
                    8 if slot == 1 else 0
                )
                if slot == 1:
                    assert not paid
                    continue
                (((payer, payee, tag), amount),) = paid.items()
                assert (payer, tag, amount) == (v, 0, 1) and local[payee] == [
                    ("in", v, 0)
                ]
                hits.append(int(payee == u))
                payees.append(payee)
            assert payees == [(a, b, u)[n], (a, b, u)[(n + 1) % 3]]
            contrast = hits[0] - hits[1]
            assert contrast == [0, -1, 1][n] == -charge * before
            cross.add((v, p, broken, bool(leads), total, before))
            pair = (p, v, park, n, emitter)
            if broken:
                ref = pairs[pair]
                assert ref["work"] == row["work"]
            else:
                pairs[pair] = row
            if leads:
                key = (v, p, broken)
                assert common_leads.setdefault(key, row["work"]) == row["work"]
                if p == 0 and not broken:
                    launched.append(
                        dict(
                            receiver=v,
                            source=emitter,
                            leadToWriter=lead,
                            whole=total,
                            regionalBefore=before,
                            work=contrast,
                            reverseHits=hits,
                        )
                    )
            if p == 0 and park == data["park"][0]:
                report.append(
                    dict(
                        receiver=v,
                        upstream=u,
                        writer=emitter,
                        split=broken,
                        earlierVisits=n,
                        paths=(path[:-2], [u, v]) if broken else [path],
                        commonIssueCredit=issue_credit,
                        commonIntakeCredit=crossings,
                        calibratedStockWeight=charge,
                        before=before,
                        after=local_after,
                        whole=total,
                        workPayees=payees,
                        targetHits=hits,
                        earlyMinusLate=contrast,
                    )
                )
            count += 1
    assert count == 84 and len(pairs) == 48 and len(cross) == 84
    return dict(
        trials=count,
        continuous=len(pairs),
        interrupted=count - len(pairs),
        reporters=85,
        actuallyLaunched=24,
        signedLaunches=launched,
        examples=report,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    reading = check()
    raw = json.dumps(reading, indent=2) + "\n"
    p = HERE / "readings.json"
    if args.record:
        p.write_text(raw)
    assert p.read_text() == raw
    print(
        reading["continuous"],
        "continuous and",
        reading["interrupted"],
        "interrupted comparisons.",
    )
