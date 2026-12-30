"""Check each dated loan and both paid replies from the two participants' journal bytes."""

from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARMS = ("blank", "left", "right", "both", "swapped", "early-local")


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def verify_run(trial, case):
    paid = case["paidBooks"]
    state = {
        u: list(v[2:6]) for u, v in paid.items()
    }  # holding, intake count, issue count, next door
    signed = {u: [] for u in paid}

    def replay(events):
        count = 0
        for kind, *rest in events:
            if kind == "grant":
                (u,) = rest
                state[u][0] += 1
                continue
            if kind == "refused":
                u, credit, debit = rest
                assert state[u][:3] == [1, credit, debit]
                continue
            assert kind == "paid"
            u, v, w, r, debit, credit = rest[0]
            a, c = state[u], state[v]
            assert a[0] >= 2 and a[3] == w % 8
            assert v == paid[u][0][w % 8] and u == paid[v][1][(r % 8) - 3]
            assert w % 8 < 3 <= r % 8 < 6 and w // 8 == r // 8
            a[0] -= 1
            a[2] += 1
            a[3] = (a[3] + 1) % 3
            c[0] += 1
            c[1] += 1
            assert [a[2], c[1]] == [debit, credit]
            signed[u].append(w)
            signed[v].append(r)
            count += 1
        return count

    u, g, left, right = trial["sites"]
    roles = trial["sites"]
    # Stocks and next doors at the declared sign-measurement input are inferred
    # from the original paid prefix and the cyclic turn, without the state dump.
    for i, h in enumerate(roles):
        w = bytes.fromhex(case["at"]["signed"][h])
        out = [v % 8 for v in w if v % 8 < 3]
        assert out
        held = trial["initial"][i] + len(w) - 2 * len(out)
        next_door = trial["charts"][h][0][(out[-1] + 1) % 3]
        assert [held, next_door] == case["at"]["state"][i]
        if h in state:
            before = bytes.fromhex(trial["prefix"]["books"][h])
            n = sum(v % 8 < 3 for v in before)
            assert state[h][0] == trial["initial"][i] + len(before) - 2 * n
            assert state[h][1:3] == [len(before) - n, n]
    n = replay(case["commission"])
    assert state[u][0] - 1 == case["at"]["targetBudget"]
    n += replay(case["actions"])
    for h, row in paid.items():
        assert bytes(signed[h]).hex() == row[6]
        assert [state[h][0], state[h][3]] == row[7:]
    return n


def matching(copies, arm, op):
    case = copies[arm]
    return case["runs"][op]


def full_word(case, shop):
    row = case["paidBooks"][shop]
    earlier = 2 * (row[3] + row[4])
    return case["at"]["signed"][shop][:earlier] + row[6]


def audit():
    cases = load(HERE / "books.json.gz")
    old = load(HERE.parent / "wider.json.gz")
    counts = Counter()
    for rev in (0, 1):
        for delay in (0, 1):
            ref = old[f"202/44/{rev}/{delay}"]
            for i in range(3):
                cases_i = {a: cases[f"{rev}/{delay}/{a}/{i}"] for a in ARMS}
                sites = cases_i["both"]["sites"]
                target, guard, B, C = sites
                for arm, trial in cases_i.items():
                    r = ref["blank" if arm == "early-local" else arm]
                    assert trial["sites"] == sites
                    pre = trial["prefix"]
                    assert (
                        pre["tick"] == 2 + 2 * i + delay and pre["early"] == r["early"]
                    )
                    for u, w in pre["before"].items():
                        assert r["books"][u].startswith(w)
                    if arm == "early-local":
                        assert [t[:2] for t in pre["intervening"]] == [
                            [target, C],
                            [target, guard],
                            [guard, target],
                            [target, B],
                        ]
                        # Both ends of each of the four local payments sign
                        # before the ordinary arrivals from the other payers.
                        ext = {u: [] for u in sites}
                        credits = {
                            u: sum(n % 8 >= 3 for n in bytes.fromhex(pre["before"][u]))
                            for u in sites
                        }
                        debits = {
                            u: len(bytes.fromhex(pre["before"][u])) - credits[u]
                            for u in sites
                        }
                        for p, q, w, h, iss, get in pre["intervening"]:
                            assert (
                                q == trial["charts"][p][0][w % 8]
                                and p == trial["charts"][q][1][h % 8 - 3]
                            )
                            ext[p].append(w)
                            ext[q].append(h)
                            debits[p] += 1
                            credits[q] += 1
                            assert [iss, get] == [debits[p], credits[q]]
                        for u, tail in ext.items():
                            assert pre["books"][u].startswith(
                                pre["before"][u] + bytes(tail).hex()
                            )
                    else:
                        assert not pre["intervening"]
                        assert all(
                            r["books"][u].startswith(w) for u, w in pre["books"].items()
                        )
                    for label, case in trial["runs"].items():
                        counts["tickets"] += verify_run(trial, case)
                        counts["queries"] += 1
                        mode, _ = label.split("/")
                        for who in (B, C):
                            loans = [
                                t[1][1]
                                for t in case["commission"]
                                if t[0] == "paid" and t[1][0] == who
                            ]
                            assert (
                                len(loans) == 3
                                and loans[2] == target
                                and target not in loans[:2]
                            )
                        if not mode.startswith("fixed"):
                            responses = []
                            for who in (B, C):
                                who_tries = [
                                    t[0] == "paid"
                                    for t in case["actions"]
                                    if (t[0] == "paid" and t[1][0] == who)
                                    or (t[0] == "refused" and t[1] == who)
                                ]
                                responses.append(who_tries)
                            assert case["first"] == [r[0] for r in responses]
                            if "tail" in case:
                                assert all(len(r) == 2 for r in responses)
                                assert case["tail"] == [r[1] for r in responses]
                        true = (
                            arm in ("both", "swapped", "early-local")
                            or mode == "substitute"
                        )
                        assert case["at"]["emptyTarget"] == (mode != "broken")
                        assert case["at"]["targetBudget"] == (
                            3 if mode == "broken" else 2
                        )
                        if mode.startswith("fixed"):
                            assert [
                                x for x in case["commission"] if x[0] == "grant"
                            ] == [["grant", B], ["grant", C], ["grant", C]]
                            continue
                        if mode.startswith("standard") or mode == "shutter":
                            assert case["first"] == [
                                mode == "standard-B",
                                mode == "standard-C",
                            ]
                        else:
                            assert case["first"] == [not true, true] and case[
                                "tail"
                            ] == [true, not true]
                    for arm_mode in ("fixed-open/0", "fixed-shut/0"):
                        p = trial["runs"][arm_mode]
                        assert p["first"] == [
                            sum(x == ["grant", u] for x in p["actions"]) for u in (B, C)
                        ]
                    delta = [
                        s - o
                        for s, o in zip(
                            trial["runs"]["fixed-shut/0"]["first"],
                            trial["runs"]["fixed-open/0"]["first"],
                        )
                    ]
                    assert delta == (
                        [0, 1] if arm in ("both", "swapped", "early-local") else [1, 0]
                    )
                    counts["equal-budget differences"] += 1
                rank = cases_i["both"]["charts"][B][1].index(target)
                assert rank in (0, 2)
                for direction in (0, 1):
                    joint = matching(cases_i, "both", f"science/{direction}")
                    late = matching(cases_i, "blank", f"substitute/{direction}")
                    early = matching(cases_i, "early-local", f"science/{direction}")
                    for replacement in (late, early):
                        assert replacement["at"]["state"] == joint["at"]["state"]
                        assert replacement["actions"] == joint["actions"]
                    assert (
                        late["commission"][2:]
                        == joint["commission"]
                        == early["commission"]
                    )
                    chosen = early if rank == 0 else late
                    assert full_word(chosen, B) == full_word(joint, B)
                    assert full_word(chosen, C) == full_word(joint, C)
                    assert (
                        chosen["at"]["signed"][target] != joint["at"]["signed"][target]
                    )
                    assert chosen["at"]["signed"][guard] != joint["at"]["signed"][guard]
                    counts["two matching entire probe books"] += 1
                    if i == 2:
                        x, y = (
                            bytes.fromhex(v["at"]["signed"][B]) for v in (late, joint)
                        )
                        j = next(
                            k
                            for k, (a, b) in enumerate(zip(x, y, strict=True))
                            if a != b
                        )
                        assert j + 1 == 32 + 6 * delay
                        assert [
                            cases_i["both"]["charts"][B][1][v % 8 - 3]
                            for v in (x[j], y[j])
                        ] == ["62793", "62737"]
                counts["pairs at enrolled cuts"] += 1
    assert (
        counts["pairs at enrolled cuts"] == 12
        and counts["two matching entire probe books"] == 24
    )
    return dict(counts)


if __name__ == "__main__":
    assert __debug__
    print(audit())
