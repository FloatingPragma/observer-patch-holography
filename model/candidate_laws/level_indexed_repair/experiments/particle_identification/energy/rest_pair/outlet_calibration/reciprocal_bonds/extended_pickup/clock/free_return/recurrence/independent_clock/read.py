"""Use signed local orders to date the reference, or show that its date is undetermined."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
N, K, B, MOTOR, P, Q = 32674335, 32674328, 32674330, 32674315, 32670725, 32670726


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def join(*slices):
    merged = defaultdict(str)
    for pages in slices:
        for u, s in pages.items():
            merged[u] += s
    return dict(merged)


def tickets(books, chart):
    nodes, out, into = defaultdict(set), defaultdict(list), defaultdict(list)
    for key, words in books.items():
        u = int(key)
        for pos, b in enumerate(bytes.fromhex(words), 1):
            node = (u, pos)
            if pos > 1:
                nodes[(u, pos - 1)].add(node)
            op = b % 8
            assert op < 6
            if op < 3:
                v = chart[u][0][op]
                out[u, v].append(node)
            else:
                v = chart[u][1][op - 3]
                into[v, u].append(node)
    assert set(out) == set(into)
    pairs = {}
    for edge, sends in out.items():
        pairs[edge] = list(zip(sends, into[edge], strict=True))
        for send, receive in pairs[edge]:
            nodes[send].add(receive)
    return nodes, pairs


def later(nodes, a, b):
    seen = set()
    todo = [a]
    while todo:
        p = todo.pop()
        if p in seen:
            continue
        seen.add(p)
        if b in nodes[p]:
            return True
        todo.extend(nodes[p] - seen)
    return False


def counts(book, chart):
    _, pairs = tickets(book, chart)
    return Counter({edge: len(exchanges) for edge, exchanges in pairs.items()})


def check(panel, rows, old, chart):
    expected = old["books"]
    assert rows["bare"]["books"] == rows["separate_withheld"]["books"] == expected
    assert rows["separate_withheld"]["jobs"] == [["refused", P]]
    assert rows["separate_early"] == rows["separate_late"]
    apart = rows["separate_early"]
    assert (
        apart["science"] == expected
        and str(P) not in expected
        and str(Q) not in expected
    )
    assert {u: w for u, w in apart["books"].items() if int(u) not in (P, Q)} == expected
    graph, events = tickets(apart["books"], chart)
    (mark,) = events[P, Q]
    before = events[K, N][0][1]
    after = events[B, N][0][1]
    assert later(graph, before, after)
    assert not any(
        later(graph, p, q) or later(graph, q, p) for p in mark for q in (before, after)
    )
    assert rows["one_turn"]["books"][str(N)] == rows["two_turns"]["books"][str(N)]
    for kind, q in (
        ("one_turn", 1),
        ("two_turns", 2),
        ("withheld", 0),
        ("clock_only", 1),
        ("disturbed", 1),
    ):
        row = rows[kind]
        assert join(row["prefix"], row["stage"], row["tail"]) == row["books"]
        purchases = [j[1] for j in row["jobs"] if j[0] == "issue"]
        stage = counts(row["stage"], chart)
        assert Counter((u, v) for u, v, *_ in purchases) == stage
        assert [(j[1], j[2]) for j in row["jobs"] if j[0] == "fund"] == [(B, 3)] + (
            [(MOTOR, 3 * q)] if q else []
        )
        assert Counter(j[1] for j in row["jobs"] if j[0] == "park") == (
            Counter(v for _, v, *_ in purchases)
            + Counter([N] * (kind == "clock_only"))
            - Counter([MOTOR] * (kind == "disturbed"))
        )
        # Every instrument issue came at the recorded local cut. Reconcile all
        # external funds, parked deliveries and the motor's opening balance.
        balance = {int(u): n for u, (n, _) in old["residents"].items()}
        if row["prefix"]:
            for (u, v), num in counts(row["prefix"], chart).items():
                balance[u] -= num
                balance[v] = balance.get(v, 0) + num
        for action, *args in row["jobs"]:
            if action == "fund":
                u, n = args
                balance[u] += n
            elif action == "park":
                (u,) = args
                assert balance[u] >= 1
                balance[u] -= 1
            elif action == "issue":
                u, v, *_ = args[0]
                assert balance[u] >= 2
                balance[u] -= 1
                balance[v] = balance.get(v, 0) + 1
            else:
                assert action == "refused" and args == [MOTOR] and balance[MOTOR] == 1
        assert stage[MOTOR, B] == q
        if kind == "clock_only":
            assert (
                not row["prefix"]
                and not row["tail"]
                and row["stage"] == rows["one_turn"]["stage"]
            )
            continue
        assert sum(counts(row["prefix"], chart).values()) == 3
        if kind == "disturbed":
            assert join(row["prefix"], row["tail"]) != expected
            continue
        assert join(row["prefix"], row["tail"]) == expected
        if kind == "withheld":
            assert not stage[MOTOR, B] and row["jobs"][-1] == ["refused", MOTOR]
            continue
        # This bracket is read from the unsegmented books. The first B->N
        # payment is its auxiliary announcement, the next its science reply.
        graph, events = tickets(row["books"], chart)
        lower = events[K, N][0][1]
        upper = events[B, N][1][1]
        assert later(graph, lower, events[N, B][0][0])
        request, request_in = events[B, MOTOR][0]
        assert later(graph, events[N, B][0][1], request)
        reports = events[MOTOR, B]
        assert len(reports) == q
        # Compare true book positions on both observers. I has a separate
        # outgoing turn count; its incoming receipt count stays still here.
        assert (lower[1] + old["cuts"][str(N)], upper[1] + old["cuts"][str(N)]) == (
            3,
            6,
        )
        assert [send[1] + old["cuts"][str(MOTOR)] for send, _ in reports] == [7, 10][:q]
        motor_words = bytes.fromhex(row["books"][str(MOTOR)])
        assert all(
            sum(w % 8 >= 3 for w in motor_words[: send[1]]) == 1 for send, _ in reports
        )
        for issue, receipt in reports:
            assert later(graph, request_in, issue) and later(
                graph, receipt, events[B, N][1][0]
            )
            assert later(graph, lower, issue) and later(graph, issue, upper)
    result = {}
    for dose in (3, 6):
        free = rows[f"free/both/{dose}"]["books"]
        motor = rows[f"free/motor/{dose}"]["books"]
        # Post-acquisition comparison on the free joint run: look for *any*
        # pair of science-site arrivals bracketing a remote acknowledgement.
        graph, paid = tickets(free, chart)
        n_receives = [
            receive
            for (_, dest), edges in paid.items()
            if dest == N
            for _, receive in edges
        ]
        reports = paid[MOTOR, B]
        assert len(reports) == (1 if dose == 3 else 3)
        for issue, _ in reports:
            assert not (
                any(later(graph, y, issue) for y in n_receives)
                and any(later(graph, issue, y) for y in n_receives)
            )
        joint = counts(free, chart)
        summed = counts(motor, chart) + counts(expected, chart)
        differing = {
            edge: (joint[edge], summed[edge])
            for edge in set(joint) | set(summed)
            if joint[edge] != summed[edge]
        }
        result[dose] = (joint.total(), summed.total(), sorted(differing.items()))
        if not differing:
            raise ValueError(
                "Door counts agree; explicit matched-order shuffle test required."
            )
    assert (
        sum(
            counts(
                join(rows["disturbed"]["prefix"], rows["disturbed"]["tail"]), chart
            ).values()
        )
        == 25
    )
    assert (result[3][0], result[3][1], result[6][0], result[6][1]) == (29, 36, 50, 65)
    return result


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    archive = load(HERE / "books.json.gz")
    prior = load(HERE.parent / "books.json.gz")
    mesh = load(HERE.parents[1] / "books.json.gz")
    assert set(archive) == set(prior) == set(mesh) and len(archive) == 8
    seen = {}
    for key, rows in archive.items():
        chart = {int(u): r for u, r in mesh[key]["chart"].items()}
        result = check(key, rows, prior[key]["flight/both"], chart)
        for dose, r in result.items():
            assert seen.setdefault(dose, r) == r
    print(
        "Separate ticket: both placements have identical books and no signed bracket."
    )
    print(
        "Attached motor: one or two independently funded turns strictly between N's same two science receipts."
    )
    for dose, (joint, summed, edges) in seen.items():
        print(
            "Ordinary free release",
            dose,
            "joint vs separate count",
            joint,
            summed,
            "different directed contacts",
            len(edges),
            "first",
            edges[:3],
        )


if __name__ == "__main__":
    main()
