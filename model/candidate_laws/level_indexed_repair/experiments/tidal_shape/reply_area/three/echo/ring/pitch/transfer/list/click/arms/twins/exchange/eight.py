"""Check eight forward payments and two timing assignments on the complete books."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
Q = run_path(str(HERE / "question.py"))
S, U = Q["S"], Q["U"]
ROUTES = run_path(str(HERE / "spacing.py"))["G"]["D"]["routes"]
REPORTS = S["F"]["R"]["C"]["reports"]
PERIOD = 100
SCALE = 1_000_000


def positions(word, code):
    return [i for i, c in enumerate(word) if c == code]


def eight(priority, books):
    """Compare payments by ordinal on 19→8, including the return before #6."""
    assert U == (19, 8, 21, 38, 23, 10, 3, 40)
    assert S["P"]["slots"](priority)[8][1] == 19
    assert S["P"]["NEAR"][0][2] == 8 and S["P"]["NEAR"][1][0] == 19
    result = []
    for word, direct, reply, counts in (
        (books[0], 2, 3, (4, 4, 4, 2)),
        (books[1], 4, 0, (2, 2, 2, 1, 4, 1)),
    ):
        p = positions(word, direct)

        def gap(a, b):
            return word[p[a - 1] + 1 : p[b - 1] + 1]

        for start in (2, 3, 4):
            block = gap(start, start + 4)
            assert len(block) == sum(counts)
            assert tuple(block.count(i) for i in range(len(counts))) == counts
        assert [word[: p[j] + 1].count(reply) for j in (4, 5)] == [1, 2]
        result.append(tuple("".join(map(str, gap(i, i + 1))) for i in range(2, 6)))
    assert result[0] == ("012", "3012", "012", "3012")
    assert result[1][-2:] == (("124", "5014") if priority else ("51234", "014"))
    return result


def sponsor(word, origin, d):
    """A working issue ends a triple. A return is dated within that turn."""
    stamps = []
    issues = 0
    for c in word:
        if c < 3:
            assert c == issues % 3
            t = origin + (issues // 3 + 1) * PERIOD + c - 2
            issues += 1
        else:
            assert c == 3 and issues and issues % 3 == 0
            t = origin + issues // 3 * PERIOD + 8 + 2 * d
        stamps.append(t)
    return stamps


def relay(word, origin, d, slot):
    """Reset on each new intake, remembering a reply until the next intake."""
    stamps = []
    assert word[0] >= 3
    base = origin + d
    last = -1
    replied = False
    for c in word:
        if c >= 3:
            if last < 3 or c <= last:
                base += PERIOD
                replied = False
            t = base + c - slot
        else:
            assert c != 0 or not replied
            t = base + (8, 4, 6)[c] + 8 * replied
            replied |= c == 0
        stamps.append(t)
        last = c
    return stamps


def local(priority, first, books, d, offset=None):
    """The origin alignment is a hypothesis. Observers read their own entries."""
    if offset is None:
        offset = PERIOD * (int(first == 19) - int(priority)) + (3 if priority else -3)
    times = {}
    for i, j, o in ((0, 1, 0), (7, 4, offset)):
        slot = 3 + S["P"]["slots"](priority)[U[j]].index(U[i])
        times[i] = sponsor(books[i], o, d)
        times[j] = relay(books[j], o, d, slot)
        for k in (i, j):
            assert all(a < b for a, b in zip(times[k], times[k][1:]))
    return times


def extend(books, paid, left, right, *, weak=False):
    """One date per issue. The weak endpoints instead have zero margin and lag."""
    margin = 0 if weak else 1
    starts = [0]
    for w in books:
        starts.append(starts[-1] + len(w))
    size = starts[-1]
    assert size < SCALE
    successors = [[] for _ in range(size)]
    indegree = [0] * size
    fixed = {}
    issues = []
    for i, word in enumerate(books):
        previous = previous_shift = 0
        incoming = iter(paid[i])
        for j, c in enumerate(word):
            if c < 3:
                node = starts[i] + j
                issues.append(node)
                shift = 0
            else:
                pos, k, index = next(incoming)
                assert pos == j and books[k][index] < 3
                node = starts[k] + index
                shift = 0 if weak else SCALE
            if i in left:
                value = (left[i][j] * SCALE - shift, right[i][j] * SCALE - 2 * shift)
                assert fixed.setdefault(node, value) == value
            if j:
                delta = previous_shift - shift
                successors[previous].append((node, delta))
                indegree[node] += 1
            previous, previous_shift = node, shift
        assert next(incoming, None) is None

    # Acyclic in these books. Start unconstrained events sufficiently early.
    order = [v for v in issues if not indegree[v]]
    x = [-(10**12)] * size
    y = x.copy()
    for v in order:
        if v in fixed:
            a, b = fixed[v]
            if x[v] > a or y[v] > b:
                return False
            x[v], y[v] = a, b
        for w, delta in successors[v]:
            x[w] = max(x[w], x[v] + delta + margin)
            y[w] = max(y[w], y[v] + 2 * delta + margin)
            indegree[w] -= 1
            if not indegree[w]:
                order.append(w)
    assert len(order) == len(issues)
    return True


def trials():
    for r in Q["records"]().values():
        yield "question", r[0], 19, r[6], r[7]
    for name in ("limit", "switch", "restore", "omit"):
        groups = (
            run_path(str(HERE / "limit.py"))["read"]()
            if name == "limit"
            else S["read"](name)
        )
        assert len(groups) == 4
        for n, group in enumerate(groups):
            for r in group:
                yield name, n >= 2, (40, 19)[n % 2], r[4], r[5]


def boundary(books, fraction):
    # Weak endpoints only. The sponsor issues in a triple coincide.
    stamps = {}
    for i in (0, 7):
        ticks = []
        turn = 0
        for c in books[i]:
            if c == 0:
                turn += 1
            ticks.append(PERIOD * (turn + fraction * (c == 3)))
        stamps[i] = ticks
    return stamps


def check():
    counts = {}
    missed = 0
    links = 0
    for name, priority, first, raw, marks in trials():
        books = tuple(map(bytes.fromhex, raw))
        assert REPORTS(priority, books) == marks
        paid = ROUTES(priority, books)
        links += sum(map(len, paid))
        left, right = [local(priority, first, books, d) for d in (1, 2)]
        assert extend(books, paid, left, right)
        if name == "question":
            eight(priority, books)
            # Keep each sponsor-relay link intact and shift the second pair.
            test = [local(priority, first, books, d, 50) for d in (1, 2)]
            missed += not extend(books, paid, *test)
            before = [local(priority, first, books, d, -50) for d in (1, 2)]
            assert not extend(books, paid, *before)
            assert extend(
                books, paid, boundary(books, 0), boundary(books, 1), weak=True
            )
        counts[name] = counts.get(name, 0) + 1
        if counts[name] == 1:
            print(name, flush=True)
    print(counts, links, "payments", missed, "failed half-turn controls")
    assert counts == dict(question=224, limit=256, switch=2880, restore=256, omit=256)
    assert missed == 98 and links == 4803976


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
