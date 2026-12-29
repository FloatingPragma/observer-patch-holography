"""Score seven physical faces, the single paid currents, and the cycle Ampère comparison."""

from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PRIOR = run_path(str(HERE.parent / "read.py"))
load = PRIOR["OLD"]["load"]
RING = (1631, 1626, 1611, 1614, 1613, 1624)
ECHO = (1631, 1626, 1621, 1622)
P, E, W = 1628, 1631, 385


def verify():
    rows = load(HERE / "books.json.gz")
    front = load(HERE.parents[3] / "books.json.gz")
    chart = {int(k): v for k, v in front["charts"].items()}
    original = (
        158,
        155,
        *PRIOR["FACES"][0][:4],
        *PRIOR["LEADS"][0][1:],
        *PRIOR["OUTPUTS"][1],
    )
    faces = [RING]
    for v, u in pairwise((*RING, E)):
        f = [u, v]
        for _ in range(4):
            near = chart[f[-1]][0]
            f.append(near[(near.index(f[-2]) + 1) % 3])
        faces.append(tuple(f))
    panel = sorted(set().union(*faces))
    assert len(panel) == 24
    for f in faces:
        for k, u in enumerate(f):
            near = chart[u][0]
            assert (near.index(f[(k + 1) % 6]) - near.index(f[k - 1])) % 3 == 1
    assert set(front["sources"]) & (
        set(original) | set(panel) | {32, 385, 390, 192, 1577, 1582}
    ) == {158}
    values = {}
    total = 0
    for mode in ("loop", "echo"):
        segment = (*RING, E) if mode == "loop" else (*ECHO, *ECHO[-2::-1])
        n = original.index(P)
        route = (*original[: n + 1], *segment, *original[n:])
        for on in (0, 1):
            row = rows[f"{mode}/{on}"]
            sent, received = [], []
            for u, book in row["words"].items():
                u = int(u)
                for step, s in book:
                    for byte in bytes.fromhex(s):
                        kind = byte % 8
                        if kind < 3:
                            sent.append((step, u, chart[u][0][kind], byte // 8))
                        else:
                            received.append((step, chart[u][1][kind - 3], u, byte // 8))
            sent.sort()
            assert sent == sorted(received) and len(sent) == len(
                {a for a, _, _, _ in sent}
            )
            expected = ([(*edge, 1) for edge in pairwise(route)] if on else []) + [
                (192, W, 0),
                (32, W, 0),
                (W, 390, 0),
                (390, W, 0),
            ]
            assert [s[1:] for s in sent] == expected
            science_len = (len(route) - 1) * on
            assert science_len == 36 * on
            assert row["cuts"]["clear"][0] == science_len
            assert [s[1] for s in sent if s[2] == W] == [192, 32, 390]
            assert row["job"] == (["1640", "1577", 10, 11, 1, 1] if on else None)
            assert row["close"] == ["1582", "1577", 2, 4, 1, 1 + on]
            if on:
                assert row["words"]["1640"] == [[36, "0c"]]
                assert row["cuts"]["entry"][0] == 25 and row["cuts"]["return"][0] == 31
                flow = Counter((u, v) for _, u, v, _ in sent[25:31])
                assert flow.total() == 6
                assert Counter(u for u, v in flow.elements()) == Counter(
                    v for u, v in flow.elements()
                )
                net = [flow[u, v] - flow[v, u] for u, v in pairwise((*RING, E))]
                assert net == [int(mode == "loop")] * 6
            for cut, (stop, tickets) in row["cuts"].items():
                prefix = sent[:stop]
                if cut.startswith("clock"):
                    t = int(cut[-1])
                    assert stop == science_len + (1, 2, 4)[t - 1]
                    assert prefix[-1][2] == W
                    assert all(
                        u not in panel and v not in panel
                        for _, u, v, _ in prefix[science_len:]
                    )
                marks = Counter({158: 1})
                credit, debit = Counter(), Counter()
                for _, u, v, b in prefix:
                    assert marks[u] == b
                    marks[v] |= b
                    debit[u] += 1
                    credit[v] += 1
                doors = {}
                for u, ticket in zip(panel, tickets, strict=True):
                    who, where, s, r, date, when = ticket
                    v = int(where)
                    assert int(who) == u and s % 8 < 3 and chart[u][0][s % 8] == v
                    assert marks[u] == s // 8 and r == 8 * marks[u] + 3 + chart[v][
                        1
                    ].index(u)
                    marks[v] |= marks[u]
                    debit[u] += 1
                    credit[v] += 1
                    assert (date, when) == (debit[u], credit[v])
                    doors[u] = s % 8
                    total += 1
                field = []
                for f in faces:
                    value = 0
                    for j, u in enumerate(f):
                        prev, nxt = f[j - 1], f[(j + 1) % 6]
                        near = chart[u][0]
                        value += int(near.index(prev) < doors[u]) - int(
                            near.index(nxt) < doors[u]
                        )
                    field.append(value)
                values[mode, on, cut] = field

    def diff(a, b):
        return tuple(x - y for x, y in zip(a, b, strict=True))

    signature = (-6, 1, 1, 1, 1, 1, 1)
    assert total == 576
    assert diff(values["loop", 1, "return"], values["loop", 1, "entry"]) == signature
    assert diff(values["echo", 1, "return"], values["echo", 1, "entry"]) == (0,) * 7
    for cut in ("clear", "clock1", "clock2", "clock3"):
        changes = {
            m: diff(values[m, 1, cut], values[m, 0, cut]) for m in ("loop", "echo")
        }
        assert diff(changes["loop"], changes["echo"]) == signature
        for m in ("loop", "echo"):
            for on in (0, 1):
                assert values[m, on, cut] == values[m, on, "clear"]
    # Face Laplacian on each actual stationary plateau. Any additive edge
    # gradient vanishes around this ring, even if the gradient is shot-specific.
    curls = {
        k[:2]: 6 * v[0] - sum(v[1:]) for k, v in values.items() if k[2] == "clock2"
    }
    assert (
        curls["loop", 1] - curls["loop", 0] - curls["echo", 1] + curls["echo", 0] == -42
    )
    print(
        f"{total} paid door probes. Loop/echo work 6/6, net central currents 6/0, same holdings at both ends."
    )
    print("Face changes on 1631's first-to-second credit:", signature, "and", (0,) * 7)
    print(
        "Held 1640 first receipt and work identical. On 385 credits 1–3 all ring currents vanish; individual finite curls:",
        curls,
    )
    print("Crossed curl −42; arbitrary longitudinal edge gradients cancel.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
