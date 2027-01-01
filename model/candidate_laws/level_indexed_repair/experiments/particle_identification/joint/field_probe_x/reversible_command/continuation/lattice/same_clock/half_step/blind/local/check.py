"""Read the signal at N and independently verify expenditure, triggers and payment pairs."""

from collections import Counter, deque
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE.parent / "read.py"))
PROOF = run_path(str(HERE / "proof.py"))
N, W, P, Z = CREW = B["LAB"]["CREW"]
MODES = ("advance0", "advance1", "advance2", "early0", "early2", "14", "15")


def load():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "eb99e64d1b338da5d71b0c976cf7a1aaf14d2f0603a254ac49a71e2c347c6ca1"
    )
    return json.loads(raw)


def report(w):
    """Only N's signed book, beginning at W's commissioning receipt."""
    t = B["T"]
    after = w[1:]
    assert w[0] == 3
    first = t["prefix"](after, 15)
    assert first[-1] >= 3
    sender = t["CHART"][1][first[-1] - 3]
    end = t["probe"]()[t["prefix"](after, 31)[-4:]]
    return sender, end


def audit(lab, row, base, d, mode, order):
    chart = {int(u): v for u, v in lab["chart"].items()}
    home = lab["preparation"]["start"]
    state = {int(u): v.copy() for u, v in home.items()}
    pages = {u: bytearray() for u in chart}
    assert row["offsets"] == base["offsets"]
    clocks = {int(u): v.copy() for u, v in row["offsets"].items()}
    e = Z if d == P else P
    local = mode in ("14", "15")
    early = mode.startswith("early")
    k = 2 if local else int(mode[-1])
    external = [W, N, d, e] + [N] * 21
    if not local:
        external += [N, N, e] + ([d, N] if early else [N, d]) + [N] * (3 - k)
    external += [N] * 18 + [W] * 6 + [N] * 6
    free = iter(external)
    due = deque()
    issued = []
    cost = Counter()
    triggers = []
    launches = []
    local_positions = []

    def snap():
        return tuple((state[u][1] - home[str(u)][1]) % 3 for u in CREW), tuple(
            state[u][0] - 1 for u in CREW
        )

    for entry in row["events"]:
        ready = [u for u in order if state[u][0] > 1]
        if len(entry) == 4:
            u, n, debit, credit = entry
            assert clocks[u] == [debit, credit]
            local_positions.append(entry)
            if due:
                assert (u, n) == due.popleft()
                triggers.append(entry)
            else:
                assert not ready and (u, n) == (next(free), 1)
            state[u][0] += n
            cost[u] += n
            continue
        assert not due
        u, v, slot, side, di, ci = entry
        assert u == ready[0] and slot == state[u][1] and chart[u][0][slot] == v
        assert 3 <= side < 6 and chart[v][1][side - 3] == u
        state[u] = [state[u][0] - 1, (slot + 1) % 3]
        state[v][0] += 1
        clocks[u][0] += 1
        clocks[v][1] += 1
        assert (di, ci) == (clocks[u][0], clocks[v][1])
        pages[u].append(slot)
        pages[v].append(side)
        issued.append(entry)
        if u == N and di == 42:
            assert v == W and clocks[N][1] == 16
            launches.append(snap())
            if k:
                due.append((N, k))
        if local:
            if v == N and ci == 16:
                assert snap() == ((0, 1, 1, 1), (1, 0, 0, 0))
                assert clocks[N][0] == 38 and [clocks[x][1] for x in (W, P, Z)] == [
                    13,
                    13,
                    13,
                ]
                due.append((N, 3))
            if v == N and ci == 17:
                due.append((N, 1))
            if (v, ci) in ((e, 14), (d, 1 + int(mode))):
                due.append((v, 1))

    assert next(free, None) is None and not due and len(launches) == 1
    assert len(triggers) == (5 if local else int(k != 0))
    assert cost == {N: 52, W: 7, P: 2, Z: 2}
    assert {str(u): x.hex() for u, x in pages.items()} == row["words"]
    assert {str(u): v for u, v in state.items()} == row["end"] == base["end"]
    assert len(issued) == 179
    assert sorted(t[:-1] for t in issued) == sorted(t[:-1] for t in base["tickets"])
    assert all(
        t[1] == N and 17 <= t[-1] <= 19 for t in issued if t not in base["tickets"]
    )
    if mode == "advance2":
        assert launches[0] == ((1, 2, 2 * int(d == P), 2 * int(d == Z)), (0, 1, 0, 0))
    if mode in ("advance0", "early0"):
        assert row["words"] == base["words"]
    return sorted(local_positions)


def check():
    data, old = load(), B["load"]()
    assert data.keys() == old.keys() == B["T"]["MOUNTS"].keys()
    for mount, modes in data.items():
        assert set(modes) == set(MODES)
        history = bytes.fromhex(old[mount]["1"]["P"]["words"][str(N)])[:55]
        assert history[-1] == 2 and sum(c < 3 for c in history) == 40
        for m, rows in modes.items():
            for arms in rows:
                assert set(arms) == {"P", "Z"}
                a, b = (bytes.fromhex(arms[c]["words"][str(N)]) for c in "PZ")
                assert a[:55] == b[:55] == history
                answers = tuple(report(w) for w in (a, b))
                assert all(last == (2, 2) for _, last in answers)
                if m in ("advance2", "15"):
                    assert tuple(x for x, _ in answers) == (Z, P)
                else:
                    assert a == b
        for d in "PZ":
            baseline = old[mount]["1"][d]
            logs = []
            for mode in MODES:
                assert len(modes[mode]) == 2
                for i, order in enumerate((CREW, CREW[::-1])):
                    row = modes[mode][i][d]
                    positions = audit(
                        B["T"]["MOUNTS"][mount],
                        row,
                        baseline,
                        B["LAB"]["LOCAL"][d],
                        mode,
                        order,
                    )
                    if mode in ("advance0", "early0"):
                        logs.append(positions)
            assert all(x == logs[0] for x in logs)
    print("56 releases with matching funding and endpoint, 10,024 payments.")
    PROOF["check"]()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
