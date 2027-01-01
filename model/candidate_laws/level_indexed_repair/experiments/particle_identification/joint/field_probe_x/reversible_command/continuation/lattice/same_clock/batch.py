"""A single pair of successive receipts, with optional full native reacquisition."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RETURNS = run_path(str(HERE / "returns.py"))
R = run_path(str(HERE / "replay.py"))
LAB = R["LAB"]
N, W, P, Z = LAB["CREW"]
TRIALS = (
    ("records", 69, "44c928fd03153ae1a1d2efbc3e79943f56324c39409c6078c7a3d3cef283c719"),
    ("later", 129, "acfd1a63fc215c22225a95987473d9c1b24397bea46020800105cfe09e36dbdf"),
)


def change(ledger, interval):
    credit = 2 + 14 * (interval - 1) + 8
    j = next(i for i, t in enumerate(ledger) if t[1] == N and t[5] == credit)
    z, nw, west, p, np, east = ledger[j : j + 6]
    assert ledger[j - 1][:2] == [N, Z]
    assert z[:2] == [Z, N] and p[:2] == [P, N] and (z[3], p[3]) == (4, 5)
    assert nw[:2] == [N, W] and np[:2] == [N, P]
    assert (
        west[0] == W
        and east[0] == P
        and all(t[1] not in LAB["CREW"] for t in (west, east))
    )
    assert nw[2] == 2 and np[2] == 0
    # Admit the same P grant just before Z pays. Serve the two leaves, N, then both leaves.
    swapped = ledger[:j] + [z, p, nw, np, west, east] + ledger[j + 6 :]
    return swapped, j, nw[4], credit


def books(ledger, offsets):
    out = {int(k): bytearray() for k in offsets}
    marks = {int(k): list(v) for k, v in offsets.items()}
    for u, v, d, i, debit, credit in ledger:
        marks[u][0] += 1
        marks[v][1] += 1
        assert marks[u][0] == debit and marks[v][1] == credit
        out[u].append(d)
        out[v].append(i)
    return {str(k): v.hex() for k, v in out.items()}


def native(label, lab, row, ledger, starts, expected):
    fix = run_path(str(HERE / "acquire.py"))
    rig = fix["RIG"]
    width, sense = map(int, label.split("/"))
    flight, (cut,) = rig["FORK"]["catch"](width, sense, P, True, stop_numbers=(7,))
    base, setup = rig["commissioned"](cut, N)
    assert json.loads(json.dumps(flight)) == lab["flight"]
    assert json.loads(json.dumps(setup)) == lab["preparation"]
    bank = drive(rig, base, lab, row, ledger, starts, expected)
    return sha256(
        bank.words(base.ids[N])[sum(row["offsets"][str(N)]) :].tobytes()
    ).hexdigest()


def drive(rig, base, lab, row, ledger, starts, expected):
    """Replay grants and check every local word, retaining both native peer histories."""
    import numpy as np

    scope = list(map(int, lab["chart"]))
    space = max(16000, len(ledger) + 100)
    bank = rig["LAB"]["clone"](base.b, base.ids, space=space, roster=scope)
    bank.front = np.pad(bank.front, ((0, 0), (0, space)))
    app = rig["LAB"]["Lab"](bank, base.ids)
    assert not bank.mask.any()
    start = {u: int(bank.debit[app.ids[u]] + bank.credit[app.ids[u]]) for u in scope}
    assert start == {int(u): sum(a) for u, a in row["offsets"].items()}
    actions = []
    grants = []
    for k, t in enumerate(ledger):
        # The two successive buyer payments at j+4 and j+5 close a single batch.
        if (not k or ledger[k - 1][1] not in LAB["CREW"]) and k - 5 not in starts:
            grants.append(t[0])
            actions.extend((-app.ids[t[0]] - 1, 1))
        if k in starts:
            grants.append(P)
            actions.extend((-app.ids[P] - 1, 1))
        actions.append(app.ids[t[0]])
    assert grants == [
        t[0]
        for k, t in enumerate(row["tickets"])
        if not k or row["tickets"][k - 1][1] not in LAB["CREW"]
    ]
    app.command(actions)
    assert rig["snapshot"](app) == row["end"]
    actual = {str(u): bank.words(app.ids[u])[start[u] :].tobytes().hex() for u in scope}
    assert actual == expected
    return bank


def costs(word):
    """The first observed receipt starts the intervals. Its previous gap is immaterial."""
    run = 0
    gaps = []
    for x in word:
        if x < 3:
            run += 1
        else:
            gaps.append(run)
            run = 0
    assert max(gaps) == 7
    assert (len(gaps) - 1) % 14 == 0
    return [gaps[k : k + 14] for k in range(1, len(gaps), 14)]


REPEATED = (129, 340, 593, 806, 1033, 1243, 1369, 1402, 1404, 1442, 1444, 1454)


def check(reacquire=False):
    decoder = R["table"]()
    _, later, _ = R["TEST"]["local_reader"]()
    labs = LAB["read"]("books.json.gz")
    results = {}
    for name, window, digest in TRIALS:
        raw = decompress((HERE / (name + ".json.gz")).read_bytes())
        assert sha256(raw).hexdigest() == digest
        data = json.loads(raw)
        assert data["pairs"][window - 1] == "WP"
        for label, lab in labs.items():
            row = data[label]
            before = bytes.fromhex(row["words"][str(N)])
            answers = tuple(R["decode"](before, decoder))
            ledger = []
            R["audit"](lab, row, data["pairs"], answers, later, ledger=ledger)
            for windows in [(window,)] if name == "records" else [(window,), REPEATED]:
                changed = ledger
                edits = []
                for selected in windows:
                    assert data["pairs"][selected - 1] == "WP"
                    changed, j, debit, credit = change(changed, selected)
                    edits.append((j, debit, credit))
                expected = books(changed, row["offsets"])
                assert {k for k, v in expected.items() if row["words"][k] != v} == {
                    str(N)
                }
                after = bytes.fromhex(expected[str(N)])
                changes = [
                    k
                    for k, (x, y) in enumerate(zip(before, after, strict=True))
                    if x != y
                ]
                assert len(changes) == 2 * len(windows)
                for i, h in zip(changes[::2], changes[1::2], strict=True):
                    assert (
                        h == i + 1
                        and before[i : h + 1] == bytes((2, 5))
                        and after[i : h + 1] == bytes((5, 2))
                    )
                assert tuple(R["decode"](after, decoder)) == answers
                old, new = costs(before), costs(after)
                RETURNS["verify"](ledger, changed, old, new, len(windows))
                assert all(min(g) > 0 for g in old)
                assert [
                    (k + 1, r + 1)
                    for k, g in enumerate(new)
                    for r, x in enumerate(g)
                    if x == 0
                ] == [(w, 9) for w in windows]
                assert all(
                    old[k] == new[k] for k in range(len(old)) if k + 1 not in windows
                )
                if reacquire:
                    print(
                        name,
                        label,
                        len(windows),
                        native(
                            label,
                            lab,
                            dict(row, tickets=ledger),
                            changed,
                            {e[0] for e in edits},
                            expected,
                        ),
                        flush=True,
                    )
                results[name, label, len(windows)] = (
                    edits[0],
                    len(answers),
                    sha256(bytes.fromhex(expected[str(N)])).hexdigest(),
                )
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit("Enable assertions. --native reruns both preparations.")
    print(check(bool(sys.argv[1:])))
