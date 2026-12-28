"""Read the bilateral counterflows, capacity refusals and bracketed threshold reports."""

from fractions import Fraction
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
signed = runpy.run_path(str(HERE.parent / "target_sign/read.py"))
U, F, W, P = signed["U"], signed["F"], signed["W"], signed["P"]


def load(path):
    with gzip.open(path, "rt") as source:
        return json.load(source)


def transfers(record, roster, actor):
    local, paired = signed["read_books"](record["books"], roster)
    payments = local.get(actor, [])
    assert all(kind == "out" for kind, _, _ in payments)
    assert sum(paired.values()) == len(payments)
    statuses = record["status"]
    assert statuses == [0] * len(payments) + [8] * (len(statuses) - len(payments))
    return [v for _, v, _ in payments]


def main():
    archive = load(HERE / "books.json.gz")
    target = load(HERE.parent / "target_sign/books.json.gz")
    base = load(HERE.parent / "recurring_charge/books.json.gz")
    mark = archive["marker"]
    assert (
        archive["target"] == U
        and archive["axes"] == [F, W]
        and mark not in [U, F, W, P]
    )
    assert len(archive["records"]) == 6
    for priority, roster in enumerate(archive["rosters"]):
        old = next(
            row
            for row in base["panels"]
            if row["priority"] == priority and not row["gap"]
        )
        assert all(roster[u] == doors for u, doors in old["roster"].items())
        q, offsets = signed["meter"](roster, base["support"], base["reporters"])
        assert q[U] == 1 and all(q.get(v, 0) == 0 for v in (F, W, P))
        for k in range(3):
            inv, stock, _ = signed["check_arm"](
                target[f"{priority}/live/{k}/0"], roster, q, offsets, "live", k, 0
            )
            assert inv[U] == signed["signed"](k) and stock == 3 + k
            cases = archive["records"][f"{priority}/{k}"]
            assert len(cases) == 6
            for axis in (F, W):
                values, shutters = [], []
                for change in (-1, 0, 1):
                    row = cases[f"{axis}/{change}"]
                    assert transfers(row["outgoing"], roster, U) == [F, W]
                    for actor, record in zip((F, W), row["returns"], strict=True):
                        sequence = transfers(record, roster, actor)
                        turns = 1 + int(actor == axis) * change
                        assert len(sequence) == 3 * turns
                        assert all(
                            set(sequence[i : i + 3]) == set(roster[str(actor)][0])
                            for i in range(0, len(sequence), 3)
                        )
                        assert sequence.count(U) - 1 == int(actor == axis) * change
                    capacity = transfers(row["capacity"], roster, U)
                    assert row["capacity"]["status"][-1] == 8
                    expected = ([P, F, W] * 2)[: 2 + k + change]
                    assert capacity == expected
                    values.append(len(capacity))
                    before, question, after = row["bracket"]
                    for boundary in (before, after):
                        seq = transfers(boundary, roster, mark)
                        assert (
                            sorted(seq) == sorted(roster[str(mark)][0])
                            and seq.count(W) == 1
                        )
                    attempts = transfers(question, roster, U)
                    assert len(question["status"]) == 3 and attempts == expected[:3]
                    shutters.append(attempts.count(W))
                assert values == [1 + k, 2 + k, 3 + k]
                assert sum(values[::2]) == 2 * values[1]
                curvature = Fraction(shutters[0] + shutters[2], 2) - shutters[1]
                assert curvature == (Fraction(1, 2), Fraction(-1, 2), 0)[k]
    print(
        "Net transfers -1, 0, +1 on either contact: capacities (1,2,3), (2,3,4), (3,4,5)."
    )
    print("Symmetric work contrast 0 in all cases. Third-task contrasts +1/2, -1/2, 0.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to verify.")
    main()
