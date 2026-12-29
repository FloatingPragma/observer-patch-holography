"""Read both donor ends, target capacity and equality of the matched release histories."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
READY = HERE.parent / "target_sign/transport/interference/retained/readiness"
R = runpy.run_path(str(READY / "read.py"))
A, B, T = (R[k] for k in ("A", "B", "T"))
PROGRAMS = {"00", "A0", "B0", "AA", "BB", "AB", "BA", "TT"}


def read(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def main():
    original = read(READY / "books.json.gz")
    calibration = read(R["PI"] / "joint/recurring_charge/books.json.gz")
    data = read(HERE / "books.json.gz")
    assert len(data) == 2
    count = 0
    for arm, prior in zip(data, original, strict=True):
        roster = arm["roster"]
        assert roster == prior["roster"] and set(arm["targets"]) == {"-1", "0", "1"}
        q, offsets = R["meter"](
            roster, calibration["support"], calibration["reporters"]
        )
        for label, cases in arm["targets"].items():
            sign = int(label)
            assert set(cases) == PROGRAMS
            initial = prior["cases"][f"live/{sign}/3"]["cuts"][0]
            n, h, residue = R["energy_sign"](initial, roster, q, offsets)
            assert (n, residue) == (1, sign)
            ends = {}
            for program, row in cases.items():
                tasks = 0
                for block, words, panel in zip(
                    program, row["words"], row["cuts"], strict=True
                ):
                    local, tickets = R["read_books"](words, roster)
                    if block in "AB":
                        source = A if block == "A" else B
                        assert local[T] == [("in", source, 0)] * 3
                        assert tickets == {
                            (source, peer, 0): 3 for peer in roster[str(source)][0]
                        }
                    else:
                        assert not tickets and not local
                    tasks += 3 * (block != "0")
                    assert R["energy_sign"](panel, roster, q, offsets) == (
                        tasks + 1,
                        h,
                        sign,
                    )
                local, tickets = R["read_books"](row["release"], roster)
                rays = roster[str(T)][0]
                assert local.get(T, []) == [
                    ("out", rays[(h + i) % 3], 0) for i in range(tasks)
                ]
                assert tickets == Counter(
                    (T, rays[(h + i) % 3], 0) for i in range(tasks)
                )
                assert R["energy_sign"](row["cleared"], roster, q, offsets) == (
                    1,
                    h,
                    sign,
                )
                ends[program] = tasks
                count += 1
            assert ends == {
                "00": 0,
                "A0": 3,
                "B0": 3,
                "AA": 6,
                "BB": 6,
                "AB": 6,
                "BA": 6,
                "TT": 6,
            }
            assert all(
                cases[p]["release"] == cases["AA"]["release"]
                for p in ("BB", "AB", "BA", "TT")
            )
    assert count == 48
    print(
        "48 matched preparations: blank 0, either single 3, both orders and double 6."
    )
    print(
        "All three target signs and ready doors persist across packet boundaries and discharge."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
