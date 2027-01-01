"""Run python3 -IB prehistory.py here with NumPy and a C compiler.

Rebuild the opening books before 18's cut and append the measured continuation.
"""

from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).resolve().with_name("read.py")))["R"]
SOURCE = R["H"]["P"]["L"]["S"]
SITES = 110, 79, 83, 147


def main():
    laboratory = run_path(str(SOURCE["TURNS"].parent / "acquire.py"))
    panels = list(R["H"]["panels"]())
    seen = set()
    reference = {}
    for mesh, reverse, label, base in laboratory["openings"]():
        if label not in (SOURCE["A"], SOURCE["B"]):
            continue
        assert base.settled and base.credit[18] == 57
        assert set(mesh.near[110]) == set(SITES[1:])
        seen.add((label, reverse))
        for priority in (0, 4):
            words, row = panels[priority + (2 if label == SOURCE["A"] else 3)]
            for v in SITES:
                doors, inputs = row["roster"][str(v)]
                assert [doors, inputs] == [
                    mesh.near[v].tolist(),
                    mesh.priority[v].tolist(),
                ]
                start = [
                    int(a[v]) for a in (base.credit, base.debit, base.stock, base.hand)
                ]
                assert start == row["start"][str(v)]
                tape = base.words(v).tobytes()
                before = tuple((i // 3, (doors, inputs)[i // 3][i % 3]) for i in tape)
                assert len(before) == start[0] + start[1]
                assert sum(sign for sign, _ in before) == start[0]
                record = doors, inputs, start, before, words[v]
                assert reference.setdefault(v, record) == record
    assert seen == {
        (label, reverse)
        for label in (SOURCE["A"], SOURCE["B"])
        for reverse in (False, True)
    }
    lengths = [(len(reference[v][3]), len(reference[v][4])) for v in SITES]
    assert lengths == [(21, 40), (38, 56), (26, 32), (7, 22)]
    print("Equal signed books before and after the cut at 110, 79, 83, 147", lengths)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
