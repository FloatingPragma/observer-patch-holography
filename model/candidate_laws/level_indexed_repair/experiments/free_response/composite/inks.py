"""What can two first receipts distinguish if the individual inks are moved?"""

from collections import Counter
from itertools import combinations
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
lab = runpy.run_path(str(HERE / "receive.py"))
write, ROLES = lab["write"], lab["ROLES"]


def terminal(trace, paint):
    """Contract the fresh arm after the first exterior relay."""
    memory = {v: (1 << i, ()) for i, v in enumerate(paint)}
    credits = Counter()
    outputs = {}
    for u, v in trace:
        credits[v] += 1
        memory[v] = write(memory.get(v, (0, ())), memory.get(u, (0, ())), v, credits[v])
        if v in ("K", "L"):
            arm = int(v == "L" or credits[v] == 2)
            assert arm not in outputs
            outputs[arm] = write((0, ()), memory[v], "T")
    return outputs[0], outputs[1]


def separates(cases, paint):
    table = {}
    for trace, target in cases:
        observed = terminal(trace, paint)
        if table.setdefault(observed, target) != target:
            return False
    return True


def minimum():
    for index, batch in enumerate(lab["flights"]()):
        simultaneous, serial = [], []
        for mode, _, sign, _, record, trace in batch:
            assert terminal(trace, "" if mode == "blank" else "WUVY") == record
            if mode != "blank":
                (serial if mode == "serial" else simultaneous).append((trace, sign))
        if index == 0:
            # One fixed apparatus is enough to exclude a universal setting.
            for size in range(6):
                settings = list(combinations(ROLES, size))
                assert not any(separates(serial, p) for p in settings)
                if size <= 4:
                    valid = [p for p in settings if separates(simultaneous, p)]
                    assert valid == ([tuple("WUVY")] if size == 4 else [])
                print(size, len(settings))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    minimum()
