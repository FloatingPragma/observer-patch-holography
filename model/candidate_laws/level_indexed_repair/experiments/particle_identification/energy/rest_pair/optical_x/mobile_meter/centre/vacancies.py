"""Count the removal of actual residents on one paid continuous apparatus."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE / "continuous_read.py"))
P, Y = READER["P"], READER["Y"]
CASES = {"occupied": (), "empty P": (P,), "empty Y": (Y,), "empty both": (P, Y)}
# Stop before entry and set the surplus aside. Every resident is still present.
CUT = (7, True, {})
MOUNTS = ((5, 1), (6, -1))


def check():
    load = READER["R"]["M"]["load"]
    archive = load(HERE / "vacancies.json.gz")
    original = load(HERE / "books.json.gz")
    assert set(archive) == {f"{sense}/{width}" for width, sense in MOUNTS}
    for width, sense in MOUNTS:
        key = f"{sense}/{width}"
        cases = archive[key]["trials"]
        assert set(cases) == set(CASES)
        assert archive[key]["source"] == original[key]["source"]
        for label, removed in CASES.items():
            case = cases[label]
            # Audit all bilateral purchases independently of the income decoder.
            READER["bilateral"](case, original[key], width, CUT,
                                reserve_grants=True, withdraw=removed)
            income = []
            for i, (receiver, _, _) in enumerate(READER["READERS"]):
                word = case["pages"][str(receiver)]
                a = READER["income"](i, word, reserve_grants=True)
                assert READER["income"](i, word) - a == sum(READER["GAIN"][i]) == 660
                income.append(a)
            measured = READER["solve"](*income)
            assert measured == (-removed.count(P), -removed.count(Y))
            print(key, label, "corrected incomes", *income, "net P,Y", measured)
    return len(archive) * len(CASES)


def reacquire(record):
    acquire = run_path(str(HERE / "continuous.py"))
    a = acquire["A"]
    archive = {}
    for width, sense in MOUNTS:
        bank, ids, source = a["TRAP"]["mounted"](width, sense, "flight", a["X"])
        trials = {
            label: acquire["run"](bank, ids, *CUT, reserve_grants=True, withdraw=removed)
            for label, removed in CASES.items()
        }
        archive[f"{sense}/{width}"] = dict(source=source, trials=trials)
    raw = json.dumps(archive, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "vacancies.json.gz"
    if record:
        with file.open("xb") as output:
            output.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--acquire"], ["--record"])
    if sys.argv[1:]:
        reacquire(sys.argv[1:] == ["--record"])
    print(check(), "paid resident-removal trials")
