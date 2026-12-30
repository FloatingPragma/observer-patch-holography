"""Challenge the comparison by withholding one or two units."""

from collections import Counter
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "credits.py"))
FILE = HERE / "fifth_words.json"


def intersection(groups, count):
    if any(len(w) < count for group in groups for w in group):
        return "short"
    votes = [{i for i, w in enumerate(group) if len(set(w[:count])) < 3} for group in groups]
    common = votes[0] & votes[1]
    return next(iter(common)) if len(common) == 1 else "ambiguous"


def scores(data, length):
    result = Counter()
    seen = {}
    for key, raw in sorted(data.items()):
        lev, seed, rev, arm = key.split("/")
        level = int(lev)
        groups = reader["read"](level, int(rev), raw, length)
        seen[level, seed, rev, arm] = groups
        for n in range(3, length + 1):
            guess = intersection(groups, n)
            label = ("correct" if guess == level else "wrong") if isinstance(guess, int) else guess
            result[n, arm, label] += 1
    print(dict(result))
    return seen, result


def audit(data):
    _, earlier = scores(json.loads(reader["FILE"].read_text(encoding="utf-8")), 3)
    assert earlier[3, "minus-one", "correct"] == 8
    assert earlier[3, "three", "correct"] == 5
    assert earlier[3, "three", "ambiguous"] == 3
    seen, report = scores(data, 5)
    assert len(data) == 28
    expected = {(level, str(seed), rev, arm)
                for level in (4, 5) for seed in (1479, 1480) for rev in ("0", "1")
                for arm in (("ordinary", "three") if rev == "1"
                            else ("ordinary", "three", "left", "right", "both"))}
    assert set(seen) == expected
    assert report[3, "three", "correct"] == 2 and report[3, "three", "ambiguous"] == 6
    for n in range(3, 6):
        assert report[n, "ordinary", "correct"] == 8
        assert report[n, "left", "correct"] == report[n, "right", "correct"] == 4
        if n >= 4:
            assert report[n, "three", "correct"] == 8
    for seed in ("1479", "1480"):
        a, b = [seen[level, seed, "0", "both"] for level in (4, 5)]
        assert all(w[:4] == v[:4] for g, h in zip(a, b, strict=True)
                   for w, v in zip(g, h, strict=True))
        for level, groups in ((4, a), (5, b)):
            predicted = [[3, 4, 5, 3, 4]] * 8
            predicted[level] = [3, 4, 3, 4, 3]
            predicted[9 - level] = [3, 4, 3, 4, 5]
            assert groups == [predicted, predicted]
            assert intersection(groups, 4) == "ambiguous"
            assert intersection(groups, 5) == level
            assert all(reader["compare"](group, 5) == level for group in groups)
    return report


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit("Use --native for replay or --record for a missing archive.")
    if sys.argv[1:]:
        data = reader["native"](length=5, late=True)
        if sys.argv[1:] and sys.argv[1] == "--record" and not FILE.exists():
            with FILE.open("x", encoding="utf-8", newline="\n") as out:
                out.write(json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n")
        assert data == json.loads(FILE.read_text(encoding="utf-8"))
    audit(json.loads(FILE.read_text(encoding="utf-8")))
