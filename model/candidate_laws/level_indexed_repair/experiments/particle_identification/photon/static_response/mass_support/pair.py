"""Check the static pair bound and the response upstream of the occupied target."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
WINDING = HERE.parents[1] / "charged_target" / "winding"
READER = run_path(str(WINDING / "read.py"))


def main():
    x, y, threshold, fraction = 2, 5, 1, F(1, 10)
    minimum = 1 + F(y - x, x) * F(threshold, y + threshold) * fraction
    assert minimum == F(41, 40)
    original = READER["load"](WINDING / "books.json.gz")
    target, neighbour = READER["X"], READER["L"]
    opening_lengths = Counter()
    for trials in original.values():
        for name, blank in trials.items():
            if not name.startswith("blank/"):
                continue
            occupied = trials["flight/" + name.removeprefix("blank/")]
            assert set(blank["events"]) == set(occupied["events"])
            for u in blank["events"]:
                if int(u) in (target, neighbour):
                    continue
                assert blank["events"][u] == occupied["events"][u]
                assert blank["pair"][u] == occupied["pair"][u]
            path, _ = READER["trace"](blank)
            extended, _ = READER["trace"](occupied)
            if path:
                assert path[-1] == target and extended == [*path, neighbour]
                empty_words = bytes.fromhex(blank["events"][str(target)][2])
                full_words = bytes.fromhex(occupied["events"][str(target)][2])
                assert len(empty_words) == 1 and len(full_words) == 2
                assert full_words[:1] == empty_words
            else:
                assert not extended
            opening_lengths[max(0, len(path) - 1)] += 1
    assert opening_lengths == {15: 16, 7: 4, 0: 4}
    print("24 matched exposures: every booked upstream word and retained writer agrees. "
          "Only the occupied target pays its neighbour on the 20 active pairs.")


if __name__ == "__main__":
    assert __debug__
    main()
