"""Check every bilateral contact and predict the work and race at 390."""

from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BENCH = run_path(str(HERE / "bench.py"))


def decode(logs, charts, priority):
    paid, heard = [], []
    for name, book in logs.items():
        out, inc = charts[name]
        if name == "390":
            inc = priority
        for visit, words in book:
            for word in bytes.fromhex(words):
                assert 0 <= word < 6
                if word < 3:
                    paid.append((visit, int(name), out[word]))
                else:
                    heard.append((visit, inc[word - 3], int(name)))
    assert sorted(paid) == sorted(heard)
    assert len(paid) == len(set(paid))
    return paid, heard


def check(level):
    archive = json.loads(gzip.decompress((HERE / f"level{level}.json.gz").read_bytes()))
    charts, rows = archive["charts"], archive["rows"]
    assert len(rows) == 42
    for arm in ("SHORT", "MATCHED", "LONG"):
        paths = BENCH[arm], BENCH["CLOCK"], BENCH["LATE"]
        assert all(len(set(p)) == len(p) for p in paths)
        assert all(
            set(p) & set(q) == {158, 390}
            for i, p in enumerate(paths)
            for q in paths[i + 1 :]
        )
        assert [p[1] for p in paths] == charts["158"][0] == [155, 157, 153]
        for reverse in (0, 1):
            priority = charts["390"][1][::-1] if reverse else charts["390"][1]
            for first, dose in BENCH["DOSES"]:
                start = charts["158"][0].index(first)
                active = (paths * 2)[start : start + dose]
                expected = {
                    (t, u, v)
                    for path in active
                    for t, (u, v) in enumerate(zip(path, path[1:]), 1)
                }
                arrivals = sorted(
                    ((len(p) - 1, p[-2]) for p in active),
                    key=lambda hit: (hit[0], priority.index(hit[1])),
                )
                for i, (t, _) in enumerate(arrivals[1:]):
                    expected.add((t + 1, 390, (385, 387)[i]))
                    if i == 0 and t + 2 <= 21:
                        assert BENCH["CLOCK"] in active
                        expected.add((t + 2, 385, 32))
                logs = rows[f"{arm}/{reverse}/{first}/{dose}"]
                paid, heard = decode(logs, charts, priority)
                assert set(paid) == expected
                assert [u for _, u, v in heard if v == 390] == [u for _, u in arrivals]
                assert [v for _, u, v in paid if u == 390] == [385, 387][
                    : max(0, dose - 1)
                ]
                assert [v for _, u, v in paid if u == 158] == [p[1] for p in active]
                if first == 155 and dose >= 2:
                    order = [u for _, u in arrivals[:2]]
                    assert (
                        order
                        == {
                            "SHORT": [387, 385],
                            "MATCHED": [u for u in priority if u in (387, 385)],
                            "LONG": [385, 387],
                        }[arm]
                    )
                    if dose == 3:
                        two = rows[f"{arm}/{reverse}/155/2"]["390"]
                        assert logs["390"] == two + [
                            [20, bytes([3 + priority.index(389)]).hex()],
                            [21, "00"],
                        ]
        print(level, arm, "verified all dose and priority settings")


def dispersion():
    for a in (Fraction(3, 2), Fraction(2), Fraction(4)):
        for u in (Fraction(0), Fraction(1, 16), Fraction(1, 4), Fraction(3, 4)):
            r = (1 - u / a**2) / (1 - u)
            assert (r - 1) / (r - 1 / a**2) == u
    r = Fraction(101, 100) ** 2
    assert (r - 1) / (r - Fraction(1, 4)) == Fraction(67, 2567)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in (202, 5, 4):
        check(level)
    dispersion()
