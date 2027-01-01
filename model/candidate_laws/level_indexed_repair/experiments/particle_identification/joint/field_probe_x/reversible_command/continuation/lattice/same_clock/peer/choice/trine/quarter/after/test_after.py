"""Verify the new local books against both direct gate orders and the trine calibration."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import unittest

HERE = Path(__file__).resolve().parent
CAL = run_path(str(HERE.parent / "check.py"))
Q, R = CAL["Q"], CAL["R"]
DIGEST = "55c4265d651b541147bd9fcb6a361194fdc488483a3322a3c33a5d748073f5d9"


def archive(folder, digest):
    data = decompress((folder / "books.json.gz").read_bytes())
    assert sha256(data).hexdigest() == digest
    return json.loads(data)


def receipts(frame, role):
    return [w // 8 for w in bytes.fromhex(frame[role]) if 3 <= w % 8 <= 5]


def sign(mask):
    assert mask in (3, 5, 7)
    return -1 if mask == 7 else 1


def audit(base, lab):
    roles = lab["roles"]
    assert base["mount"] == lab["mount"]
    assert roles == dict(j=base["root"], **{k: base["cells"][2][k] for k in "uvxy"})
    assert set(lab["trials"]) == {name for name, _, _ in Q["programs"]()}
    rows = {}
    for name, r in lab["trials"].items():
        fresh, loop = r["direct"], r["exchange"]
        assert fresh["j"] == loop["j"] and len(fresh["j"]) == 6
        a, b = map(sign, receipts(fresh, "j"))
        for k in "xy":
            assert fresh[k] == loop[k] == ""
        # U sends its own mask, V returns the union. Both have one new receipt.
        left, right = receipts(fresh, "u"), receipts(fresh, "v")
        assert len(left) == len(right) == 1 and left[0] | right[0] == 7
        assert receipts(loop, "u") == left + [7] and receipts(loop, "v") == right + left
        for k in "uv":
            assert loop[k].startswith(fresh[k]) and len(loop[k]) == 6
        ans = {}
        for label, index, outlet, unused in (("Z", 0, "x", "y"), ("M", 4, "y", "x")):
            direct = r["direct" + label]
            old = base["records"][name + str(index)]
            assert direct == {k: old[str(who)] for k, who in roles.items()}
            for mode in ("direct", "exchange"):
                shot = r[mode + label]
                word = bytes.fromhex(shot["j"])
                assert shot["j"].startswith(fresh["j"]) and len(word) == 5
                assert not shot[unused]
                (last,) = receipts(shot, outlet)
                assert receipts(shot, "j")[2:] == [last]
                ans[mode + label] = R["observe"](word)
                assert ans[mode + label] == a * b * sign(last)
                if mode == "exchange":
                    assert last == 7
        for action in ("blank", "mark"):
            prefix, shot = r[action], r[action + "M"]
            assert prefix["y"] == "" and receipts(shot, "y") == [7]
            assert shot["j"] == prefix["j"] and shot["j"].startswith(fresh["j"])
            assert prefix["j"] == r["directZ" if action == "mark" else "exchangeZ"]["j"]
            ans[action] = a * b * sign(receipts(shot, "y")[0])
        rows[name] = (a, b, ans)
    return rows


def counts(rows, pool, turn):
    """Score each choice separately. Any conditioning uses the same trial."""
    n = len(pool)
    hist = Counter()
    for v, t in pool:
        a, b, ans = rows[f"{v}{t}{turn}"]
        for k, result in ans.items():
            hist[k, result] += 1
            hist[k, result == -a * b, "forecast"] += 1
            hist[k, result, a, b] += 1
            if k == "mark":
                # Recorded on this run, verified equal to the direct Z book.
                hist[k, result, ans["directZ"]] += 1
    for label in ("Z", "M"):
        for q in (-1, 1):
            assert hist["exchange" + label, q] == n // 2
            for a, b in product((-1, 1), repeat=2):
                assert hist["direct" + label, q, a, b] * 4 == hist["direct" + label, q]
                assert hist["exchange" + label, q, a, b] == (
                    n // 4 if q == -a * b else 0
                )
        assert hist["direct" + label, True, "forecast"] == n // 2
        assert hist["exchange" + label, True, "forecast"] == n
    for z, m in product((-1, 1), repeat=2):
        assert hist["mark", m, z] * 2 == hist["directZ", z]
        assert hist["blank", m] == n // 2
    return tuple(
        hist[k, 1]
        for k in ("directZ", "directM", "exchangeZ", "exchangeM", "mark", "blank")
    )


class LateChoice(unittest.TestCase):
    def test_local_books(self):
        CAL["check"]()
        old = archive(HERE.parent, R["DIGEST"])
        new = archive(HERE, DIGEST)
        for base, lab in zip(old, new, strict=True):
            rows = audit(base, lab)
            covered = set()
            for minus in (False, True):
                for v, t in Q["enroll"](4, minus):
                    r = lab["trials"][f"{v}{t}0"]["directM"]
                    signs = tuple(map(sign, receipts(r, "j")))
                    assert R["observe"](bytes.fromhex(r["j"])) == (-1 if minus else 1)
                    covered.add(signs)
            assert covered == set(product((-1, 1), repeat=3))
            example = lab["trials"]["100"]
            prefix, slot = ("1b1d18", 4) if lab["mount"][0] == 4 else ("1c1b18", 5)
            for stage, mask in (
                ("directZ", 3),
                ("directM", 5),
                ("exchangeZ", 7),
                ("exchangeM", 7),
            ):
                assert example[stage]["j"][:8] == prefix + f"{8 * mask + slot:02x}"
            for axis, minus, turn in product(CAL["ENROLLED"], (False, True), (0, 1)):
                counts(rows, list(Q["enroll"](axis, minus)), turn)
            left = list(Q["enroll"](1))
            balanced = 2 * left + list(Q["enroll"](0))
            for turn in (0, 1):
                assert counts(rows, left, turn) == (8, 20 + 12 * turn, 16, 16, 16, 16)
                assert counts(rows, balanced, turn) == (
                    48,
                    48 + 24 * turn,
                    48,
                    48,
                    48,
                    48,
                )
            for v, t in balanced:
                assert (
                    lab["trials"][f"{v}{t}0"]["directZ"]["j"]
                    == lab["trials"][f"{v}{t}1"]["directZ"]["j"]
                )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    unittest.main()
