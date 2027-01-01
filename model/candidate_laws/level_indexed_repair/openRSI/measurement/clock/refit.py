"""Check the two-question readout and the sharp uniform errors from archived books."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import prod, sqrt
from pathlib import Path
from runpy import run_path

D = run_path(str(Path(__file__).with_name("disclosure.py")))
SIGNS = (-1, 1)


def panel(rows, enroll, turn):
    agree = [Counter(), Counter()]
    for which, s in product((0, 1), SIGNS):
        axis = which * (1 if turn else 4)
        joint = Counter()
        late = Counter()
        for v, x in enroll(axis, s < 0):
            records, word = rows[f"{v}{x}{turn}"]
            a, b, u = records[0]
            z = a * b * u
            m = a * b * D["signs"](word)[0]
            assert m == prod(records[4])
            joint[a, b, z, m] += 1
            late[prod(records[7])] += 1
        assert late == {s: 8, -s: 24}
        for a, b in product(SIGNS, repeat=2):
            assert joint[a, b, s, s] == 2
            assert joint[a, b, s, -s] == (6 if which == 0 else 0)
            assert joint[a, b, -s, s] == (6 if which == 1 else 0)
        assert joint.total() == 32
        agree[which] += joint
    assert agree[0] == agree[1]


def attain():
    root = (4 - sqrt(14)) / 16
    low = F("0.01614641332662")
    high = F("0.01614641332664")

    def poly(e):
        return 128 * e**2 - 64 * e + 1

    assert poly(low) > 0 > poly(high) and low < root < high
    for e, commute in ((root, False), (1 / 16, True)):
        if commute:
            # A,B, sector weight, z, m, N.
            hidden = []
            for sign in SIGNS:
                hidden.extend(
                    [
                        (sign, sign, 1 / 8, sign, sign, -sign),
                        (sign, -sign, (0.75 - 2 * e) / 2, sign, -sign, sign),
                        (sign, sign, e / 2, sign, -sign, -sign),
                        (sign, sign, e / 2, -sign, sign, -sign),
                    ]
                )
            # For the opposite assignments the N reply must be unbiased.
        a = (0.25 - 2 * e) / 0.75
        b = 1 - 2 * e / 0.75
        if not commute:
            assert abs(a * a + b * b - 1) < 1e-14
        for which, s in product((0, 1), SIGNS):
            target = Counter({(s, s): 0.25, (s, -s) if which == 0 else (-s, s): 0.75})
            got = Counter()
            if commute:
                signed = 0
                for x, y, p, z, m, n in hidden:
                    wt = p * (1 + s * (x, y)[which])
                    got[z, m] += wt
                    signed += wt * n if x == y else 0
            else:
                # Maximally mixed in each block. Bloch vectors of the
                # selected preparation are s X or s(a X +/- b Z).
                signed = -s * (0.25 + 0.75 * a)
                for t in SIGNS:
                    got[t, t] = 0.25 * (1 + t * s) / 2
                    got[t, -t] = 0.75 * (1 + t * s * b * (1 - 2 * which)) / 2
            assert abs(got.total() - 1) < 1e-14 and min(got.values()) >= 0
            error = (
                sum(abs(got[z, m] - target[z, m]) for z, m in product(SIGNS, repeat=2))
                / 2
            )
            assert abs(error - e) < 1e-14
            assert abs(abs(signed + s / 2) / 2 - e) < 1e-14
    print("Worst TV, unrestricted and commuting", root, 1 / 16)


def main():
    device = D["SOURCE"] / "device.py"
    assert sha256(device.read_bytes()).hexdigest() == D["DEVICE_DIGEST"]
    enroll = run_path(str(device))["enroll"]
    original = D["archive"](D["SOURCE"], D["SOURCE_DIGEST"])
    later = D["archive"](D["SOURCE"] / "after", D["AFTER_DIGEST"])
    assert len(later) == 3
    for base, after in zip(original, later, strict=True):
        rows = D["read"](base, after)
        for turn in (0, 1):
            panel(rows, enroll, turn)
    print("Four poles, both orders and all three placements checked")
    attain()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
