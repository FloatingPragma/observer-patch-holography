"""Independent integer accounts, using only the two endpoints' reports."""

from .read import archive
from .release import EXTRA, OTHER, apparatus, extra_keys, keys, other_keys


def check(rows, arm, i, contacts):
    """Check all allocations including blocked payments and the strict stop."""
    q = [6] * 20
    if arm == 4:
        q[0], q[4], q[7] = 10, 8, 7
    else:
        q[0], q[6], q[15] = 10, 8, 8 if arm == 0 else 7
    sign = 1 - 2 * (i % 2)
    s = [sign, -sign] + [0] * 18
    e = [0] * len(contacts)
    initial = sum(q) + 4
    for kind, edge, bit, mask, outcome, *data in rows:
        a, b = contacts[edge]
        assert mask in range(4) and bit in (0, 1)
        if kind == "reserve":
            assert not data
            donor, peer = (b, a) if bit else (a, b)
            if mask == 3 and q[donor] > 6:
                q[donor] -= 1
                q[peer] += 1
                assert outcome == "transferred"
            else:
                assert outcome == ("waiting" if mask != 3 else "empty_reserve")
            continue
        assert kind == "load"

        def book():
            return dict(load=[1 + s[a], 1 + s[b]], reserve2=[q[a], q[b]], electric=[e[edge]])

        before, after, answers = data
        assert before == book()
        if mask != 3:
            assert outcome == "waiting" and not answers
        elif s[a] * s[b] == -1:
            assert outcome == "strict" and e[edge] == 0 and len(answers) == 4
            e[edge] = -s[a]
            s[a] = s[b] = 0
            q[a], q[b] = q[b] + 1, q[a] + 1
        else:
            assert abs(s[a] - s[b]) == 1
            old, new = (a, b) if s[a] else (b, a)
            assert bit == int((old < new) == (s[old] < 0))
            written = e[edge] + s[b] - s[a]
            price = written**2 - e[edge] ** 2
            k = answers[-1] if arm not in (2, 3) else 0
            assert k in (-1, 0, 1)
            vacant = q[new] - price + k
            carried = q[old] - price - k
            if min(vacant, carried) < 6:
                assert outcome == "insufficient_reserve" and len(answers) == 1
            else:
                assert outcome == "odd" and len(answers) == 2 + (arm != 3)
                s[new], s[old], e[edge] = s[old], 0, written
                q[old], q[new] = vacant, carried
        assert after == book()
        assert sum(q) + 2 * (sum(v * v for v in e) + sum(map(abs, s))) == initial
    assert outcome == "strict" and not any(s) and min(q) >= 6
    assert sum(map(abs, e)) == 1 and sum(q) == initial - 2


def verify():
    contacts = apparatus()[0][0].pair.tolist()
    for path, sample in ((None, keys()), (EXTRA, extra_keys()), (OTHER, other_keys())):
        _, trials = archive() if path is None else archive(path)
        for (arm, i), rows in zip(sample, trials, strict=True):
            check(rows, arm, i, contacts)


if __name__ == "__main__":
    verify()
