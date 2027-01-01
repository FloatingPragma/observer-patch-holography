"""Check the observed P, H, S and X contacts in the archived payment histories."""

import gzip
import json
from collections import Counter
from hashlib import sha256
from itertools import groupby, pairwise
from pathlib import Path

BASE = (Path(__file__).resolve().parents[2] / "experiments/particle_identification/joint"
        / "field_probe_x/reversible_command/continuation/lattice/same_clock/peer"
        / "two_returns/orbit/source")
FILES = {
    "disturbed/books": "3e6408fe3da490cb2a4565693fb8275f810f0fffa219548e6bb06a7f511219e5",
    "disturbed/single": "61558205773f8fe124678d3e51d89b111047a0638397261c27ed2dcbaf18a4f8",
    "disturbed/offset/books": "5c3dfa38047911855326878b24beeb6bee8cb2c0863d57b65b02946e00bc73e1",
    "turn/blind/books": "e30ce3ddb7aafdccf48162a48e1425ae4fdc83e753c9f225c16d13649c30eee4",
    "turn/blind/edge": "331c7a2a383919028a71013c1c6b6b1647ff190f66e1fabaf0928d721312ae83",
    "turn/blind/offset": "68c74cc46db7c0d9e14abf6ff12b4185e909e6aa06622f9ec5aa24b3237ec615",
}


def switches(bits):
    return sum(a != b for a, b in pairwise(bits))


def marks(receipts, learned, payer):
    """New X marks on H's P count. Record every increase in the chosen window."""
    result = []
    q = last = 0
    for c, m in zip((v for v in receipts if v >= 3), learned, strict=True):
        q += c == payer
        if 81 <= q <= 96 and m > last:
            assert c == payer
            result.append((q, m))
        last = m
    return result


def branch(z, incoming, first, limit=3):
    """S and X hands and excess. One input opportunity under the two lanes."""
    i, k, q, t = z
    assert t in (0, 1)
    back = t and k == 1
    q += incoming + int(back)
    paid = [(i + j) % 3 for j in range(min(limit, q))]
    return ((i + len(paid)) % 3, (k + t) % 3, q - len(paid),
            int(int(first) in paid)), int(int(not first) in paid)


def machine(first):
    """Reachable branch transitions and their minimal exact response memory."""
    zero = (int(first), 2, 0, 0)
    labels = {zero: 0}
    todo = [zero]
    while todo:
        z = todo.pop()
        for b in (0, 1):
            u, y = branch(z, b, first)
            j = labels[z]
            next_j = (j + b) % 8
            if first:
                predicted = b and j in (2, 5, 7)
            else:
                predicted = (b and j in (1, 4)) or (j == 7 and z[-1] == 1)
            assert y == predicted and u[2] == 0
            if u not in labels:
                labels[u] = next_j
                todo.append(u)
            assert labels[u] == next_j
    assert len(labels) == 11

    def word(z, limit=3):
        answer = ""
        for _ in range(16):
            z, b = branch(z, 1, first, limit)
            answer += str(b)
        return answer

    # The eight or nine classes predict all futures. Eight consecutive
    # deposits separate every class. A gap at phase 7 matters only on B.
    def label(z):
        return (labels[z], not first and labels[z] == 7 and not z[-1])

    reduced = {}
    for z in labels:
        moves = tuple((label(u), y) for u, y in
                      (branch(z, b, first) for b in (0, 1)))
        assert reduced.setdefault(label(z), moves) == moves
    assert len({word(z)[:8] for z in labels}) == len(reduced) == (8 if first else 9)
    steady = word(zero)
    assert steady == ("00100101" if first else "01001001") * 2
    assert word(zero, 1) == ("0010010010010010" if first else "0100100100100100")
    assert word((int(first), 1, 0, 0)) != steady
    assert branch(zero, 0, first) == (zero, 0)


def check(lab, key, run, counts):
    p, h, _, s, x, _, _ = lab["sites"]
    chart = lab["chart"]
    a = p == 662994
    assert a or p == 1728332
    assert chart[str(s)] == [[p, x, -1] if a else [x, p, -1], [x, p, -1]]
    assert chart[str(x)] == [[-1, s, -1], [s, -1, -1]]
    pw, hw, sw, xw = (bytes.fromhex(run["words"][str(v)]) for v in (p, h, s, x))
    oh = chart[str(p)][0].index(h)
    os = chart[str(p)][0].index(s)
    incoming = 3 + chart[str(p)][1].index(s)
    ip = 3 + chart[str(h)][1].index(p)
    groups = []
    for is_receipt, items in groupby(enumerate(pw), lambda item: item[1] >= 3):
        block = list(items)
        if is_receipt:
            groups.append((block[-1][0] + 1, [c for _, c in block]))
    (q, m), (r, n) = marks(hw, run["marks"][1], ip)
    assert (r - q, n - m) == (8, 3)
    cut = [j for j, (i, _) in enumerate(groups[:104]) if pw[:i].count(oh) == q - 1]
    j, = cut
    i = groups[j][0]
    assert pw[:groups[j + 8][0]].count(oh) == r - 1
    bits = tuple(int(incoming in g) for _, g in groups[j:j + 9])
    expected = tuple(map(int, "100100101" if a else "101001001"))
    assert bits == expected and switches(bits) == 6
    altered = list(bits)
    altered[6 if a else 5] = 0
    assert switches(altered) == 4

    # Match directed contact ordinals across the original books, including P's
    # extra issues. Verify both ends spend their last excess at the return.
    k = int(key[2])
    leaf = int(key[1]) - k
    cuts = []
    for close, mark in ((i, m), (groups[j + 8][0], n)):
        ordinal = pw[:close].count(incoming)
        seen = [idx for idx, c in enumerate(sw) if c == (0 if a else 1)]
        ss = seen[ordinal - 1] + (1 if a else 2)
        xx = [idx for idx, c in enumerate(xw) if c == 3][mark - 1] + 2
        assert xw[xx-2:xx] == bytes([3, 1])
        assert sw[ss-4:ss] == bytes([3, 4, 2, 0] if a else [3, 4, 1, 2])
        assert xw[:xx].count(1) == sw[:ss].count(3)
        assert pw[:close].count(os) == sw[:ss].count(4)
        assert sw[:ss].count(1 if a else 0) == mark
        assert 2 * (sw[:ss].count(3) + sw[:ss].count(4)) + k == ss
        assert 2 * mark + leaf == xx
        cuts.append((ss, xx))

    # P's projection after the first cut. At an S receipt record how often
    # P has paid S since that cut, even after normal full triples cease.
    paid = 0
    response = []
    for code in pw[i:]:
        paid += code == os
        if code == incoming:
            response.append(paid)
    full, tail = divmod(paid, 8)
    theory = []
    for first in range(0, paid, 8):
        for number in ([3, 6, 8] if a else [2, 5, 7]):
            if first + number <= paid:
                choices = {first + number}
                if not a and number == 7 and first + 8 <= paid:
                    choices.add(first + 8)
                theory.append(choices)
    assert all(v in choices for v, choices in zip(response, theory, strict=True))
    # S sees an X receipt (3) followed by a P receipt (4) or by
    # an issue. Its next issue pays either the outlet (A) or P (B).
    tail_s = sw[cuts[0][0]:]
    tail_x = xw[cuts[0][1]:]
    assert tail_s.count(4) == paid
    assert tail_s.count(3) == tail_x.count(1) == full + int(tail == 7)
    assert tail_x.count(3) == tail_s.count(1 if a else 0)
    gap = [tail_s[i + 1] != 4 for i, c in enumerate(tail_s) if c == 3]
    for j, missed in enumerate(gap):
        if a and j == full:
            assert missed and tail == 7 and response[-1] == 8 * j + 6
        else:
            assert response[3 * j + 2] == 8 * (j + 1) - int(not a and missed)
    counts["separate"] += sum(gap)
    counts["histories with gap"] += int(any(gap))
    counts["releases"] += 1
    counts["returns"] += len(response)
    counts["blocks"] += full
    counts["exits", tail] += 1
    counts["at seven"] += sum(v % 8 == 7 for v in response)
    counts["seven then eight"] += sum(v % 8 == 7 and v < paid for v in response)
    counts["offsets"].update(v % 8 for v in response)
    return q, r, paid, response


def run_all():
    for first in (True, False):
        machine(first)
    totals = {p: Counter(offsets=Counter()) for p in (662994, 1728332)}
    for name, digest in FILES.items():
        src = (BASE / (name + ".json.gz")).read_bytes()
        assert sha256(src).hexdigest() == digest
        for lab in json.loads(gzip.decompress(src)):
            p = lab["sites"][0]
            for key, run in lab["runs"].items():
                q, r, paid, response = check(lab, key, run, totals[p])
                if name == "disturbed/books" and key == "A30":
                    print(name, p, key, q, r, paid, response[-6:])
    for p, values in totals.items():
        counts = (values["releases"], values["returns"], values["blocks"],
                  values["separate"], values["seven then eight"], values["exits", 7])
        assert counts == ((80, 8558, 2833, 148, 0, 8) if p == 662994
                          else (90, 9590, 3169, 162, 159, 3))
        assert values["histories with gap"] == values["releases"]
        assert values["offsets"] == ({3: 2878, 6: 2847, 0: 2833} if p == 662994
                                     else {2: 3227, 5: 3191, 7: 162, 0: 3010})
        print(p, counts, sorted(values["offsets"].items()))
    # At epsilon = 1/50 the overlap bound is 7/25. Even replacing pi
    # by 3.14, the square of the correction is less than 1/9.
    assert 9 * 7**2 * (314**2 + 4 * 100**2) < 25**2 * 314**2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run_all()
