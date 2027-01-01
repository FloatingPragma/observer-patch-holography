"""Score two reserved preparations on the three neighbouring books and then N's."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DESIGN = run_path(str(HERE / "design.py"))
R = DESIGN["R"]
LAB = R["LAB"]
N, W, P, Z = LAB["CREW"]
LEAF = run_path(str(HERE.parent / "exterior_clock/read.py"))
DIGESTS = {
    "AB": "cb8c25cea4a3bb1b83ab64ec05ba65f20b2cb154c0ecb5750c311184de22c7c1",
    "BA": "816b4ede238bccb6bedc0c1702f8961af18d40ecff717b4c7bdc677aadb1f64f",
}


def archive(name):
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == DIGESTS[name]
    return json.loads(raw)


def forecast(words):
    # Never pass N, donor labels, tickets, boundary indices or a command count.
    leaves = [bytes.fromhex(words[str(x)]) for x in (W, P, Z)]
    position = len(LEAF["OPENING"][0])
    counts = list(map(len, LEAF["OPENING"][1:]))
    start = LEAF["BEGIN"]
    reports, predictions = [], []
    while counts[0] < len(leaves[0]):
        bits = tuple((word[i] < 3, word[i + 9] >= 3)
                     for word, i in zip(leaves, counts, strict=True))
        _, start, expected, cut, by = LEAF["predict"](start, bits)
        tenth = len(R["prefix"](expected[0], 10))
        payer = LAB["CREW"][LEAF["AT_N"].index(expected[0][tenth - 1])]
        predictions.append((position + tenth, payer, position + cut[0], start))
        reports.append((tuple(counts), by))
        position += len(expected[0])
        counts = [i + len(w) for i, w in zip(counts, expected[1:], strict=True)]
    assert counts == list(map(len, leaves))
    return predictions, reports


def moments(series):
    assert len(series) == 4610
    triples = Counter(zip(series[:-2], series[1:-1], series[2:], strict=True))

    def count(a, b):
        return 1 + 2 * (a[0] == b[0]) + (a == b)

    for a, b, c in product(product(range(3), repeat=2), repeat=3):
        assert triples[a, b, c] == 2 * count(a, b) * count(b, c)
    for axis, x in enumerate((Fraction(7, 16), Fraction(1, 16))):
        f = [3 * (v[axis] == 0) - 1 for v in series]
        assert tuple(Fraction(sum(f[j] * f[j + k] for j in range(4608)), 9216)
                     for k in range(3)) == (1, x, x*x)


def paid(ledger, name, predictions, reports):
    # Project issued and received ordinals onto each observer's OWN book.
    # Interleaving of payments off that book is never a clock.
    previous = {}
    op = Counter()
    returning = {}
    last_n, anchors = 1, {P: [], Z: []}
    merged = bytearray()
    sales = 0
    for u, v, out, inc, _, credit in ledger:
        op[u] += 1
        op[v] += 1
        for x, code in ((u, out), (v, inc)):
            if x in (P, Z):
                merged.append(code + 8 * (x == Z))
        if v == N:
            assert credit == last_n + 1
            sent = previous.get(u)
            reply = sent is not None and sent[0] == N and sent[1] == op[N] - 1
            returning[credit] = (op[N], u, op[u], reply)
            if u in anchors and sent is not None:
                _, _, issued_after, local = sent
                if local in range(28 + (u == Z), 558, 264):
                    anchors[u].append((local, issued_after, credit))
            last_n = credit
        if v not in LAB["CREW"]:
            sales += 1
            # After forecasting, check every inferred start independently.
            if (sales - 1) % 28 == 0 and (sales - 1) // 28 < len(reports):
                assert tuple(op[x] for x in (W, P, Z)) == reports[(sales - 1)//28][0]
        previous[u] = None
        previous[v] = (u, op[u], last_n, credit)
    # The two transfers must *meet* at the chosen receipt and next local issue.
    # The issue date at N is bounded using only the preceding N receipt.
    js = (2, 24 if name == "AB" else 22, 44)
    for u in (P, Z):
        assert len(anchors[u]) == 3
        for k, (local, after, back) in enumerate(anchors[u]):
            assert local == 28 + (u == Z) + k * 264
            assert 2 + 14 * js[k] <= after < back <= 2 + 14 * (js[k] + 1)
    gaps = Counter()
    for j, (prediction, (starts, by)) in enumerate(zip(predictions, reports, strict=True)):
        n0 = 2 + 14 * j
        # Evidence each of the six signs really precedes the forecast target.
        latest = {}
        for i in range(1, 10):
            _, payer, index, _ = returning[n0 + i]
            if index >= starts[(W, P, Z).index(payer)] + 10:
                latest.setdefault(payer, i)
        assert len(latest) == 3 and max(latest.values()) == by
        tenth, sender, _, is_reply = returning[n0 + 10]
        assert is_reply
        assert prediction[:3] == (tenth, sender, returning[n0 + 14][0])
        gaps[tenth - returning[n0 + 9][0]] += 1
    return merged, anchors, gaps


def trial(lab, data, name, mount, pairs, table, later, sealed):
    row = data[mount]
    forecasts, reports = sealed
    # Unseal N and the control program only after the forecasts.
    answers = tuple(R["decode"](bytes.fromhex(row["words"][str(N)]), table))
    assert [r[3] for r in forecasts] == [s for s, _ in answers]
    series = [R["reading"](R["BEGIN"])] + [R["reading"](s) for s, _ in answers]
    moments(series)
    ledger = []
    assert pairs == data["pairs"]
    observations = R["audit"](lab, row, pairs, answers, later,
                               payment_count=361233, ledger=ledger)
    exposures = Counter((s, d+e, f+g) for (s, d, e, *_), (_, f, g, *_) in pairwise(observations))
    assert exposures == Counter({x: 2 for x in product(R["CUTS"], DESIGN["WORDS"], DESIGN["WORDS"])})
    merged, anchors, gaps = paid(ledger, name, forecasts, reports)
    return forecasts, merged, anchors, gaps


def check():
    data = {name: archive(name) for name in DIGESTS}
    sealed = {(name, mount): forecast({str(x): run[mount]["words"][str(x)] for x in (W, P, Z)})
              for name, run in data.items() for mount in ("5/1", "6/-1")}
    pairs = DESIGN["preparations"]()
    _, later, _ = R["TEST"]["local_reader"]()
    table = R["table"]()
    results = {}
    for mount, lab in LAB["read"]("books.json.gz").items():
        ab, ba = (data[name][mount] for name in DIGESTS)
        assert ab["offsets"] == ba["offsets"]
        assert {int(x) for x in ab["words"] if ab["words"][x] != ba["words"][x]} == {N, W}
        a, b = [trial(lab, data[name], name, mount, pairs[name], table, later, sealed[name, mount])
                for name in DIGESTS]
        # Control: without equal N windows the projected P,Z events in the
        # native linear extension can be given identical consecutive dates.
        assert a[1] == b[1]
        differences = tuple(sum(x[k] != y[k] for x, y in zip(a[0], b[0], strict=True))
                            for k in range(4))
        assert differences[0] and differences[1] and differences[3]
        results[mount] = (len(a[0]) + len(b[0]), differences, a[2:], b[2:])
    first, second = results.values()
    assert first == second
    return first


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
