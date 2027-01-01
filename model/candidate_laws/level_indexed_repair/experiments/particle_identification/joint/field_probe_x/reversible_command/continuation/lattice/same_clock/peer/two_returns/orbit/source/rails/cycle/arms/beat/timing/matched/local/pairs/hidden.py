"""Reserve D's whole book and H's suffix when predicting a deferred trip."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PAIR = run_path(str(HERE / "check.py"))
H, C1, D, E = 1, 6, 8, 9


def slot(lab, who, sender):
    return 3 + lab["priority"][who].index(lab["ids"][sender])


def cycle(lab):
    """Eight full contacts with H. Simulate only the two branch workers."""
    d, e = lab["hand"][D], lab["hand"][E]
    owed = 0
    word = bytearray()
    for _ in range(8):
        # E responds to D's previous issue. H also pays D.
        batch = [slot(lab, D, H)]
        if owed:
            if lab["near"][E][e] == lab["ids"][D]:
                batch.append(slot(lab, D, E))
            e = (e + 1) % 3
        word.extend(sorted(batch))
        owed = 0
        for _ in batch:
            word.append(d)
            owed += lab["near"][D][d] == lab["ids"][E]
            d = (d + 1) % 3
    # The last E payment is absorbed, even if H skips a purchase.
    assert owed == 1 and lab["near"][E][e] not in lab["ids"]
    assert (d, (e + 1) % 3) == (lab["hand"][D], lab["hand"][E])
    assert len(word) == 18 and sum(z >= 3 for z in word) == 9
    return bytes(word)


def predict(lab, h, fuel):
    """Uses only H's book through the intake before its payment 449 to P."""
    assert h.count(2) == h.count(0) == h.count(1) == 448
    credits = sum(z >= 3 for z in h)
    jobs = fuel + credits - 3 * 448
    assert credits == 813 and jobs in (2, 3)
    # In the 55-group branch C, groups 9 and 10 predict groups 449 and 450.
    starts = [i for i, t in enumerate(h) if t == 2]
    c = slot(lab, H, C1)
    assert [h[starts[j - 1] : starts[j]].count(c) for j in (9, 10)] == [1, 0]
    late = jobs == 2
    dispatch = credits + 2 * late
    incoming = [slot(lab, H, 0), slot(lab, H, D)]
    if not late:
        incoming.append(c)
    close = dispatch + 1 + sorted(incoming).index(slot(lab, H, D))
    d = cycle(lab) * 56
    v = lab["near"][D].index(lab["ids"][H])
    answer = d.count(v) + 1
    return d + bytes([slot(lab, D, H), v]), answer, dispatch, close


def score(lab, row, fuel):
    h = bytes.fromhex(row["words"][H])
    boundary = [i for i, t in enumerate(h) if t == 2][448]
    prefix, answer, launch, arrival = predict(lab, h[:boundary], fuel)
    # Open both withheld records only for scoring.
    d = bytes.fromhex(row["words"][D])
    assert d.startswith(prefix) and answer == 169
    assert len(prefix) == 1010 and sum(t >= 3 for t in prefix) == 505
    send = [i for i, t in enumerate(h) if t == 1][448]
    heard = [i for i, t in enumerate(h) if t == slot(lab, H, D)][answer - 1]
    assert send < heard
    assert sum(t >= 3 for t in h[:send]) == launch
    assert sum(t >= 3 for t in h[: heard + 1]) == arrival
    return launch, arrival


def main():
    load = PAIR["BASE"]["load"]
    panels = load(HERE / "pairs.json.gz", PAIR["PAIRS"])
    cases = load(HERE / "cut.json.gz", PAIR["CUT"])
    counts = Counter()
    for (lab, _), rows in zip(panels, cases, strict=True):
        pairs = set()
        for code in PAIR["CODES"]:
            a, b = [rows[f"{fuel}/{code}"] for fuel in (534, 533)]
            pair = (score(lab, a, 534), score(lab, b, 533))
            assert a["words"][D][:2020] == b["words"][D][:2020]
            pairs.add(pair)
            counts[pair] += 1
        assert len(pairs) == 1
    assert counts == {
        ((813, 815), (815, 817)): 4,
        ((813, 816), (815, 817)): 4,
        ((813, 815), (815, 816)): 4,
        ((813, 814), (815, 816)): 4,
    }
    print("32 withheld readings at D505, entry 1009, then issue 169 to H")
    print(counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
