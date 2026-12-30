"""Read the buyers' own response words, and independently pair the decisive flights."""

import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PRIOR = run_path(str(HERE.parent / "read.py"))
SOURCES = {"original": 0, "same": 10, "opposite": 4, "zero": 2}
LAST = 2330


def count_intakes(word):
    return sum((code & 7) >= 3 for code in bytes.fromhex(word))


def first_difference(left, right):
    return next(
        i
        for i, pair in enumerate(zip(left, right, strict=False), 1)
        if pair[0] != pair[1]
    )


def pair_tickets(pages):
    """Trace the one surplus from its known launch. Exhaust both ends' words."""
    words = {int(u): iter(bytes.fromhex(w)) for u, w in pages.items()}
    u = LAST
    path = [u]
    previous = {}
    while True:
        code = next(words[u])
        side = code & 7
        assert side < 3 and code >> 3 == 31
        if u in previous:
            assert side == (previous[u] + 1) % 3
        previous[u] = side
        v = PRIOR["contacts"](u)[side]
        path.append(v)
        if PRIOR["drains"](5, v):
            break
        senders = sorted(k for k in PRIOR["contacts"](v) if not PRIOR["drains"](5, k))
        assert next(words[v]) == 8 * 31 + 3 + senders.index(u)
        u = v
    assert all(next(iterator, None) is None for iterator in words.values())
    return path


def main():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    archive = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    weights = PRIOR["METER"]["weights"]()
    labels = {"original": (1, 0), "same": (1, 0), "opposite": (2, 0), "zero": (0, 0)}
    assert set(data) == {"101", "124", str(LAST)}
    for name, source in SOURCES.items():
        assert PRIOR["vector"](weights, source) == labels[name]
        for site, samples in data.items():
            assert set(samples) == set(SOURCES) | {"blank"}
            assert (
                samples[name]["source_word"] == archive["arms"][name]["books"][site][3]
            )
    for site, last, local_version, opcode in (
        (101, 9, 46, (0, 5)),
        (124, 8, 41, (0, 4)),
        (LAST, 321, 770, (1, 4)),
    ):
        rows = data[str(site)]
        words = {key: arm["answers"] for key, arm in rows.items()}
        assert all(len(ws) == last + 1 for ws in words.values())
        firsts = tuple(
            first_difference(words[x], words[y])
            for x, y in (
                ("blank", "original"),
                ("original", "same"),
                ("same", "zero"),
                ("original", "opposite"),
            )
        )
        if site != LAST:
            # The second positive donor already differs from the neutral one on
            # the first inquiry. The third detects zero against the original.
            assert firsts == (1, 1, 1, last)
            assert first_difference(words["original"], words["zero"]) == 3
        else:
            assert firsts == (1, 44, 62, 321)
            assert len({tuple(words[n][:321]) for n in SOURCES}) == len(SOURCES)
        encoded = {name: bytes.fromhex("".join(a)) for name, a in words.items()}
        assert (
            first_difference(encoded["original"], encoded["opposite"]) == local_version
        )
        assert (
            tuple(encoded[n][local_version - 1] % 8 for n in ("original", "opposite"))
            == opcode
        )
        print(
            site,
            "first original/opposite inquiry",
            last,
            "local entry",
            local_version,
            opcode,
        )

    rows = data[str(LAST)]
    answers = {
        key: [count_intakes(w) for w in row["answers"]] for key, row in rows.items()
    }
    assert len({rows[name]["source_word"] for name in SOURCES}) == 1
    assert rows["opposite"]["answers"][:320] == rows["original"]["answers"][:320]
    first_words = bytes.fromhex("".join(rows["original"]["answers"]))
    assert sum(code % 8 >= 3 for code in first_words[:769]) == 224
    assert [answers[n][320] for n in ("blank", *SOURCES)] == [0, 1, 2, 2, 2]
    for name in SOURCES:
        returns = {int(k): count_intakes(v) for k, v in rows[name]["reverse"].items()}
        for k in (320, 321):
            assert (
                sum(answers[name][:k]) + count_intakes(rows[name]["source_word"])
                == sum(answers["blank"][:k]) + returns[k]
            )
        assert answers[name][320] == answers["blank"][320] + returns[321] - returns[320]
        print(
            "Source",
            SOURCES[name],
            "late returns",
            returns,
            "held forecast",
            answers[name][320],
        )
    for k, pivot, expected in [(29, 4101, (4124, 4102)), (321, 4097, (4102, 8192))]:
        a, b = (
            pair_tickets(rows[name]["held"][str(k)])
            for name in ("original", "opposite")
        )
        stop = first_difference(a, b) - 1
        assert a[stop - 1] == b[stop - 1] == pivot and (a[stop], b[stop]) == expected
        if k == 321:
            assert (len(a) - 1, len(b) - 1) == (1758, 1559)
            assert (a.count(LAST) - 1, b.count(LAST) - 1) == (1, 2)
        print(
            "Question", k, "first distinct issue", stop, "from", pivot, "to", expected
        )


if __name__ == "__main__":
    assert __debug__
    main()
