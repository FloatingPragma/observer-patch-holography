"""Six direction signs, every transition, the two archived tours and rotations."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ARCHIVE = (HERE.parents[5] / "particle_identification/joint/field_probe_x"
           / "reversible_command/continuation/lattice/same_clock")
D = run_path(str(HERE / "read.py"))
R = run_path(str(ARCHIVE / "replay.py"))
N, LEAVES = D["N"], D["LEAVES"]
DIGESTS = {
    "records": "44c928fd03153ae1a1d2efbc3e79943f56324c39409c6078c7a3d3cef283c719",
    "later": "acfd1a63fc215c22225a95987473d9c1b24397bea46020800105cfe09e36dbdf",
    "rotation": "13700657fad8de85bb30dd58e2d670df08b5be4bffbde4b746c906c5b2ec40eb",
}


def controls():
    transition = D["transition"]
    ready, noise = Counter(), Counter()
    for s, d, e in product(R["CUTS"], "NWPZ", "NWPZ"):
        t, first = D["move"](s, d + "NNNNNN")
        _, second = D["move"](t, e + "NNNNNN")
        for a, b in zip(D["books"](first)[1:], D["books"](second)[1:]):
            assert 6 <= len(a) <= 9 and 12 <= len(a) + len(b) <= 17
        end, words, _, at = transition(s, d + e)
        ready[at] += 1
        assert end in R["CUTS"] and D["choices"](D["flags"](words[1:])) == d + e
        for i, j in product((1, 2, 3), (0, 9)):
            flipped = bytearray(words[i])
            flipped[j] = (flipped[j] + 3) % 6
            changed = list(words[1:])
            changed[i - 1] = bytes(flipped)
            try:
                alt = D["choices"](D["flags"](changed))
            except ValueError:
                noise["invalid"] += 1
                continue
            assert alt != d + e and transition(s, alt)[1][1:] != tuple(changed)
            noise["wrong"] += 1
    assert ready == {8: 72, 9: 72} and noise == {"invalid": 540, "wrong": 324}

    # Nine operations per leaf fail even with all door labels.
    a, b = (transition((0, 0, 0, 2), pair) for pair in ("WN", "WW"))
    assert all(x[:9] == y[:9] for x, y in zip(a[1][1:], b[1][1:]))
    assert (a[2][0], b[2][0]) == (52, 49)

    # Even if the other two send all ten operations, each leaf must
    # distinguish four choices when the full pair is to be recovered.
    for i, x in enumerate("WPZ", 1):
        options = (transition((0, 0, 0, 2), d + e) for d, e in product("N" + x, repeat=2))
        assert len({tuple(w[:10] for j, w in enumerate(words) if j and j != i)
                    for _, words, _, _ in options}) == 1

    # A whole pair of books can hide the cut even if the final state is given.
    def two(first, second):
        state, a, cut, _ = transition(D["BEGIN"], first)
        end, b, _, _ = transition(state, second)
        return end, tuple(x + y for x, y in zip(a, b)), cut

    for left, right, observed in (
        (("PN", "NZ"), ("PZ", "NN"), (1, 2)),
        (("ZN", "NP"), ("ZP", "NN"), (1, 3)),
        (("NN", "NW"), ("NW", "NN"), (2, 3)),
    ):
        a, b = two(*left), two(*right)
        assert a[0] == b[0] and all(a[1][i] == b[1][i] for i in observed)
        assert a[2][0] != b[2][0]

    # Relax the correction order in long window 43. The last N grant
    # and first W grant exchange places after thirteen new N receipts.
    state = (2, 0, 2, 0)
    before, events = D["move"](state, "N" * 7 + ("Z" + "N" * 6) * 2 + "NNN")
    assert before == (1, 0, 1, 2) and sum(c >= 3 for c in D["books"](events)[0]) == 13
    left, right = (D["move"](before, seq) for seq in ("NW", "WN"))
    assert left[0] == right[0]
    a, b = (D["books"](events) for _, events in (left, right))
    assert a[1:] == b[1:] and (a[0], b[0]) == (bytes((0, 3, 1)), bytes((3, 0, 1)))


def score(answers, ledger):
    """Compare both the serial cut and what paid order alone puts in its past."""
    counts, past, previous = Counter(), Counter(), Counter()
    n_credit, buyers, index = 1, 0, 0
    latest = {}
    for src, dst, *_ in ledger:
        counts[src] += 1
        counts[dst] += 1
        if dst == N:
            n_credit += 1
            past[src] = counts[src]
            if counts[src] - previous[src] >= 10:
                latest.setdefault(src, n_credit)
            if n_credit == 2 or (n_credit - 2) % 14:
                continue
            forecast = answers[index]
            assert len(latest) == 3 and max(latest.values()) == forecast["confirmed_by"]
            assert n_credit == forecast["n_receipt"] and counts[N] == forecast["n_position"]
            assert counts[N] - (n_credit - 1) == forecast["n_issues"]
            for x, key in zip(LEAVES, "wpz"):
                assert counts[x] == forecast[key] and past[x] == forecast[key + "_past"]
            index += 1
        elif dst not in LEAVES:
            buyers += 1
            if (buyers - 1) % 28:
                continue
            if buyers > 1:
                assert buyers == 28 * index + 1
                assert all(counts[x] == answers[index - 1][key + "_end"]
                           for x, key in zip(LEAVES, "wpz"))
            previous = counts.copy()
            latest.clear()
    assert index == len(answers) and buyers == 28 * index + 1


def check():
    controls()
    labs = R["LAB"]["read"]("books.json.gz")
    _, later, _ = R["TEST"]["local_reader"]()
    code = R["table"]()
    count = 0
    for name, digest in DIGESTS.items():
        raw = decompress((ARCHIVE / (name + ".json.gz")).read_bytes())
        assert sha256(raw).hexdigest() == digest
        data = json.loads(raw)
        arms = data if name == "rotation" else {name: data}
        for arm, batch in arms.items():
            for label, lab in labs.items():
                row = batch[label]
                leaves = {x: row["words"][str(x)] for x in LEAVES}
                answers = D["decode"](leaves)
                # Open N and the registered command list only after the forecasts.
                direct = tuple(R["decode"](bytes.fromhex(row["words"][str(N)]), code))
                assert [r["report"] for r in answers] == [s for s, _ in direct]
                assert [r["pair"] for r in answers] == batch["pairs"]
                if name == "later":
                    assert answers[41]["report"] == (2, 0, 2, 0)
                    assert answers[42]["pair"] == "NZ" and row["resets"][42] == "NNNNWWW"
                ledger = []
                n = {"original": 41751, "forward": 41832, "reverse": 41787}.get(arm, 180657)
                R["audit"](lab, row, batch["pairs"], direct, later, payment_count=n, ledger=ledger)
                score(answers, ledger)
                count += len(answers)
    assert count == 8090
    return count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check(), "cuts verified on the two mountings. All 144 transitions checked.")
