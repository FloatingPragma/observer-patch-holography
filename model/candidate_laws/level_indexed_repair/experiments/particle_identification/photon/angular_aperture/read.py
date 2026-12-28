"""Score mark-free payments at both ends and the common receiver's own clock."""

from collections import Counter, defaultdict, deque
from fractions import Fraction
from pathlib import Path
import gzip
import json
import sys


HERE = Path(__file__).resolve().parent


def decode(words, rosters):
    sent, received = Counter(), Counter()
    sends, receipts = defaultdict(list), defaultdict(list)
    for site, tape in words.items():
        u = int(site)
        sides = rosters[site]
        priority = sorted(sides)
        for op in bytes.fromhex(tape):
            assert 0 <= op <= 5  # no marker bits
            if op < 3:
                v = sides[op]
                sent[u, v] += 1
                sends[u].append(v)
            else:
                v = priority[op - 3]
                received[v, u] += 1
                receipts[u].append(v)
    assert sent == received
    return sends, receipts


def score():
    with gzip.open(HERE / "books.json.gz", "rt") as f:
        raw = json.load(f)
    shutter = raw["shutters"]
    ring, src, detector, last, clock = (
        raw[k] for k in ("ring", "source", "terminal", "last", "clock")
    )
    readings = {}
    prefixes = defaultdict(set)
    receiver_books = defaultdict(set)
    first_words = set()
    lengths = []
    for key, words in raw["books"].items():
        sends, receipts = decode(words, raw["rosters"])
        assert sends.pop(clock) == [detector]
        clock_book = receipts[detector]
        assert clock_book in ([clock], [last, clock])
        hit = len(clock_book) - 1
        receiver_books[hit].add(words[str(detector)])
        if key.startswith("dark/"):
            assert not sends and not hit
            continue

        sector, turn, opening = key.split("/")
        sector, turn = int(sector), int(turn)
        first_words.add(bytes.fromhex(words[str(src)])[0])
        walk = [src]
        remaining = {u: deque(out) for u, out in sends.items()}
        while remaining.get(walk[-1]):
            walk.append(remaining[walk[-1]].popleft())
        assert all(not moves for moves in remaining.values())
        assert walk[:2] == [src, ring[0]]
        ring_visits = [u for u in walk if u in ring]
        assert ring_visits[-1] == ring[sector]
        assert all(
            b == ring[(ring.index(a) + turn) % 6]
            for a, b in zip(ring_visits, ring_visits[1:])
        )
        assert [u for u in walk if u in shutter] == [shutter[sector]]
        k = walk.index(shutter[sector])
        prefixes[sector, turn].add(tuple(walk[: k + 1]))
        if hit:
            assert walk[-2:] == [last, detector]
        else:
            assert walk[-1] == shutter[sector]
        readings[sector, turn, opening] = hit
        lengths.append(len(walk) - 1)

    assert first_words == {0}
    assert all(len(paths) == 1 for paths in prefixes.values()) and len(prefixes) == 12
    assert receiver_books == {0: {"03"}, 1: {"0403"}}
    matrices = {}
    for turn in (1, -1):

        def response(axis, aperture):
            return Fraction(
                sum(readings[j, turn, aperture] for j in (axis, axis + 3)), 2
            )

        table = [[response(j, str(i)) for j in range(3)] for i in range(3)]
        assert table == [[int(i == j) for j in range(3)] for i in range(3)]
        for i in range(3):
            assert response(i, "alternate") == Fraction(1, 2)
            assert response(i, "open") == 1 and response(i, "closed") == 0
        matrices[turn] = [[int(x) for x in row] for row in table]

    # Exact trine Gram matrix for the three unit vectors in a plane. The
    # corresponding Born effects saturate the dimension-two bound in the text.
    gram = [
        [Fraction(1) if i == j else Fraction(-1, 2) for j in range(3)] for i in range(3)
    ]
    trine = [[(1 + x) / 2 for x in row] for row in gram]

    def witness(table):
        return sum(
            row[i] - Fraction(1, 2) * sum(row[j] for j in range(3) if j != i)
            for i, row in enumerate(table)
        )

    assert witness(trine) == Fraction(9, 4)
    assert all(witness(table) == 3 for table in matrices.values())
    # Integer pair (a,b) means a+b*z, z=exp(i*pi/3), with z^2=z-1.
    phases = [(1, 0)]
    for _ in range(5):
        a, b = phases[-1]
        phases.append((-b, a + b))
    harmonics = []
    for launch in range(3):
        first = tuple(
            Fraction(phases[launch][c] + phases[launch + 3][c], 2) for c in (0, 1)
        )
        assert first == (0, 0)
        second = tuple(
            sum(matrices[1][i][launch] * phases[2 * i][c] for i in range(3))
            for c in (0, 1)
        )
        assert second == phases[2 * launch]
        harmonics.append(second)
    return dict(
        native_exposures=len(raw["books"]),
        common_source=src,
        common_receiver=detector,
        signal_payer=last,
        closing_payer=clock,
        paid_path_length_range=[min(lengths), max(lengths)],
        receiver_words_hex={"passed": "0403", "stopped_or_dark": "03"},
        pass_by_aperture_row_and_launch_axis_column=matrices,
        alternating_aperture="1/2 on every axis",
        first_moment=[0, 0],
        second_moment_in_basis_one_and_exp_i_pi_over_three=harmonics,
        native_W=3,
        qubit_max_W="9/4",
    )


if __name__ == "__main__":
    result = score()
    out = HERE / "readings.json"
    if "--record" in sys.argv:
        out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    else:
        assert json.loads(out.read_text()) == json.loads(json.dumps(result))
    print("Matched 78 exposures, both directions, W = 3. Single-qubit bound = 9/4.")
