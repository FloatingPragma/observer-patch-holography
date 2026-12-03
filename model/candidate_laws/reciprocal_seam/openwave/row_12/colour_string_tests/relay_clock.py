"""Date the seven material-separation settings with a separate local electric face clock."""

import argparse
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path

from ....electric import ElectricField, swap_term
from ..archived_gate_comparison import ARCHIVE, EXPECTED_MANIFEST, RUN, check
from .separation_work import geometry


HERE = Path(__file__).resolve().parent
H = F(1, 3)


def calibrate(size, exposures):
    """A separately prepared face reads its electric hand and the preceding change."""
    electric, magnetic = F(1), F(0)
    decoder = {(electric, magnetic): 0}
    for n in range(1, exposures + 1):
        magnetic -= size * H * electric
        electric += H * magnetic
        check((electric, magnetic) not in decoder, "Ambiguous face clock")
        decoder[electric, magnetic] = n
    return decoder


def tour(route, face, edges, decoder, *, pause=0, block=False):
    a, b = face[:2]
    initial = {}
    for x, y in zip(face, (*face[1:], a)):
        initial[tuple(sorted((x, y)))] = 1 if x < y else -1
    clock = ElectricField(edges, initial, faces=[face])
    blank = ElectricField(edges, faces=[face])
    stocks = {site: 1 for site in route}
    stocks[route[0]] = 2
    word = (F(1), F(0))

    def advance():
        previous = clock.read(a, b) - blank.read(a, b)
        clock.step(H)
        blank.step(H)
        after = clock.read(a, b) - blank.read(a, b)
        check(
            after == blank.read(b, a) - clock.read(b, a),
            "Opposing clock copies disagree",
        )
        return after, (after - previous) / H

    def leg(x, y):
        incoming = clock.read(x, y)
        term = swap_term(stocks[x], stocks[y], incoming)
        clock.apply_term(x, y, term)
        stocks[x], stocks[y] = term.left, term.right
        check(term.flux == incoming, "Same-charge ranging probe disturbed the hand")

    legs = list(zip(route, route[1:]))
    for i, (x, y) in enumerate(legs):
        if not (block and i == 0):
            leg(x, y)
        word = advance()
    arrived = stocks[route[-1]] == 2
    outbound = decoder[word]
    for _ in range(pause):
        word = advance()
    for i, (x, y) in reversed(list(enumerate(legs))):
        if not (block and i == 0):
            leg(y, x)
        word = advance()
    check(
        stocks[route[0]] == 2 and all(stocks[x] == 1 for x in route[1:]),
        "Unrestored timing stocks",
    )
    return dict(
        remote_tag_acknowledged=arrived,
        outward_hand_read=outbound,
        return_hand_word=[str(x) for x in word],
        elapsed_hand_read=decoder[word],
        timed_echo=decoder[word] if arrived else None,
    )


def run(archive):
    owners, edges, adj, path, _, _, _, _ = geometry(archive / RUN)
    source = path[0]
    j, k = min(
        (j, k)
        for j, k in combinations(sorted(adj[source]), 2)
        if j // 12 == source // 12 == k // 12 and k in adj[j]
    )
    face = (source, j, k)
    decoder = calibrate(len(face), 2 * (len(path) - 1) + 1)
    results = []
    for hops in range(1, len(path)):
        route = path[: hops + 1]
        standard = tour(route, face, edges, decoder)
        delayed = tour(route, face, edges, decoder, pause=1)
        withheld = tour(route, face, edges, decoder, block=True)
        check(
            standard["timed_echo"] == 2 * hops
            and delayed["timed_echo"] == 2 * hops + 1
            and withheld["timed_echo"] is None,
            "Range or control disagrees with the hand",
        )
        results.append(
            dict(
                receiver=[owners[route[-1] // 12], route[-1] % 12],
                contact_distance=hops,
                standard=standard,
                one_extra_wait=delayed,
                first_transfer_withheld=withheld,
            )
        )
    return dict(
        run=RUN,
        native_manifest_sha256=EXPECTED_MANIFEST,
        station=owners[source // 12],
        clock_face_ports=[x % 12 for x in face],
        clock_step=str(H),
        cases=results,
        scope="Elapsed readings from a commissioned colour-tag relay and a local triangular face clock "
        "on copies of the same separation chamber. Each completed transfer receives one face-clock "
        "exposure. A delayed reply changes elapsed time at fixed distance. No free-flight or proper-length calibration.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    args = cli.parse_args()
    result = run(args.archive)
    report = json.dumps(result, indent=2) + "\n"
    out = HERE / "relay-clock.json"
    if args.verify:
        check(out.read_text() == report, "Timing readings changed")
    else:
        out.write_text(report)
    print(
        "Acknowledged round trips:",
        [r["standard"]["timed_echo"] for r in result["cases"]],
    )
