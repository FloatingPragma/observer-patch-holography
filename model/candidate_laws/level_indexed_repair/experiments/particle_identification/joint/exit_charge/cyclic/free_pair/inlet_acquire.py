"""Run the common-inlet layout through the unmarked pair service."""

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import acquire
import inlet


def chart(level, near):
    n, gate, turn = inlet.ANCHORS[level]
    return inlet.mount(n, near, gate, turn)


def menu(level, labels):
    n = inlet.ANCHORS[level][0]
    for key, (delays, lower, upper, present) in inlet.releases():
        hands, donors, _, ends = inlet.layout(n, delays, lower, upper)
        yield (key, {labels[u]: labels[v] for u, v in hands.items()},
               [labels[u] for u in donors], [labels[u] for u in ends], present)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    acquire.run(bool(sys.argv[1:]), HERE / "inlet.json.gz", chart=chart, menu=menu)
