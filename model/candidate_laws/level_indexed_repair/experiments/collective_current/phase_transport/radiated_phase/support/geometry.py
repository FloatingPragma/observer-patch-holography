"""Match every native port, priority slot and opening entry to the complete screen."""

from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE.parent / "layout.py"))
LAB = RIG["LAB"]
REGION = LAB["discs"]["region"]["region"]
GRID = LAB["discs"]["region"]["grid"]
CENTRE = 32590
CHECK = 56


def signature(rows):
    digest = sha256()
    count = 0
    for row in rows:
        digest.update(json.dumps(row, separators=(",", ":")).encode() + b"\n")
        count += 1
    return {"radius": CHECK, "registers": count, "sha256": digest.hexdigest()}


def actual():
    acq = run_path(str(HERE / "acquire.py"))
    a, index = acq["opening"](False)
    def name(u):
        return -1 if u < 0 or u == a.sink else int(2 * a.names[u // 2] + u % 2)

    for h in sorted(REGION(CENTRE, CHECK)):
        for lane in (0, 1):
            u = 2 * index[h] + lane
            yield [name(u), bool(a.active[u]), [name(k) for k in a.near[u]],
                   [name(k) for k in a.priority[u]], int(a.stock[u]),
                   int(a.hand[u]), int(a.mask[u])]


def expected():
    distances = REGION(CENTRE, CHECK)
    xy = {CENTRE: (0, 0)}
    offsets = {CENTRE: 0}
    assert not GRID["protected"](202).intersection(distances)
    for h, d in sorted(distances.items(), key=lambda item: item[1]):
        if d >= 44:
            continue
        for door in range(3):
            peer, back = GRID["door"](202, 2 * h, door)
            v = peer // 2
            side = (offsets[h] + door) % 3
            point = LAB["add"](xy[h], LAB["STEPS"][side], 1 - 2 * (d % 2))
            assert xy.setdefault(v, point) == point
            assert offsets.setdefault(v, (side - back) % 3) == (side - back) % 3
    for h, distance in sorted(distances.items()):
        for lane in (0, 1):
            u = 2 * h + lane
            active = not GRID["drains"](202, u)
            near = []
            for side in range(3):
                v, back = GRID["door"](202, u, side)
                assert GRID["door"](202, v, back) == (u, side)
                near.append(v if active and not GRID["drains"](202, v) else -1)
            payers = sorted(v for v in near if v >= 0)
            priority = payers + [-1] * (3 - len(payers))
            stock, hand = int(active), 0
            if active and distance <= 44 and lane == distance % 2:
                first, extra = RIG["TABLE"][lane][xy[h][1] % 4]
                hand = (first - offsets[h]) % 3
                if not lane:
                    stock += extra
            yield [u, active, near, priority, stock, hand, 0]


def main():
    path = HERE / "geometry.json"
    witness = signature(expected())
    if sys.argv[1:] == ["--native"]:
        assert signature(actual()) == witness
    if sys.argv[1:] == ["--record"]:
        assert signature(actual()) == witness and not path.exists()
        path.write_text(json.dumps(witness,indent=2) + "\n")
    assert json.loads(path.read_text()) == witness
    print(witness)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"], ["--native"])
    main()
