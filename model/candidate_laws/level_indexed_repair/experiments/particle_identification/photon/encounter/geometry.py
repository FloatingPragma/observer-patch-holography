"""Select disjoint marked circuits and two approaches to a physically working junction."""

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from patch_addresses import M, address as address, links

FACE = [11, 24, 43, 64, 41, 22]


def face_for_exit(source, exit_site):
    r = links(source)
    if not r:
        return None
    direction = (r.index(exit_site) - 1) % 3
    result = [source, r[direction]]
    while len(result) < 7:
        p, u = result[-2:]
        row = links(u)
        if not row:
            return None
        result.append(row[(row.index(p) + 1) % 3])
    if result[-1] == source and len(set(result[:-1])) == 6:
        return result[:-1]
    return None


def select():
    assert all(links(u) for u in FACE)
    assert face_for_exit(11, 2) == FACE

    def walk(path):
        if len(path) == 8:
            junction = path[-1]
            for b in links(junction):
                if b in path or b in FACE:
                    continue
                newface = face_for_exit(b, junction)
                if not newface or set(newface).intersection(path + FACE):
                    continue
                virgin = next(u for u in links(junction) if u not in (b, path[-2]))
                if virgin in path + FACE + newface or not links(virgin):
                    continue
                if set(path + FACE + newface + [virgin]).intersection(
                    map(int, M.sources)
                ):
                    continue
                return path, newface, junction, virgin
            return None
        for v in links(path[-1]):
            if v in path or v in FACE or not links(v):
                continue
            result = walk([*path, v])
            if result:
                return result
        return None

    return walk([11, 2])


if __name__ == "__main__":
    print(select())
