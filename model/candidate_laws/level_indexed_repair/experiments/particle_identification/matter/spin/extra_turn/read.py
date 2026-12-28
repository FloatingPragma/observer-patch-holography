"""Reconstruct the two fiducial trajectories using endpoint tickets on their own clocks."""

from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def transfers(words, roster):
    sent, received = Counter(), Counter()
    for u, data in words.items():
        doors, donors = roster[u]
        for word in bytes.fromhex(data):
            tag, op = divmod(word, 8)
            if op < 3:
                sent[int(u), doors[op], tag] += 1
            else:
                assert 3 <= op < 6
                received[donors[op - 3], int(u), tag] += 1
    assert sent == received
    return sent


def main():
    with gzip.open(HERE / "books.json.gz") as stream:
        data = json.load(stream)
    ring, roster = data["ring"], data["roster"]
    prior = json.loads((HERE.parent / "readings.json").read_text())
    assert ring == prior["hexagon"] and prior["edge"] == [0, 1]
    assert len(ring) == len(set(ring)) == 6 and len(data["cases"]) == 96
    escapes = Counter()
    for sense in (1, -1):
        for start in range(6):
            for gap in (0, 1, 2, 3):
                starts = [start] if gap == 0 else [start, (start + gap) % 6]
                cases = []
                for marked in (0, 1):
                    frames = data["cases"][f"{sense}/{start}/{gap}/{marked}"]
                    result = [transfers(frame, roster) for frame in frames]
                    assert len(result) == 6
                    cases.append([Counter({}) for _ in frames])
                    wrong, external = [], []
                    for k, step in enumerate(result):
                        actual = cases[-1][k]
                        expected = Counter()
                        for i, orig in enumerate(starts):
                            u = 2 * ring[(orig + sense * k) % 6] + k % 2
                            v = 2 * ring[(orig + sense * (k + 1)) % 6] + 1 - k % 2
                            expected[u, v, marked * (1 << i)] += 1
                        for (u, v, tag), n in step.items():
                            actual[u, v] += n
                            if v // 2 not in ring:
                                external.extend([v] * n)
                        if step != expected:
                            wrong.append(k + 1)
                    if gap == 2:
                        assert wrong[0] == 3 and len(external) in (1, 2)
                        if not marked:
                            escapes[len(external)] += 1
                    else:
                        assert not wrong and not external
                        for s in starts:
                            u = 2 * ring[s]
                            arrival = sum(
                                n for (a, v, tag), n in result[-1].items() if v == u
                            )
                            assert arrival == 1
                assert cases[0] == cases[1]
    assert escapes == {1: 6, 2: 6}
    print(
        "Singles and adjacent or opposite pairs complete all six calibrated advances."
    )
    print(
        "Pairs two sectors apart fail at advance three in all 12 orientations; a paid exterior detector witnesses each."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
