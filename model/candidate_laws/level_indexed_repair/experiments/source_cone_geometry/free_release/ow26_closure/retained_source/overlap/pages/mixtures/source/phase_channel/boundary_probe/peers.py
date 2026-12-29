"""Read two passive observers after the externally opened, sixteen-grant survey.

Neither decoder reads marks, outbound words, launch boundaries, silence, or Z.
The reports are matched offline to the same trial. The archive contains no
subsequent physical exchange of these two reports or cost for their delivery.
"""

from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def ports(word):
    return bytes(op % 8 - 3 for op in bytes.fromhex(word) if op % 8 >= 3)


def survey(frame_list):
    words = {}
    for frame in frame_list:
        for home, word in frame.items():
            words.setdefault(home, bytearray()).extend(ports(word))
    return {h: bytes(word) for h, word in words.items()}


def target_date(trials, z):
    pilots = {
        k[-2:]: ports(s["words"][z])
        for k, s in trials["00/00"].items()
        if k.startswith("pilot")
    }

    def decode(trial):
        word = ports(trial["ordinary"]["words"][z])
        for n in range(1, len(word) + 1):
            possible = [d for d, p in pilots.items() if p.startswith(word[:n])]
            if len(possible) == 1:
                return possible[0]
        raise ValueError("Z did not receive a distinguishing positive prefix")

    return {key: decode(trial) for key, trial in trials.items()}


def compatible(pilots, sites, positive=True):
    """Can a different class still match even the available incoming prefixes?"""
    for key, word in pilots.items():
        for other, alt in pilots.items():
            if key.count("1") == other.count("1"):
                continue
            if all(
                alt.get(h, b"").startswith(word.get(h, b""))
                if positive
                else alt.get(h, b"") == word.get(h, b"")
                for h in sites
            ):
                return True
    return False


def main():
    books = load(HERE / "books.json.gz")
    dates = load(HERE.parent / "dates.json.gz")
    parity = load(HERE.parent / "reports.json.gz")
    selectors = {
        str(m[0])
        for archive in (dates, parity)
        for collar in archive.values()
        for trials in collar["tests"].values()
        for shot in trials.values()
        for m in shot["meters"]
    }
    door_table = {}
    held = []
    for width, collar in books.items():
        runs = collar["runs"]
        (z,) = (h for h in collar["roster"] if h.endswith("364096"))
        w = str(collar["w"])
        passive = set(collar["roster"]) - selectors - {z}
        (left,) = (h for h in passive if h.endswith("19788060"))
        right = "1"
        assert right in passive and w in passive
        pilots = {
            key[-2:]: survey(s["frames"])
            for key, s in runs["00/00"].items()
            if key.startswith("dates/pilot")
        }
        assert len(pilots) == 9
        assert all(set(words) <= set(collar["roster"]) for words in pilots.values())
        for digits, words in pilots.items():
            right_ports, left_ports = words[right], words[left]
            count = 2 ** digits.count("1")
            assert (
                door_table.setdefault((right_ports[1], left_ports[1]), count) == count
            )
            assert (left_ports[1] == 1, 0 in right_ports[:3]) == tuple(
                d == "1" for d in digits
            )
            assert len(right_ports) >= 3

        assert all(compatible(pilots, [h]) for h in passive)
        exact = sum(compatible(pilots, [h], positive=False) for h in passive)
        assert (len(passive), exact) == ((108, 105) if width == "3" else (150, 150))
        if width == "5":
            assert all(
                compatible(pilots, [w, h], positive=False) for h in passive - {w}
            )
        else:
            # Positive, fixed W/1 reading for the narrow collar.
            w_lookup = {}
            for digits, words in pilots.items():
                assert len(words[w]) >= 6 and len(words[right]) >= 3
                code = words[w][:6], words[right][:3]
                assert w_lookup.setdefault(
                    code, 2 ** digits.count("1")
                ) == 2 ** digits.count("1")

        expected = target_date(dates[width]["tests"], z)
        for key, modes in runs.items():
            for mode in ("dates/ordinary", "parity/ordinary", "parity/reversed"):
                frames = modes[mode]["frames"]
                assert len(frames) == 16
                words = survey(frames)
                if width == "3" and mode == "dates/ordinary":
                    code = words[w][:6], words[right][:3]
                    assert w_lookup[code] == 2 ** expected[key].count("1")
                held.append((width, mode, expected[key], words[right], words[left]))

        # Survey launch counts are apparatus costs, withheld from both decoders.
        reached = []
        for modes in runs.values():
            frames = modes["dates/ordinary"]["frames"]
            for n in range(1, len(frames) + 1):
                words = survey(frames[:n])
                if len(words.get(left, b"")) >= 2 and len(words.get(right, b"")) >= 3:
                    reached.append(n)
                    break
        assert len(reached) == 16
        assert (min(reached), max(reached)) == ((1, 15) if width == "3" else (2, 14))
        print(
            f"Collar {width}: 0/{len(passive)} single readers; {exact} exact collisions. "
            f"The two binary reports are available after {min(reached)}–{max(reached)} grants."
        )

    assert len(door_table) == 9
    verdict = Counter()
    for width, mode, digits, right_ports, left_ports in held:
        assert len(right_ports) >= 3 and len(left_ports) >= 2
        left_mid, right_mid = (d == "1" for d in digits)
        assert (left_ports[1] == 1) == (left_mid ^ (mode == "parity/reversed"))
        assert (0 in right_ports[:3]) == right_mid
        count = 2 ** (int(left_ports[1] == 1) + int(0 in right_ports[:3]))
        if mode == "dates/ordinary":
            assert (
                door_table[right_ports[1], left_ports[1]]
                == count
                == 2 ** digits.count("1")
            )
        verdict[width, mode, count == 2 ** digits.count("1")] += 1
    assert all(
        verdict[w, m, m != "parity/reversed"] == 16
        for w in books
        for m in ("dates/ordinary", "parity/ordinary", "parity/reversed")
    )
    print(
        "Second-door count lookup, rows at 1, columns at …19788060 (door order 0,1,2):",
        [[door_table[i, j] for j in range(3)] for i in range(3)],
    )
    print(
        "Two local bits recover log2(date completions) on all 32 date trials. "
        "Reversing the parity selector flips just the left bit on 32/32."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
