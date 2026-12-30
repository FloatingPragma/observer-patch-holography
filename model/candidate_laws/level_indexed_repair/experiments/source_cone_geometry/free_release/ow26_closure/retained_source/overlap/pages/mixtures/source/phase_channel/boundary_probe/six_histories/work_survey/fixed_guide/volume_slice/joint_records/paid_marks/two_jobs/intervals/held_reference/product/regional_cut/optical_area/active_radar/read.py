"""Independent receiver decisions at each local credit cut."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPT = run_path(str(HERE.parent / "read.py"))
load = OPT["load"]


def prefixes(words):
    raw = bytes.fromhex(words)
    return [raw[:i] for i, b in enumerate(raw, 1) if b % 8 >= 3]


def cuts(controls, home):
    series = [prefixes(b[str(home)]) for b in controls]
    return [set(row) for row in zip(*series)]


def first(words, home, libraries):
    return next(
        (
            i
            for i, (p, dark) in enumerate(zip(prefixes(words[str(home)]), libraries), 1)
            if p not in dark
        ),
        None,
    )


def verify(name):
    p = load(HERE / (name + ".json.gz"))
    origin = load(HERE.parent / "held.json.gz")
    vertices = p["vertices"]
    assert (
        vertices == origin["vertices"]
        and p["samples"].keys() == origin["samples"].keys()
    )
    charts = origin["roster"]
    early = late = outward = 0
    details = {}
    for i, a in enumerate(vertices):
        controls = [s["launches"][str(i)]["words"] for s in p["samples"].values()]
        ack = cuts(controls, a)
        for case, s in p["samples"].items():
            ctrl = s["launches"][str(i)]
            OPT["edges"](ctrl["words"], charts)
            for j, b in enumerate(vertices):
                if i == j:
                    continue
                dark = cuts([v["zero"] for v in origin["samples"].values()], b)[
                    : p["limit"]
                ]
                read = first(ctrl["words"], b, dark)
                for dwell in (0, 3):
                    shot = s["trials"][f"{i}/{j}/{dwell}"]
                    book = shot["words"]
                    OPT["edges"](book, charts)
                    assert shot["cue"] == ctrl["cue"] and shot["seen"] == read
                    assert first(book, b, dark) == read
                    hit = first(book, a, ack)
                    if read is None:
                        assert (
                            shot["response"] is None
                            and book == ctrl["words"]
                            and hit is None
                        )
                    else:
                        assert read + dwell <= shot["response"] <= read + dwell + 2
                        outward += 1
                    if hit is not None:
                        assert hit > shot["cue"] and read is not None
                        early += hit <= p["limit"]
                        late += hit > p["limit"]
                        details[case, i, j, dwell] = hit
    expected = {"books": (48, 0, 48), "held": (52, 0, 52)}
    assert (outward, early, late) == expected[name]
    print(
        name,
        "recognized requests",
        outward,
        "early replies",
        early,
        "later replies",
        late,
    )
    return details


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for filename in ("books", "held"):
        verify(filename)
