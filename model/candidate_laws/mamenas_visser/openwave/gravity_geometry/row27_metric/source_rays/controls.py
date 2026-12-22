"""Check that two actual changed apparatuses defeat the ordinary scientific inference."""

import io
import json
from pathlib import Path
import sys
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import check  # noqa: E402


def rejected(fn, expected):
    try:
        fn()
    except ValueError as e:
        if expected in str(e):
            return
        raise
    raise ValueError("A physically relabeled control passed: " + expected)


def run():
    with ZipFile(HERE / "geometry.zip") as geom, ZipFile(HERE / "records.zip") as raw:
        source = json.loads(geom.read("geometry.json"))
        data, _, _ = check.load_counts(raw, source)
        # The physical open-coupling run reaches the outside station. Relabel it
        # as native material on the same graph and the cut test must reject it.
        for ch in range(2):
            for side in range(2):
                for rel in range(2):
                    data[ch, 0, side, 2, rel] = data[ch, 1, side, 2, rel]
        rejected(lambda: check.summarize(data), "material isolation")
        # Give the advanced-clock groups a real ordinary-clock run, including
        # its consistent actual stop times. The Ramsey readout must detect it.
        swap = io.BytesIO()
        with ZipFile(swap, "w") as out:
            for name in raw.namelist():
                if name == "source.json":
                    out.writestr(name, raw.read(name))
                    continue
                ch, change, side, src, rel = map(int, name.split("-"))
                buf = (
                    raw.read(f"{ch}-0-{side}-{src}-{rel}")[: 512 * 17]
                    if change == 2
                    else raw.read(name)
                )
                out.writestr(name, buf)
        with ZipFile(swap) as altered:
            rejected(
                lambda: check.load_counts(altered, source),
                "clock phase contradicts stops",
            )
    print(
        "The actual opened gateway and the falsely advanced ordinary clock both defeat their respective scientific claims."
    )


if __name__ == "__main__":
    run()
