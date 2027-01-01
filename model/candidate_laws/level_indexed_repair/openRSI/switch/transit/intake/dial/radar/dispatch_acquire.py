"""Register both directions for withheld dispatch and arrival comparisons at 170."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SET = run_path(str(HERE.parent / "returns/peer/acquire.py"))
BUYERS = SET["BUYERS"]
FIXED = (14, 29, 31, 50)
OTHER = sorted(set(BUYERS) - set(FIXED))
BASE = ((46, 14, 1), *((None, u, 1) for u in FIXED))


def acquire():
    menu = {f"add-{u}": BASE + ((None, u, 1),) for u in BUYERS}
    menu.update(
        {f"move-{u}-{v}": BASE + ((u, v, 1),) for u, v in permutations(OTHER, 2)}
    )
    rows = {}
    for name in "ABC":
        arm = SET["SOURCE"][name]
        for turn in (None, 131, 170, 135, 215):
            grants = menu if turn is None else {f"reverse-{turn}": BASE}
            take(rows, name, arm, grants, turn, ((170, 131), (170, 135)))
        print(name, len(rows), flush=True)
    return rows


def take(rows, name, arm, grants, turn, pairs):
    for readers in pairs:
        for reverse in (False, True):
            batch = SET["NATIVE"]["record"](
                reverse,
                False,
                readers=readers,
                arms=(arm,),
                transfers=grants,
                turn=() if turn is None else (turn,),
            )[arm]
            assert batch.keys() == grants.keys()
            for suffix, entry in batch.items():
                marks = entry.pop("front")
                key = name + "/" + suffix
                item = rows.setdefault(key, dict(panel=entry, marks={}))
                assert item["panel"] == entry
                label = str(readers[1] if readers[0] == 170 else readers[0])
                assert item["marks"].setdefault(label, marks) == marks


def controls():
    selected = {
        "A": ("move-0-12", "move-46-27", "move-46-5"),
        "B": (
            "add-14",
            "move-0-25",
            "move-12-27",
            "move-27-71",
            "move-44-27",
            "move-44-46",
            "move-46-0",
            "move-46-25",
        ),
    }
    selected["C"] = selected["A"]
    for row in SET["NATIVE"]["SOURCE"].values():
        for u in ("77", "106"):
            assert row["collar"]["grants"].setdefault(u, 0) == 0
    rows = {}
    for name in "ABC":
        arm = SET["SOURCE"][name]
        original = {"base": BASE}
        for tag in selected[name]:
            mode, *values = tag.split("-")
            p, q = [None, int(values[0])] if mode == "add" else map(int, values)
            original[tag] = BASE + ((p, q, 1),)
        cross = {
            f"cross-{u}-{v}": BASE + ((u, v, 1),)
            for u, v in permutations(BUYERS, 2)
            if (u in FIXED) != (v in FIXED)
        }
        panel = {**cross, **original}
        for u in (77, 106):
            panel.update(
                {f"load{u}-{k}": t + ((None, u, 1),) for k, t in original.items()}
            )
        for turn in (None, 77, 106):
            grants = (
                panel
                if turn is None
                else {f"turn{turn}-{k}": t for k, t in original.items()}
            )
            take(rows, name, arm, grants, turn, ((170, 131), (106, 131), (170, 77)))
        print(name, len(rows), flush=True)
    assert len(rows) == 277
    return rows


def longer(last=False):
    plans = {
        f"long{n}-{v}": (
            (46, 14, 1),
            *((None, u, n) for u in BUYERS if n),
            (None, v, 1),
        )
        for n in ((6, 7, 8) if last else (0, 2, 5, 7))
        for v in (OTHER if last else FIXED)
    }
    rows = {}
    for name in "ABC":
        take(
            rows,
            name,
            SET["SOURCE"][name],
            plans,
            None,
            ((170, 131), (106, 131), (170, 77)),
        )
    return rows


def pairs():
    plans = {
        f"paired{n}-{v}-{w}": (
            (46, 14, 1),
            *((None, u, n) for u in BUYERS),
            (None, v, 1),
            (None, w, 1),
        )
        for n in (6, 7, 8)
        for v, w in (
            (50, 71),
            (44, 71),
            (44, 50),
            (0, 5),
            (12, 14),
            (25, 27),
            (29, 31),
            (46, 71),
        )
    }
    rows = {}
    for name in "ABC":
        take(
            rows,
            name,
            SET["SOURCE"][name],
            plans,
            None,
            ((170, 131), (50, 131), (170, 71)),
        )
    return rows


def save(name, rows):
    data = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / f"{name}.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(compress(data, mtime=0))
    assert decompress(path.read_bytes()) == data
    print(len(data), sha256(data).hexdigest(), flush=True)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record only creates missing archives.")
    save("dispatch", acquire())
    save("watches", controls())
    save("longer", longer())
    save("final", longer(True))
    save("paired", pairs())
