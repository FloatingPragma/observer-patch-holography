"""Survey the reversal chord before release and after its return to the same clock."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
FLIGHT = run_path(str(HERE / "acquire.py"))
RULER = run_path(str(HERE.parent / "incoming/common_ruler/acquire.py"))


def capture():
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    surveys = {}
    for lane in (0, 1):
        for length in (2, 3):
            for mode in ("hit", "local"):
                key = f"{lane}/{length}/{mode}/long/0"
                shot = archive[key]
                before, after, pos = FLIGHT["shoot"](
                    lane, length, mode, "long", survey_cuts=True
                )
                assert all(
                    after.words(pos[int(u)]).tobytes().hex() == words
                    for u, words in shot["pages"].items()
                )
                interior = set(shot["path"] + [shot["driver"]])
                near = {u: FLIGHT["whole"].chart(u) for u in interior}
                watched = interior | {v for row in near.values() for v in row}
                ends = [*shot["path"][:2], shot["path"][-1], shot["driver"]]
                for stage, bank in (("open", before), ("return", after)):
                    surveys[f"{key}/{stage}"] = dict(
                        near=near,
                        priority={u: FLIGHT["whole"].priorities(u) for u in watched},
                        stock={u: int(bank.stock[pos[u]]) for u in watched},
                        hand={u: int(bank.hand[pos[u]]) for u in interior},
                        ends=ends,
                        dose=384,
                        commissioning=RULER["commission"](bank, interior, watched, pos),
                        rows={
                            str(u): RULER["survey"](
                                bank, interior, watched, pos, u, 384
                            )
                            for u in (None, *ends)
                        },
                    )
    return surveys


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "ruler.json.gz"
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as fp:
            fp.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == data
    print("Replayed the 16 ruler panels.")
