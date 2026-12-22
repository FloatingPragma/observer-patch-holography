from pathlib import Path
import sys
from ..passage import settle
from ..one_write import mirror

HERE = Path(__file__).parent
KEY = "L2-1652001"
BOOK = ([(2, 1652001)], HERE / "PLAN.md")

if __name__ == "__main__":
    mode, repo, root = sys.argv[1:]
    root = Path(root)
    if mode == "ordinary":
        settle.generate(Path(repo), root, BOOK)
    elif mode in ("alt", "next"):
        import json

        path = HERE / ("choice.json" if mode == "alt" else "choice_next.json")
        chosen = json.loads(path.read_bytes())["selected"]
        if not chosen:
            raise ValueError("no alternative")
        mirror.s.repeat.generate(
            Path(repo),
            root,
            {KEY + "-" + mode: (1652001, chosen["swaps"])},
            dict(**settle.pin(BOOK), choice=settle.digest(path)),
            task=mirror.one,
        )
    else:
        raise ValueError(mode)
    pin = HERE / (mode + ".json")
    raw = (root / "manifest.json").read_bytes()
    if pin.exists():
        if pin.read_bytes() != raw:
            raise ValueError("archive differs from original")
    else:
        pin.write_bytes(raw)
