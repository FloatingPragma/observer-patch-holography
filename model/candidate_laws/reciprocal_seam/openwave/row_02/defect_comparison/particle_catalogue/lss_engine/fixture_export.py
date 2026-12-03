"""Convert measured finite-screen patches into portable native-CLI fixtures."""
import argparse
from hashlib import sha256
import json
from pathlib import Path


def export(source, destination):
    payload = source.read_bytes()
    boards = json.loads(payload)["boards"]
    if set(boards) != {"l13", "l202"}:
        raise ValueError("Expected the two registered boards")
    destination.mkdir(parents=True, exist_ok=True)
    for board, patch in boards.items():
        stations = [node["offset"] for node in patch["nodes"]]
        index = {offset:i for i,offset in enumerate(stations)}
        if len(index) != len(stations):
            raise ValueError("Duplicate native station offset")
        lines = [f"board {board}", "digest "+sha256(payload).hexdigest(),
                 f"center {index[patch['center']]}", "nodes "+" ".join(map(str,stations))]
        lines.extend(f"edge {index[a]} {index[b]}" for a,b in patch["edges"])
        lines.append("path "+" ".join(str(index[n]) for n in patch["path"]))
        (destination / (board+".patch")).write_text("\n".join(lines)+"\n")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("destination",type=Path,nargs="?",default=Path(__file__).resolve().parent/"fixtures")
    args=p.parse_args()
    export(args.source,args.destination)
