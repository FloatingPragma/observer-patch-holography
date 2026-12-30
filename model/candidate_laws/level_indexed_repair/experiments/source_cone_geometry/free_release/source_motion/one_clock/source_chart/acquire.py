"""Run the enrolled paid surveys and retain the new buyers beside the archived columns."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
MOUNT = run_path(str(HERE.parent / "acquire.py"))


def acquire(held):
    reference = MOUNT["load"](
        HERE.parent / ("held.json.gz" if held else "books.json.gz")
    )
    doses = [192] if held else [48, 96]
    result = {}
    for width, original in reference.items():
        observed = json.loads(
            json.dumps(MOUNT["capture"](int(width), doses, add_source_neighbours=True))
        )
        panel = result[width] = {"roster": {}, "trials": {}}
        for home, entry in observed["roster"].items():
            if home in original["roster"]:
                assert entry == original["roster"][home]
            else:
                panel["roster"][home] = entry
        for name, trial in observed["trials"].items():
            rows = panel["trials"][name] = {}
            before = original["trials"][name]
            assert trial.keys() == before.keys()
            assert all(trial[k] == before[k] for k in trial if k != "continuation")
            for key, shot in trial["continuation"].items():
                old = before["continuation"][key]
                assert all(shot[k] == old[k] for k in shot if k != "survey")
                survey = shot["survey"]
                base = old["survey"]
                assert survey["zero"] == base["zero"] and survey["pad"] == base["pad"]
                members = shot["members"]
                others = [
                    n
                    for n in observed["roster"][str(members[0])]["doors"]
                    if n not in members
                ]
                extra = rows[key] = {
                    "neighbours": others,
                    "local": {
                        h: values
                        for h, values in survey["local"].items()
                        if h not in base["local"]
                    },
                    "columns": {},
                }
                assert all(survey["local"][h] == v for h, v in base["local"].items())
                for dose, group in survey["columns"].items():
                    assert all(group[h] == v for h, v in base["columns"][dose].items())
                    extra["columns"][dose] = {str(h): group[str(h)] for h in others}
    return result


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--held"}:
        raise SystemExit(
            "Enable assertions. Use --held for the reserved 192-grant purchase."
        )
    held = "--held" in sys.argv
    data = json.dumps(acquire(held), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / ("held.json.gz" if held else "books.json.gz")
    if "--record" in sys.argv:
        with target.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(target.read_bytes()) == data
    print(
        "Source-neighbour purchases and original signed experiments verified.",
        target.name,
    )
