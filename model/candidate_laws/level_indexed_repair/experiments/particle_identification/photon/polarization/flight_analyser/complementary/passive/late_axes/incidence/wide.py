"""Reacquire all Level 202 optical and work readings with the omitted neighbour restored."""
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
CHECK = runpy.run_path(str(HERE / "levels.py"))


def main():
    parent = HERE.parent
    layout = json.loads((HERE.parents[2] / "layouts.json").read_bytes())["202/22"]
    expected = CHECK["complete_chart"](CHECK["read"](parent / "books.json.gz"))
    original = runpy.run_path(str(parent / "acquire.py"))["record"](202, layout, width=14)
    assert original == expected
    changed = runpy.run_path(str(HERE / "acquire.py"))["campaign"](202, layout, original, width=14)
    assert changed == CHECK["complete_chart"](CHECK["read"](HERE / "books.json.gz"))
    priced = runpy.run_path(str(parent / "absorption/acquire.py"))["campaign"](
        202, layout, original, width=14)
    assert priced == CHECK["read"](parent / "absorption/jobs.json.gz")
    print("All wider optical books agree after the 32676938 receipt correction; "
          "every recorded downstream work assay agrees byte for byte.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
