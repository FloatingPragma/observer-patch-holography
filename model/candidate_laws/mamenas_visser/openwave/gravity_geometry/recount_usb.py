import json
import subprocess
import tempfile
from pathlib import Path
from common import HERE, USB, result

archive = json.loads((HERE / "archive-records.json").read_text())
rows = []
with tempfile.TemporaryDirectory() as tmp:
    exe = Path(tmp) / "recount"
    subprocess.run(
        ["c++", "-std=c++17", "-O3", str(HERE / "recount.cpp"), "-o", str(exe)],
        check=True,
    )
    for screen in archive["screens"]:
        level, cut = screen["level"], screen["cut"]
        name, offset = ("internal", 9) if cut == 1 else ("internal2", 7)
        data = subprocess.check_output(
            [str(exe), str(USB / f"L{level}.{name}"), str(offset)], text=True
        )
        cells, n00, n01, n10, n11 = map(int, data.split())
        table = [[n00, n01], [n10, n11]]
        assert cells == screen["cells"] and table == screen["counts"]
        rows.append(dict(level=level, cut=cut, cells=cells, counts=table))
        print("Counted", level, cut, cells, flush=True)
result("complete-usb-recount", rows)
