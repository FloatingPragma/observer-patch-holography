"""Read complete registered journals for every equality in both certificates."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
ROT = HERE.parent
A = run_path(str(ROT.parent / "acquire.py"))
READERS = (21, 65, 3)


def certificates():
    jobs = {}
    for filename in ["small5.json", "proof.json"]:
        data = json.loads((HERE / filename).read_text())
        for h, size, pos, a, b, k in data["coeff"]:
            for donors in [a, b]:
                key = h, tuple(donors)
                jobs[key] = max(jobs.get(key, 0), size)
    return jobs


def run():
    jobs = certificates()
    stored = {}
    for h in READERS:
        for ordinary, twin in zip(
            A["S"]["sources"](), A["peer_openings"](8, h), strict=True
        ):
            mesh, rev, label, bank, _ = ordinary
            if label != "3,3,0,0,0":
                continue
            idx, r, name, peer = twin
            assert (rev, label) == (r, name)
            copies = [(np.arange(mesh.sink + 1), bank), (idx, peer)]
            A["compare"](copies)
            for (v, grants), size in jobs.items():
                if v != h:
                    continue
                targets = copies
                start = int(bank.credit[h])
                target = start + size
                for donor in grants:
                    targets = A["fork"](targets, [donor])
                    A["release"](targets, donor, rev)
                    A["compare"](targets)
                journal = []
                for entry in targets[1][1].journal(h):
                    journal.append(entry)
                    if entry["clock"]["credit"] == target:
                        break
                assert journal[-1]["clock"]["credit"] == target
                key = ",".join(map(str, (h, *grants)))
                assert stored.setdefault(key, journal) == journal
    return json.dumps(stored, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = run()
    assert decompress((HERE / "full.json.gz").read_bytes()) == raw
    print(len(json.loads(raw)), sha256(raw).hexdigest())
