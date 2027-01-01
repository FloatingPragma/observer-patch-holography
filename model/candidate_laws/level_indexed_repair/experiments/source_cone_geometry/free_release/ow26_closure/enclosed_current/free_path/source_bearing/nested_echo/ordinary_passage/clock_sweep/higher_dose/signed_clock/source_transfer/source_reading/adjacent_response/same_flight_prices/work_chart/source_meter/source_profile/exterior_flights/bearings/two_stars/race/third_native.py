"""Check two replacement reference trains with ordinary books and one passive pair."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
R = run_path(str(HERE / "read.py"))


def capture():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == R["DIGEST"]
    panel = json.loads(raw)
    stored = A["S"]["P"]["load"](A["D"]["OLD"] / "books.json.gz")["pairs"]
    results = {False: {}, True: {}}
    for ordinary, twin in zip(
        A["S"]["sources"](), A["peer_openings"](18, 7), strict=True
    ):
        mesh, rev, label, source, _ = ordinary
        idx, reverse, name, bank = twin
        assert (rev, label) == (reverse, name)
        copies = [(np.arange(mesh.sink + 1), source), (idx, bank)]
        A["compare"](copies)
        trained = A["fork"](copies, [7, 20] * 20)
        for i, shot in enumerate(stored[label]["train"]["shots"][:40]):
            assert A["release"](trained, (7, 20)[i % 2], rev) == shot["books"]
        A["compare"](trained)
        rows = {}
        for donor in (33, 52):
            prior = panel[label][f"21-{donor}-1"]
            base = A["fork"](trained, [donor, 7])
            for u, word in zip((donor, 7), prior["words"][:2], strict=True):
                assert A["release"](base, u, rev) == word
            A["compare"](base)
            b = base[0][1]
            cuts = {}
            for k, events in prior["journals"].items():
                u = int(k)
                cuts[u] = len(events) - len(bytes.fromhex(prior["words"][2].get(k, "")))
                assert json.loads(json.dumps(list(b.journal(u)))) == events[: cuts[u]]
            for ref in (7, 33):
                runs = A["fork"](base, [ref, ref])
                words = [A["release"](runs, ref, rev) for _ in range(2)]
                A["compare"](runs)
                final, passive = [run for _, run in runs]
                assert not final.remaining
                extra = {
                    str(u): list(final.journal(u))[cuts[u] :]
                    for u in sorted({7, 18, ref})
                }
                marks = {
                    str(u): passive.front[
                        i, int(trained[0][1].credit[u]) : int(final.credit[u])
                    ].tolist()
                    for i, u in enumerate((18, 7))
                }
                rows[f"{donor}/{ref}"] = dict(words=words, extra=extra, marks=marks)
                print(label, rev, donor, ref, marks, flush=True)
        results[rev][label] = rows
    assert results[False] == results[True]
    return json.dumps(results[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the extension once.")
    raw = capture()
    path = HERE / "third.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
