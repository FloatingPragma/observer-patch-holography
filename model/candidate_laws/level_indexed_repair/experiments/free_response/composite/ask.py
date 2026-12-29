"""One grant per question, using the native continuation after each clearance."""

import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
lab = runpy.run_path(str(HERE / "collect.py"))
whole = lab["whole"]


def trial(mesh, ids, names, group, cases, reverse):
    w, u, v, z, x, a, b, c, n, y = group
    k, = set(whole.chart(x)) - {u, y}
    ell, = set(whole.chart(c)) - {u, b}
    questions = [ids[k], ids[ell]] * 16
    cold = lab["opening"](mesh, ids, group, "pair")
    results = []
    for case in cases:
        grants = [ids[j] for j in case["grants"]]
        bank = whole.reserve(cold, grants + questions)
        versions = bank.credit + bank.debit
        reports = []
        for batch in [grants] + [[i] for i in questions]:
            whole.advance_reserved(bank, batch, reverse=reverse)
            assert bank.settled
            end = bank.credit + bank.debit
            words = {}
            for i in map(int, np.flatnonzero(end != versions)):
                site = names[i]
                local = bank.words(i)[int(versions[i]):]
                for mark in local:
                    if mark < 3:
                        dest = whole.chart(site)[mark]
                        actual = mesh.sink if whole.drain(dest // 2) else ids[dest]
                        assert mesh.near[i, mark] == actual
                words[str(site)] = local.tobytes().hex()
            reports.append(words)
            versions = end
        assert reports.pop(0) == case["books"]
        results.append(reports)
    return results


def run(width):
    data = json.loads(gzip.decompress((HERE / "sources.json.gz").read_bytes()))
    result = {}
    for p in (0, 1):
        mesh, ids, _ = lab["assemble"](width, p, False)
        names = {i: j for j, i in ids.items()}
        for idx, group in enumerate(data["guides"]):
            key = f"{idx}/{p}"
            result[key] = trial(mesh, ids, names, group, data["cases"][key], bool(p))
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    data = run(8)
    assert data == run(11)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "answers.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(len(data), "guide and ordering comparisons reproduced")
