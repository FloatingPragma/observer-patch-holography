"""Hold back balancing grants through 75's next intake and read its first reply."""
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
R = run_path(str(HERE / "read.py"))


def capture():
    original = R["data"]()
    result = {}
    for ids, rev, name, src in A["BASE"]["peer_sources"](75):
        if name not in original:
            continue
        recorded = {}
        for k, e in product((25, 26), (0, 1)):
            cut = A["prepare"](src, ids, rev, e, k)
            panel = original[name][f"{k}/{e}"]
            cases = {}
            for s, m, z in product(range(3), range(3), range(2)):
                key = f"{s}/{m}/{z}"
                old = panel["arms"][key]
                bank = A["reserve"](cut, A["BUDGET"])
                A["step"](bank, {48: s, 75: m, 81: z, 54: 1}, limit=7, reverse=rev)
                extra = {}
                for label, text in old["words"].items():
                    u = ids[int(label)]
                    word = bank.words(u)[A["index"](cut, u):].tobytes().hex()
                    assert word.startswith(text)
                    extra[label] = word[len(text):]
                replies = {}
                for site in (16, 75):
                    prior = old["journals"][str(site)]
                    start = A["index"](cut, ids[site])+1
                    events = list(bank.journal(ids[site]))
                    assert sha256(A["dump"](events[:start])).hexdigest() == prior["prefix"]
                    end = start+len(prior["events"])
                    assert A["dump"](events[start:end]) == A["dump"](prior["events"])
                    replies[str(site)] = events[end:]
                cases[key] = dict(extra=extra, replies=replies)
            recorded[f"{k}/{e}"] = cases
            print(name, rev, k, e, flush=True)
        assert result.setdefault(name, recorded) == recorded
    assert set(result) == set(original)
    return A["dump"](result)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    raw = capture()
    path = HERE / "echo.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
