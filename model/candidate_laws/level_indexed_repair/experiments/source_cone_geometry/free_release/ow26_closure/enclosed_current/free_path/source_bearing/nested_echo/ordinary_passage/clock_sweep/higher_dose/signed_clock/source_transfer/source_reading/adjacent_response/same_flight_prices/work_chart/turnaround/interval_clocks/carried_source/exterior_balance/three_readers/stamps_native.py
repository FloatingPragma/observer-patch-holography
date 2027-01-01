"""Retain incoming stamps as the three readers see them, verifying the entire archive."""
from gzip import compress, decompress
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
NATIVE = run_path(str(HERE.parent/"acquire.py"))
READERS = (14,31,46)


def collect():
    data, past = {}, {}
    def observe(bank, label, arm, owner, reverse):
        homes = (0, int(bank.a.bea), *READERS)
        assert len(set(homes)) == len(homes)
        def record(u):
            return [int(bank.credit[u]), *map(int, bank.known[u])]
        def count():
            return {str(u): record(u) for u in homes}
        launch = count()
        # Retain the opening words too. Reconstruct the reporters' old marks
        # independently of any live counters, including relays by third parties.
        snapshot = {
            str(int(u)): [bank.near[u].tolist(), bank.priority[u].tolist(),
                          bank.words(u).tobytes().hex()]
            for u in NATIVE["np"].flatnonzero(bank.credit + bank.debit)
        }
        tag = f"{label}/{arm}"
        assert past.setdefault(tag, snapshot) == snapshot
        rows = {str(u): [] for u in READERS}
        payer = owner
        while not bank.settled:
            k = int(bank.debit[payer])
            before = record(payer)
            dest = int(bank.near[payer, bank.hand[payer]])
            bank.advance(limit=1, reverse=reverse)
            if bank.debit[payer] == k:
                continue
            assert bank.debit[payer] == k+1 and dest != bank.a.sink
            if dest in READERS:
                rows[str(dest)].append([payer, before, record(dest)])
            payer = dest
        item = dict(second=homes[1], launch=launch, receipts=rows)
        key = f"{label}/{arm}/{owner}"
        if reverse:
            assert data[key] == item
        else:
            data[key] = item
    archive = NATIVE["collect"](observe)
    assert archive == json.loads(decompress((HERE.parent/"books.json.gz").read_bytes()))
    assert len(data) == 20
    assert len(past) == 10
    return (json.dumps(data, indent=1, sort_keys=True)+"\n",
            json.dumps(past, sort_keys=True, separators=(",", ":")).encode())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--record-past"]):
        raise SystemExit("Enable assertions. --record writes new evidence once.")
    output, old = collect()
    path = HERE/"stamps.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as f:
            f.write(output)
    assert output == path.read_text()
    history = HERE/"past.json.gz"
    if sys.argv[1:] == ["--record-past"]:
        with history.open("xb") as f:
            f.write(compress(old, mtime=0))
    assert decompress(history.read_bytes()) == old
    print("Twenty probe histories match every purchase and payment on both service orders.")
