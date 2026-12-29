"""Cross three source sites with two separately calibrated receiving mouths."""

from dataclasses import replace
import gzip
import hashlib
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
OPEN = run_path(str(HERE / "opened_x.py"))
LAB, EXP, DRIVE, L, R, B, D, X, N = (
    OPEN[k] for k in ("LAB", "EXP", "DRIVE", "L", "R", "B", "D", "X", "N")
)
T, F = DRIVE["T"], 32676874
WORKERS = (B, D, X)
WATCH = (*WORKERS, T, F, N, L, R)
DETECTORS = {L: (32670739, 32670742), R: (32670725, 32670726)}
DOSES = {"empty": [], "B": [B], "D": [D], "X": [X], "3D": [D] * 3}
nn = LAB["peers"]
for mouth, (listener, closer) in DETECTORS.items():
    assert mouth in nn(listener) and listener in nn(closer)
    assert not set(nn(closer)).intersection(WATCH)


def prices(bank, ids):
    return {u: EXP["assay"](bank, ids, u) for u in WATCH}


def transfer(bank, ids, u):
    receipt = LAB["paid"](bank, ids, u)
    if receipt is None:
        return None
    return [u, nn(u)[receipt[0]], *receipt]


def scan(start, ids, mouth, known=0):
    listener, closer = DETECTORS[mouth]
    source, clock, out = (ids[u] for u in (mouth, closer, listener))
    shots = 7
    bank = LAB["reserve"](start, {source: shots + known, clock: 3 * (shots + 1) + 1})
    before = int(bank.credit[out])
    assert bank.debit[out] == 0 and not bank.mask.any()
    LAB["admit"](bank, [source] * known + [clock], limit=0)
    while LAB["ATTEMPT"](bank, source):
        pass

    def close():
        LAB["admit"](bank, [clock] * 3, limit=0)
        for _ in range(3):
            assert LAB["ATTEMPT"](bank, clock)

    count = int(bank.credit[out])
    close()
    gate = int(bank.credit[out])
    assert gate == count + 1 and int(bank.words(out)[-1]) == 3 + DRIVE["READ"][
        "inbound"
    ](listener).index(closer)
    for _ in range(shots):
        LAB["admit"](bank, [source], limit=0)
        assert LAB["ATTEMPT"](bank, source)
        close()
    assert not bank.remaining
    return dict(before=before, gate=gate, word=bank.words(out)[gate:].tobytes().hex())


def prepare(width, sense, case, mouth):
    name = dict(stopped="capture", direct="capture", dark="blank").get(case, case)
    mesh, ids, starts = DRIVE["mount"](width, sense, name, "V-first")
    hand = mesh.hand.copy()
    hand[ids[D]] = nn(D).index(X if case in ("flight", "last") else B)
    hand[ids[X]] = nn(X).index(mouth)
    if case == "dark":
        hand[ids[B]] = nn(B).index(F)
    cold = LAB["SP"]["Settlement"](replace(mesh, hand=hand)).advance()
    assert cold.settled and not LAB["book"](cold)
    bank = LAB["reserve"](cold, [ids[u] for u in starts])
    LAB["admit"](bank, [ids[u] for u in starts])
    assert bank.settled
    previous = LAB["book"](bank)
    path = DRIVE["READ"]["path_of"](previous, starts[0]) if starts else []
    raw = EXP["RIG"]["serialize"](previous, path)
    if path:
        ref = OPEN["OPTICAL"]["trials"][
            f"{sense}/{'last' if case == 'last' else 'flight'}"
        ]["prefixes"]["at_D"]
        assert (raw[:-4] if case in ("flight", "last") else raw) == ref
        if case in ("flight", "last"):
            assert path[-2:] == [D, X]
            assert bytes.fromhex(raw[-4:]) == bytes(
                [nn(D).index(X), 3 + DRIVE["READ"]["inbound"](X).index(D)]
            )
        else:
            assert path[-2:] == [B, D]
    if case == "direct":
        bank = LAB["reserve"](bank, [ids[X]])
        LAB["admit"](bank, [ids[X]])
        assert bank.settled and LAB["book"](bank) == previous
    assert all(nn(u)[bank.hand[ids[u]]] == v for u, v in ((B, F), (D, B), (X, mouth)))
    return bank, ids, hashlib.sha256(bytes.fromhex(raw)).hexdigest()


def take(width):
    calibration, rows = {}, {}
    for sense in (-1, 1):
        for case in ("flight", "last", "stopped", "direct", "dark"):
            for mouth in (L, R):
                bank, ids, digest = prepare(width, sense, case, mouth)
                stations = (*WATCH, *(u for pair in DETECTORS.values() for u in pair))
                past = {u: bank.words(ids[u]).tobytes().hex() for u in stations}
                before = prices(bank, ids)
                funding = [D, D, B]
                bank = LAB["reserve"](bank, [ids[u] for u in funding])
                LAB["admit"](bank, [ids[u] for u in funding], limit=0)
                setup = [transfer(bank, ids, u) for u in (D, D, B, B)]
                assert [ticket[:2] for ticket in setup] == [
                    [D, B],
                    [D, N],
                    [B, F],
                    [B, T],
                ]
                ready = prices(bank, ids)
                assert all(
                    nn(u)[bank.hand[ids[u]]] == v
                    for u, v in ((B, D), (D, X), (X, mouth))
                )
                assert all(bank.stock[ids[u]] == 1 for u in (B, D, L, R))
                assert bank.stock[ids[X]] == int(case in ("flight", "last", "direct"))
                if not calibration:
                    calibration = {
                        v: {str(n): scan(bank, ids, v, n) for n in range(4)}
                        for v in DETECTORS
                    }
                tests = {}
                for label, dose in DOSES.items():
                    child = LAB["reserve"](bank, [ids[u] for u in dose])
                    LAB["admit"](child, [ids[u] for u in dose], limit=0)
                    admitted = prices(child, ids)
                    tickets = []
                    while True:
                        start = len(tickets)
                        for u in WORKERS:
                            while (ticket := transfer(child, ids, u)) is not None:
                                tickets.append(ticket)
                        if start == len(tickets):
                            break
                    tests[label] = dict(
                        admitted=admitted,
                        tickets=tickets,
                        after=prices(child, ids),
                        rec={v: scan(child, ids, v) for v in DETECTORS},
                    )
                rows[f"{sense}/{case}/{mouth}"] = dict(
                    prefixSHA256=digest,
                    past=past,
                    preSetup=before,
                    setupGrants=funding,
                    setupTickets=setup,
                    ready=ready,
                    tests=tests,
                )
    return dict(
        workers=WORKERS,
        watch=WATCH,
        detectors=DETECTORS,
        calibration=calibration,
        rows=rows,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "inlet_sources.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Both collars agreed on 20 preparations, 100 source trials and their two receiving clocks."
    )
