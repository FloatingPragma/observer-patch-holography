"""Score delivered answers only. Independent gate construction by dense exponentiation."""

from pathlib import Path
from hashlib import sha256
import gzip
import json
from math import pi, log
import numpy as np
from scipy.linalg import expm
from model.executable_model import carrier, validation
from model.candidate_laws.common.cell import PAULI
from .memory import directions
from .runner import sector, run

PIN = "b74bdac6ae9808cfc94686e94642dad4705db60321303036b10e7acf06639a8c"
HERE = Path(__file__).resolve().parent


def independent():
    z = []
    for a in PAULI:
        op = np.zeros((32, 32), complex)
        for j in range(4):
            op += np.kron(a, np.kron(np.kron(np.eye(2**j), a), np.eye(2 ** (3 - j))))
        z.append(op)
    H = 2 * np.eye(32) - sum(z) / 2
    h = np.kron(H, np.eye(2)) + np.kron(np.eye(32), np.eye(2) - PAULI[0])
    gates = []
    for u in directions():
        q = np.kron(np.einsum("i,ijk->jk", u, PAULI), np.eye(16))
        joint = h + (np.eye(64) - np.kron(q, PAULI[2])) / 4
        U = expm(-2j * pi * joint)[:, ::2].reshape(32, 2, 32)
        gates.append([(U[:, 0] - 1j * y * U[:, 1]) / np.sqrt(2) for y in (-1, 1)])
    return np.array(gates)


def replay(book, K, reverse):
    # No clock shared across homes. Read only the next available signed contact.
    owners = range(len(book))
    idx = [0] * 20
    tick = [0] * 20
    origin = list(owners)
    loads = [b["load"] for b in book]
    labels = [(b["j"], b["cost"] > 2) for b in book]
    reset = [sector(*lab)[2] for lab in labels]
    mobile = reset.copy()
    fixed = reset.copy()
    counts = dict(waits=0, change=0, strict=0, odd=0)
    scores = {}

    def read(rho, axis, y):
        g = K[axis, y]
        state = g @ rho @ g.conj().T
        prob = float(np.trace(state).real)
        assert 0 < prob <= 1 + 1e-10
        return prob, state / prob

    L = len(book[0]["records"])
    for _ in range(10 * L):
        for first in reversed(owners) if reverse else owners:
            if idx[first] == L:
                continue
            entry = book[first]["records"][idx[first]]
            i, j = [p // 12 for p in entry["seam"]]
            assert first in (i, j)
            if [idx[i] + 1, idx[j] + 1] != entry["version"]:
                continue
            assert entry == book[i]["records"][idx[i]] == book[j]["records"][idx[j]]
            break
        else:
            raise ValueError("cycle or unmatched record")
        a, b = entry["before"]
        assert (loads[i], loads[j]) == (a, b)
        for side, h in enumerate((i, j)):
            y = entry["mark"][side]
            axis = entry["axis"][side]
            tick[h] += y
            idx[h] += 1
            assert tick[h] == entry["tick"][side]
            src = origin[h]
            p, mobile[src] = read(mobile[src], axis, y)
            r, fixed[h] = read(fixed[h], axis, y)
            q, _ = read(reset[src], axis, y)
            scores[h, idx[h]] = [
                y,
                p if y else 1 - p,
                log(2 * p),
                log(p / r),
                log(p / q),
                int(src != h),
            ]
        x, y = entry["after"]
        if not all(entry["mark"]):
            counts["waits"] += 1
            assert (x, y) == (a, b)
        else:
            counts["strict"] += int(abs(a - b) == 2)
            counts["odd"] += (a + b) % 2
            assert x + y == a + b and abs(x - y) <= 1
        if x != a:
            counts["change"] += 1
            origin[i], origin[j] = origin[j], origin[i]
        loads[i], loads[j] = x, y
    assert loads == [1] * 20 and idx == [L] * 20
    finals = []
    for h in owners:
        f = book[h]["final"]
        src = origin[h]
        assert f["tick"] == tick[h] and f["load"] == 1
        assert f["j"] == labels[src][0]
        probs = [
            float(np.trace(sector(f["j"], True)[0] @ state).real)
            for state in (mobile[src], fixed[h])
        ]
        assert f["cost"] in [sector(f["j"], s)[1] for s in [True, False]]
        finals.append(
            dict(
                h=h,
                origin=src,
                j=f["j"],
                high=int(f["cost"] > 2),
                p=probs[0],
                fixed_j=labels[h][0],
            )
        )

    def report(obs):
        a = np.array([scores[k] for k in sorted(scores) if k[0] in obs])
        total = a.sum(axis=0)
        return dict(
            questions=len(a),
            positive=int(total[0]),
            expected=total[1],
            standardized=(total[0] - total[1]) / np.sqrt(a[:, 1] @ (1 - a[:, 1])),
            log_vs_fair=total[2],
            log_vs_fixed=total[3],
            log_vs_reset=total[4],
            moved=int(total[5]),
        )

    return dict(
        counts=counts,
        local=report([0]),
        shared=report(owners),
        terminal=finals,
        fixed_wrong=sum(f["fixed_j"] != f["j"] for f in finals),
        high_observed=sum(f["high"] for f in finals),
        high_mean=sum(f["p"] for f in finals),
    )


def main():
    raw = gzip.decompress((HERE / "observer0.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == PIN
    data = json.loads(raw)
    board = carrier.federation(0)
    graph = validation.registered_seam_digest(board, 0)
    delivery = data["result"]["delivered"]
    assert [d["home"] for d in delivery] == list(range(20))
    assert delivery[0]["records"] == data["result"]["records"]
    assert all(
        tuple(e["seam"]) in board.external for d in delivery for e in d["records"]
    )
    K = independent()
    result = replay(delivery, K, False)
    assert result == replay(delivery, K, True)
    # Regenerate only after the score. This separate execution is not a new trial.
    assert run(board, level=0, seed=data["seed"], observer=0) == data["result"]
    result.update(
        pin=PIN,
        carrier=graph,
        seed=data["seed"],
        last_delivery=max(d["arrival"] for d in delivery),
    )
    print({k: v for k, v in result.items() if k != "terminal"})
    HERE.joinpath("audit.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
