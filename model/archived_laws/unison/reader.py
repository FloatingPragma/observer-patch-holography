"""Score the law on the stopped public histories. No access to a simulator state."""

import json
from hashlib import sha256
from pathlib import Path
import numpy as np
from ..chime import sphere, delivery, memory, conditioning

ROOT = Path(__file__).parent / "records"


def read(level):
    folder = ROOT / str(level)
    log = json.loads((folder / "home.json").read_text())
    with np.load(folder / "pass.npz") as a:
        tape = dict(a)
    return log, tape


def verify(log, tape):
    sphere.verify(log)
    edges, area, idx, _ = memory.chart(log)
    T = log["passes"]
    if set(tape) != {"lo", "hi", "rate", "close"}:
        raise ValueError("non-repair field")
    for k, v in tape.items():
        if (
            v.shape != (T, len(area) if k == "rate" else len(edges))
            or not np.isfinite(v).all()
        ):
            raise ValueError("missing data")
    slots = []
    for i, peers in enumerate(log["partners"]):
        for j, peer in enumerate(peers):
            if i < peer:
                slots.append(
                    (
                        idx[i, log["neighbors"][i].index(peer)],
                        i,
                        j,
                        log["partners"][peer].index(i),
                    )
                )
    _, homes, pos, other = np.array(sorted(slots)).T
    codes = (
        sphere._codes(log).reshape(len(log["faces"]), T, 3)[homes, :, pos].T.astype(int)
    )
    total = codes // 27 + codes // 9 % 3
    odd = total % 2
    win = (tape["lo"] > tape["hi"]).astype(int)
    if np.any(tape["lo"] == tape["hi"]) or np.any(
        codes // 3 % 3 != total // 2 + odd * win
    ):
        raise ValueError("split disagrees with recorded comparison")
    return codes // 3 % 3 - codes // 27, odd, (pos == 2) & (other == 2)


def deliver(log, tape, who):
    _, area, idx, _ = memory.chart(log)
    codes = sphere._codes(log)
    custody = {}
    local = []
    for i, face in enumerate(log["faces"]):
        v = [j for j in face if custody.setdefault(j, i) == i]
        local.append(
            dict(
                home=i,
                neighbors=log["neighbors"][i],
                exchange=codes[i],
                sides=idx[i],
                vertices=v,
                rate=tape["rate"][:, v],
                **{k: tape[k][:, idx[i]] for k in ["lo", "hi", "close"]},
            )
        )
    inbox, routes = delivery.receive(log, local, who)
    out = {k: np.full_like(tape[k], np.nan) for k in tape}
    for p in inbox:
        if not np.array_equal(p["exchange"], codes[p["home"]]):
            raise ValueError("load")
        for k in out:
            sl = p["vertices"] if k == "rate" else p["sides"]
            prev = out[k][:, sl]
            if np.any(np.isfinite(prev) & (prev != p[k])):
                raise ValueError("mirror")
            out[k][:, sl] = p[k]
    if len(inbox) != len(log["faces"]):
        raise ValueError("delivery")
    h = sha256()
    for key in sorted(out):
        if not np.array_equal(out[key], tape[key]):
            raise ValueError("missing")
        h.update(out[key].astype("<f8").tobytes())
    return out, dict(home=who, version=routes[-1][1], digest=h.hexdigest())


def causal(log, tape, J, odd, last):
    edges, area, _, _ = memory.chart(log)
    eligible = odd.astype(bool) & last
    sig = np.sign(tape["lo"] - tape["hi"])
    Y = 0.5 * (tape["lo"] + tape["hi"])
    P = tape["rate"] / np.sqrt(area)
    BP = P[:, edges[:, 0]] - P[:, edges[:, 1]]
    mass = (1 / area[edges]).sum(1)

    # The last local contact at both endpoints cannot affect any later split.
    def measure(raw):
        i, j = np.where(eligible)
        out = raw[i, j] * sig[i, j] * 2 / mass[j]
        return dict(
            mean=float(out.mean()) if len(out) else None,
            descriptive_se=float(out.std(ddof=1) / np.sqrt(len(out)))
            if len(out) > 1
            else None,
        )

    return dict(
        last_odd=int(eligible.sum()),
        all_odd=int(odd.sum()),
        transferred=int((J != 0).sum()),
        rate=measure(BP),
        field_change=measure(tape["close"] - Y),
    )


def basis_inputs(log, tape, J):
    area = memory.chart(log)[1]
    k, V, B = conditioning.modes(log)
    U = (B @ V) / np.sqrt(k)
    Q = np.column_stack((np.sqrt(area / area.sum()), V))
    s = 1 / (3 * (1 + log["level"]))
    z = tape["close"]
    y = (tape["lo"] + tape["hi"]) / 2
    rate = tape["rate"]
    a, b = y @ U, z @ U
    drive = J @ U * np.sqrt(k)
    # Orthogonal complement readings are detector noise only. Evaluate the full norm.
    orth = (y * y).sum() + (z * z).sum() - (a * a).sum() - (b * b).sum()
    return dict(
        k=np.r_[0.0, k],
        y=a,
        z=b,
        p=rate @ Q,
        d=drive,
        s=s,
        n_edges=len(B),
        orth=orth * s,
        ballot=(tape["lo"] - tape["hi"]) * np.sqrt(s) / 2,
    )


def score(
    k,
    y,
    z,
    p,
    d,
    s,
    n_edges,
    orth,
    ballot,
    h=1 / 3,
    use_transfers=True,
    *,
    opening_variance=1.5,
):
    """All innovations in one pass. Constants common to every model cancel."""
    f = np.sqrt(k)
    mu = np.zeros((len(k), 2))
    V = np.tile(opening_variance * np.eye(2), (len(k), 1, 1))
    chi = 0.0
    logvar = 0.0

    def observe(index, a, r, noise, recoil):
        nonlocal chi, logvar
        sig = V[:, index, index] * a * a + noise
        err = np.asarray(r) - a * mu[:, index]
        sl = slice(None) if index == 1 else slice(1, None)
        chi += np.sum((err * err / sig)[sl])
        logvar += np.log(sig[sl]).sum()
        gain = V[:, :, index] * a[:, None]
        mu[:] += gain * (err / sig)[:, None]
        V[:] -= gain[:, :, None] * gain[:, None, :] / sig[:, None, None]
        V[:, 1 - index, 1 - index] += recoil

    def move(i, a):
        j = 1 - i
        mu[:, i] += a * mu[:, j]
        V[:, i, :] += a[:, None] * V[:, j, :]
        V[:, :, i] += a[:, None] * V[:, :, j]

    for t in range(len(y)):
        observe(0, f, np.r_[0, y[t]], 1 / s, s * k / 4)
        move(1, -h * k / 2)
        if use_transfers:
            mu[1:, 1] += d[t]
        observe(1, np.ones_like(k), p[t], 0.5 / s, s / 2)
        move(0, np.full(len(k), h))
        observe(0, f, np.r_[0, z[t]], 1 / s, s * k / 4)
        move(1, -h * k / 2)
    count = len(y) * (3 * n_edges + len(k))
    total = chi + orth + (ballot**2).sum()
    return dict(
        reports=count,
        whitened_rms=float(np.sqrt(total / count)) if count else None,
        quadratic=float(total),
        contrast_cost=float((total + logvar) / 2),
    )


def run():
    output = []
    for L in range(4):
        log, raw = read(L)
        tape, a = deliver(log, raw, 0)
        b = deliver(log, raw, len(log["faces"]) - 1)[1]
        if a["digest"] != b["digest"]:
            raise ValueError
        J, odd, last = verify(log, tape)
        inputs = basis_inputs(log, tape, J)
        full = score(**inputs)
        cost = full["contrast_cost"]
        output.append(
            dict(
                homes=len(log["faces"]),
                passes=log["passes"],
                strict=log["strict_repairs"],
                flags=log["stop_flags"][-1],
                recipients=[a, b],
                load=log["records_sha256"],
                causal=causal(log, tape, J, odd, last),
                transfer_penalty=score(**inputs, use_transfers=False)["contrast_cost"]
                - cost,
                phase_penalty=score(**inputs, h=0)["contrast_cost"] - cost,
                fit=full,
            )
        )
    return output


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    out = run()
    dest = ROOT.parent / "results.json"
    if parser.parse_args().write:
        dest.write_text(json.dumps(out, allow_nan=False, indent=2) + "\n")
    for r in out:
        print(
            r["homes"], r["fit"], r["causal"], r["transfer_penalty"], r["phase_penalty"]
        )
