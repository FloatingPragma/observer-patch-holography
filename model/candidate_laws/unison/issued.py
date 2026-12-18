"""Issue forecasts on home 0's available readings while the candidate is running."""

from hashlib import sha256
from pathlib import Path
import json

import numpy as np

from . import candidate, continuum, observer, reader
from ..chime import memory
from ..chime_v2.native_monitor import basis, estimate

HERE = Path(__file__).parent


class Forecaster:
    def __init__(self, stream):
        self.stream = stream
        self.predictions = []
        self.train = []
        self.recent = []
        self.dates = []

    def open(self, opening, delay):
        self.delay = delay
        faces = np.array(opening["faces"])
        self.k, self.V, self.E = basis(faces)
        self.band = self.k < 1
        self.wave = np.sqrt(1.5 * continuum.eigenvalues(faces, int(self.band.sum()), 2))
        slots = memory.chart(opening)[2]
        owners = []
        for i, peers in enumerate(opening["partners"]):
            for s, j in enumerate(peers):
                if i < j:
                    owners.append((slots[i, opening["neighbors"][i].index(j)], i, s))
        _, self.owner, self.slot = np.asarray(sorted(owners)).T

    def step(self, v, root, flag, codes, lo, hi, rate, close):
        x = (lo + hi) @ self.E / 2
        z = close @ self.E
        p = rate @ self.V
        n = v - self.delay
        if n <= 32:
            code = codes[self.owner, self.slot].astype(int)
            J = code // 3 % 3 - code // 27
            self.train.append((x, z, p, (J @ self.E) * np.sqrt(self.k)))
        row = np.array([x, z, p])[:, self.band]
        self.recent = (self.recent + [row])[-16:]
        if n < 32:
            return
        if n == 32:
            X, Z, P, F = np.asarray(self.train).transpose(1, 0, 2)
            self.h = estimate(self.k, X, Z, P, self.k >= 6, F)["h"]
            self.weights = self.build()
        # Even the stopping write gets a prediction so no future survival is used.
        data = np.stack(self.recent, axis=1)
        data[2] *= np.sqrt(2)
        predicted = (self.weights * data.reshape(48, -1)).sum(axis=0) @ self.E[
            :, self.band
        ].T
        self.predictions.append(predicted)
        self.dates.append(v)
        record = dict(
            issue=v,
            source_through=n,
            requested=v + 8,
            consent=flag,
            home_root=root,
            edge_prediction_sha256=sha256(
                predicted.astype("<f8").tobytes()
            ).hexdigest(),
        )
        self.stream.write(json.dumps(record, sort_keys=True) + "\n")
        self.stream.flush()

    def build(self):
        t = np.arange(-16, 0)
        weights = []
        for a, b in zip(self.k[self.band], self.wave):
            phase = np.concatenate([t, t + 1, t + 0.5]) * b * self.h
            phase[32:] += np.pi / 2
            A = np.stack((np.cos(phase), np.sin(phase)), axis=1)
            A[32:] *= np.sqrt(2 / a) * b
            future = (self.delay + 8) * b * self.h
            weights.append(
                A @ np.linalg.solve(A.T @ A, [np.cos(future), np.sin(future)])
            )
        return np.stack(weights, axis=1)


def acquire(address, seed):
    folder = reader.ROOT / str(address)
    folder.mkdir(parents=True, exist_ok=True)
    with (folder / "issued.jsonl").open("w") as stream:
        program = Forecaster(stream)
        log, data, book = candidate.simulate(3, seed, receiver=program)
    # Only here inspect the sealed archive or score a forecast.
    if not (folder / "home.json").exists():
        (folder / "home.json").write_text(
            json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
        )
        np.savez_compressed(folder / "pass.npz", **data)
        np.savez_compressed(folder / "versions.npz", **book)
    saved, old = reader.read(address)
    if saved != log or any(old[k].tobytes() != v.tobytes() for k, v in data.items()):
        raise ValueError("changed repair")
    with np.load(folder / "versions.npz") as a:
        if any(not np.array_equal(a[k], v) for k, v in book.items()):
            raise ValueError("changed version")
    np.savez_compressed(folder / "issued.npz", edges=program.predictions)
    return score(address)


def score(address):
    folder = reader.ROOT / str(address)
    log, tape, _, receipt = observer.receive(address)
    from . import versions

    with np.load(folder / "versions.npz") as a:
        views = versions.audit(log, tape, dict(a))
    claims = [
        json.loads(row) for row in (folder / "issued.jsonl").read_text().splitlines()
    ]
    with np.load(folder / "issued.npz") as a:
        prediction = a["edges"]
    T = log["passes"]
    if len(claims) != len(prediction) or [r["issue"] for r in claims] != list(
        range(79, T + 1)
    ):
        raise ValueError("selective issue")
    for r, p in zip(claims, prediction):
        v = r["issue"]
        if (
            r["home_root"] != views[v][0].tobytes().hex()
            or r["source_through"] != v - 47
            or r["requested"] != v + 8
            or r["consent"] != log["stop_flags"][v]
            or sha256(p.astype("<f8").tobytes()).hexdigest()
            != r["edge_prediction_sha256"]
        ):
            raise ValueError("commitment")
    if T < 87:
        return dict(
            receipt=receipt,
            issued=len(prediction),
            answered=0,
            unanswered=len(prediction),
        )
    k, _, E = basis(np.array(log["faces"]))
    panel = E[:, k < 1]
    target = tape["close"][86:]
    held = prediction[: len(target)]
    local = memory.chart(log)[2][0]
    return dict(
        receipt=receipt,
        issued=len(prediction),
        answered=len(held),
        unanswered=len(prediction) - len(held),
        field_mse=float(np.mean(((target - held) @ panel) ** 2)),
        zero_field_mse=float(np.mean((target @ panel) ** 2)),
        raw_mse=float(np.mean((target[:, local] - held[:, local]) ** 2)),
        zero_raw_mse=float(np.mean(target[:, local] ** 2)),
        files={
            f: sha256((folder / f).read_bytes()).hexdigest()
            for f in [
                "home.json",
                "pass.npz",
                "versions.npz",
                "issued.npz",
                "issued.jsonl",
            ]
        },
    )


if __name__ == "__main__":
    results = [acquire(3, 1804), acquire("repeat", 2804), acquire("prospective", 3804)]
    (HERE / "issued.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n"
    )
    for row in results:
        print(row["issued"], row["answered"], row.get("field_mse"), row.get("raw_mse"))
