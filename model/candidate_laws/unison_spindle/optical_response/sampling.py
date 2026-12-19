"""Repeat the fixed sky questions with known sampling matrices on the full archive."""

from concurrent.futures import ProcessPoolExecutor
import json

from . import sky, impulse

ALPHA = 0.01 / (200 * 4 * 2 * 16)


def one(job):
    pin, info, tape = impulse.source.extract(job)
    return job[1], pin, sky.read(info, tape, sampled=True)


def run(data, extra, large):
    pins, entries = {}, {}
    with ProcessPoolExecutor(max_workers=2) as pool:
        for key, pin, row in pool.map(one, impulse.source.jobs(data, extra, large)):
            if key in entries:
                raise ValueError("duplicate booking")
            if pin is not None:
                pins[key] = pin, None
            if key.startswith("L2"):
                for w in row.values():
                    for r in w.values():
                        if r is not None:
                            r.pop("coeff")
            entries[key] = row
            print(key, flush=True)
    impulse.source.replication.combine(pins, lambda z: len(z))
    if (
        entries.keys()
        != json.loads((impulse.HERE / "impulse.json").read_bytes())["cases"].keys()
    ):
        raise ValueError("missing history")
    return dict(
        alpha=ALPHA,
        threshold=float(-sky.np.log(ALPHA)),
        z=float(sky.norm.isf(ALPHA)),
        critical={str(n): float(sky.chi2.isf(ALPHA, n)) for n in (11, 35, 36)},
        calibration={str(n): sky.calibration(n, True)[-1] for n in (2, 3)},
        cases=entries,
    )


if __name__ == "__main__":
    result = run(**vars(impulse.source.parser().parse_args()))
    (impulse.HERE / "sampling.json").write_text(
        json.dumps(result, allow_nan=False).replace('}, "L', '},\n"L') + "\n"
    )
