"""A charged private answer with a stationarity test at every switch."""

from math import sqrt

import numpy as np

from ...research.free_records.box import cli
from ..local_energy import branch
from . import meter, steady


def read(mounted=False):
    calibration = branch.read(mounted)
    sectors = meter.release(0)
    first, both = [meter.matrices(sectors, i) for i in (1, 2)]
    for bank in (first, both):
        np.testing.assert_allclose(bank[0], bank[1], atol=1e-14, rtol=0)
    a = first[0]
    b = both[0] @ a.conj().T
    z, _ = steady.tangent(a @ b, True)
    middle = np.eye(3) / 3 + 0.1 * z
    launch = steady.step(b, middle)
    phase = np.diag([1j, 1, 1])
    answer = np.array([[1, 0], [0, 1], [1, 1], [1, -1]], float)
    answer[2:] /= sqrt(2)
    settings = []
    for n in (0, 1, 2, 3, 10, 11, 256, 257):
        # Direct block evolution retaining all three matched electric writes.
        u = meter.matrices(sectors, n)
        gate = np.block([[u[0], np.zeros((3, 3))], [np.zeros((3, 3)), u[1]]])
        p = steady.step(u[0], launch)
        np.testing.assert_allclose(p, middle if n % 2 else launch, atol=1e-12, rtol=0)
        sharp = np.diag(p.diagonal())
        ok = []
        for c in answer:
            projector = np.outer(c, c)
            output = steady.step(gate, np.kron(projector, launch))
            detector = np.kron(projector, np.eye(3))
            ok.append(steady.mean(detector, output))
            assert abs(ok[-1] - 1) < 1e-12
        settings.append(
            dict(
                count=n,
                correct=ok,
                odd=steady.mean(steady.PB, p),
                marked_odd=steady.mean(steady.PB, sharp),
                phase_odd=steady.mean(steady.PB, steady.step(phase, p)),
                next_move_if_monitored=float(
                    np.sum(
                        p.diagonal().real
                        * (1 - abs((b if n % 2 else a).diagonal()) ** 2)
                    )
                ),
            )
        )
    return dict(
        manifest=calibration["manifest"],
        charge=1,
        marker=[2, 3],
        parameter=0.1,
        endpoint_contrast=settings[1]["phase_odd"] - settings[0]["phase_odd"],
        marked_contrast=settings[0]["odd"] - settings[0]["marked_odd"],
        reports=settings,
    )


if __name__ == "__main__":
    cli(read, __file__)
