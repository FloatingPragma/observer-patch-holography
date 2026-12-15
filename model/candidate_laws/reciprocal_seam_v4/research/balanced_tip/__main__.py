"""Emit detector counts, held-out intervals and separated calibration records."""

import json

from . import charge, driver, echo, read


def replay():
    measured = read.replay()
    return dict(boundary=measured, colour=driver.sample(), balance=charge.sample(measured),
                echoes=echo.sample())


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, allow_nan=False))
