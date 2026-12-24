"""Only the assertion used by dust_light, from archive-2026-12-17.

Interval Echo uses the dust optics calculation without the external service logs.
"""


def require(yes, error):
    if not yes:
        raise ValueError(error)
