"""Replay the three meters and the controls that distinguish their interpretations."""

import json

from . import clock, echo, motion, scale, separation, statistics, words


def run():
    w = words.group()
    return dict(certificate=words.certificate(), spin=[w.audit(s) for s in (-1, 1)],
                clock=clock.sample(), work=scale.scale(), interference=echo.sample(),
                field=clock.controls(), colour=clock.sample(1, background=4),
                exchange=statistics.reports(), separation=separation.sample(),
                moving=[dict(copy=s, heavy=h, polar=p,
                             observed=motion.response(s, polar=p, heavy=h).tolist())
                        for s in (-1, 1) for h in (False, True) for p in (False, True)])


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, sort_keys=True))
