"""Run the deposited coupled kernel on a native small sphere, using regenerated detector tables."""
from argparse import ArgumentParser
import json

from ..reciprocal_seam.coupled.native import BASE_RELEASE, PILOT_SEED, prepared_sphere


def main(argv=None):
    p = ArgumentParser(description=__doc__)
    p.add_argument('--level', type=int, choices=(1, 2), default=2)
    p.add_argument('--seed', type=int, default=PILOT_SEED)
    p.add_argument('--observer', type=int)
    p.add_argument('--round', type=int, choices=(0, 1, 2), default=2)
    a = p.parse_args(argv)
    owners = 20 * 4**a.level
    if not 0 <= a.seed < 2**64:
        p.error('seed must fit in an unsigned 64-bit integer')
    if a.observer is not None and not 0 <= a.observer < owners:
        p.error('observer is outside the selected sphere')
    sphere = prepared_sphere(a.level, a.seed)
    result = {'release': BASE_RELEASE, 'level': a.level,
              'rows_sha256': sphere.provenance['rows_sha256'], 'summary': sphere.summary}
    if a.observer is not None:
        result['observer'] = sphere.observer(a.observer, a.round)
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
