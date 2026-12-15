"""Print the charged chart replay and the contrasting measurements."""

import json

from . import controls, exact, graph, meter, reference, sites, source, travel


def replay():
    work = meter.sample()
    motion = travel.sample()
    return dict(graph=graph.audit(), certificates=exact.all_layouts(), source=source.audit(),
                work=work, motion=motion, curvature=travel.curvature(),
                receivers=sites.replay(motion, work), occupied=reference.compare(motion),
                ramp=reference.ramp(), coarse=reference.ramp(256, 1), controls=controls.audit())


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, allow_nan=False))
