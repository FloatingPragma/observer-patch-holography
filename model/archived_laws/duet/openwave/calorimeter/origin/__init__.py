"""Controls on which source a local observer can identify."""

from pathlib import Path
import gzip
import json


def verify():
    from . import audit, cut, explore, launch, scalar

    if not __debug__:
        raise RuntimeError("Use assertions")
    base = Path(__file__).parent
    selection = dict(single=audit.singles(), more=audit.test_more())
    reports = dict(
        audit=selection,
        launch=launch.collect(gzip.decompress(launch.FILE.read_bytes())),
        scalar=scalar.collect(),
        cut=cut.collect(),
        explore=explore.search(),
    )
    for k, v in reports.items():
        assert json.loads(json.dumps(v)) == json.loads(
            (base / (k + ".json")).read_text()
        ), k
    return reports["audit"]["single"]
