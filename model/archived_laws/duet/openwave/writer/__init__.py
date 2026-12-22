"""Compare guided work with free first arrivals and the stable fields."""

from pathlib import Path
import json


def verify():
    from . import check, reader

    here = Path(__file__).parent
    analytic = check.collect()
    live = reader.collect()
    if analytic != json.loads((here / "result.json").read_text()):
        raise ValueError("Writer law changed")
    if live != json.loads((here / "survey.json").read_text()):
        raise ValueError("Guided work comparison changed")
    return analytic, live
