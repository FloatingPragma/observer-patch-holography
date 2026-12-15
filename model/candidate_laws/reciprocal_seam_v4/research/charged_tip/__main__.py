"""Print the independent meters, transfer forecasts, complete replays and controls."""

import json

from ..chart_links import source
from . import flight, forecast, four, guide, meter, tip


def replay():
    readings = meter.sample()
    expected = forecast.predict(readings)
    price = readings["rows"][0]["preparation"]["price"]
    controls = []
    for f, t in forecast.BOOKINGS:
        controls.append(dict(field=f, count=t, reverse=four.experiment(f, t, pair=True),
                             ordinary=four.experiment(f, t, equivalent=True),
                             shifted=four.experiment(f, t, shift=-price),
                             opposed=four.experiment(f, t, odd=1/36)))
    return dict(preparation=source.prepare()[1], spectrum=tip.audit(), readings=readings,
                forecast=expected, transfers=four.sample(expected), controls=controls,
                arrivals=flight.sample(), guide=guide.audit())


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, allow_nan=False))
