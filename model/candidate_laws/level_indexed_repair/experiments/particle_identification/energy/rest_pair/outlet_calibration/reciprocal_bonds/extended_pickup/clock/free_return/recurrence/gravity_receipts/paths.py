from pathlib import Path

HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if (p / "continuation.py").is_file())
FLIGHT = LAW / (
    "experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/"
    "source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/"
    "source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/"
    "source_meter/source_profile/exterior_flights"
)
