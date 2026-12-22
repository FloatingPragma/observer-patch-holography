"""Replay the common antimatter measurement instrument."""
from ..observer_metrology.antimatter import __main__ as instrument
from ..clock_readout import run_cli

if __name__ == "__main__":
    run_cli(instrument.__file__, instrument.run)
