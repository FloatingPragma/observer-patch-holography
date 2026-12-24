"""Replay both ordinary source maps and all three signed-force certificates."""

from pathlib import Path
import subprocess
import sys


if __name__ == "__main__":
    replay = Path(__file__).with_name("replay.py")
    for source in ("leroy", "radio"):
        for check in ("orbits", "directions"):
            subprocess.run(
                [sys.executable, "-IB", str(replay), "--source", source, "--check", check],
                check=True,
            )
    subprocess.run([sys.executable, "-IB", str(replay), "--check", "joint"], check=True)
