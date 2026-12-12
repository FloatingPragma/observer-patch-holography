"""Exercise scientific gates on temporary packet copies with valid input hashes."""
import json
import subprocess
import sys
from pathlib import Path
from shutil import copytree
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent


def check_mutation(label, mutate, error):
    with TemporaryDirectory() as folder:
        data = copytree(ROOT / "data", Path(folder) / "data")
        script = Path(folder) / "headline.py"
        script.write_bytes((ROOT / "headline.py").read_bytes())
        path = data / (label + ".json")
        record = json.loads(path.read_text())
        mutate(record)
        path.write_text(json.dumps(record))
        result = subprocess.run([sys.executable, "-I", "-B", str(script)],
                                text=True, capture_output=True)
        if result.returncode == 0 or error not in result.stderr:
            raise RuntimeError(f"Missing rejection for {error}")
        print(f"Rejected: {error}")


if __name__ == "__main__":
    check_mutation("neutral", lambda d: d["equal"].update(minimum_work="1/3"),
                   "No separation margin")
    check_mutation("breakup", lambda d: d["neutral"]["rows"][0]["pinned"].update(low="0"),
                   "First move under budget")
    check_mutation("breakup", lambda d: d["positive"]["rows"][0]["pinned"].update(
        final=d["positive"]["sites"]), "Recorded path fails to disconnect the nine")
