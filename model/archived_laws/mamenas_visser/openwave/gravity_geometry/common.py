import hashlib
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
RER = HERE.parents[4]
USB = (
    Path(
        os.environ.get(
            "MV_ARCHIVE",
            "/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129",
        )
    )
    .expanduser()
    .resolve()
)
sys.path.insert(0, str(RER))


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify_inputs():
    sources = json.loads((HERE / "inputs.json").read_text())
    for group in ("rer_source_sha256", "rer_comparison_data_sha256"):
        for name, expected in sources[group].items():
            if digest(RER / name) != expected:
                raise ValueError(f"Source differs from recorded input: {name}")
    if not (USB / "manifest.json").is_file():
        raise FileNotFoundError(
            f"Missing formation manifest under {USB}. Set MV_ARCHIVE to the formation directory."
        )
    for name, key in (
        ("manifest.json", "archive_manifest_sha256"),
        ("reader.py", "archive_reader_sha256"),
    ):
        if digest(USB / name) != sources[key]:
            raise ValueError(f"Formation archive input differs: {name}")
    print(
        "Verified candidate, proof, comparison data and archive fingerprints.",
        flush=True,
    )


def archive_json(name):
    path = USB / name
    expected = json.loads((USB / "manifest.json").read_text())["files"][name]
    if path.stat().st_size != expected["bytes"] or digest(path) != expected["sha256"]:
        raise ValueError(f"USB archive mismatch on {name}")
    return json.loads(path.read_bytes())


def result(name, data):
    # Round floating output for replay across BLAS implementations. Keep counts as integers.
    def portable(x):
        if isinstance(x, float):
            return float(f"{x:.12g}")
        if isinstance(x, dict):
            return {str(k): portable(v) for k, v in x.items()}
        if isinstance(x, (tuple, list)):
            return [portable(v) for v in x]
        return x

    encoded = json.dumps(portable(data), indent=2, allow_nan=False) + "\n"
    target = HERE / (name + ".json")
    if "--write" in sys.argv:
        target.write_text(encoded)
    elif json.loads(target.read_text()) != json.loads(encoded):
        raise ValueError(f"Replay differs from {target}")
    print(f"Verified {name}")
