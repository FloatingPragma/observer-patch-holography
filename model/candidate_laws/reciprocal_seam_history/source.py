"""Authenticate retired v2 sources before an explicitly historical replay."""
from functools import lru_cache
from hashlib import sha256
import os
from pathlib import Path
import subprocess

REVISION = "161baf823dbdb809627b254cf5c2020964460dc2"
PREFIX = Path("model/candidate_laws/reciprocal_seam/coupled")
REPOSITORY = Path(__file__).resolve().parents[3]
HASHES = {
    "boundary_closure.hpp": "9cceed1615df16993ec3b632e64040dcf1f35420dfbe9241aca5100e2efaa711",
    "coupled_run.cpp": "c2751a6c879fdcdd7e0c413db530b22a21475b14330233f9d540716eaeb470b1",
    "row_schema.json": "95148b078d365c67f6801ca45f30fd1a60146b7a67f58f1738c4e667e07219b6",
    "coupled_decode.py": "abb0710ccaae41c3d23902c502894518ca3b794be4c29720cfd1a08d561f9ef6",
}


def verified_blob(name, checkout=None):
    if name not in HASHES:
        raise ValueError(f"Unknown retired source member {name}")
    external = checkout or os.environ.get("OPH_RECIPROCAL_HISTORY_CHECKOUT")
    if external:
        data = (Path(external) / PREFIX / name).read_bytes()
    else:
        data = _git_blob(name)
    if sha256(data).hexdigest() != HASHES[name]:
        raise ValueError(f"Retired source member {name} differs from revision {REVISION}")
    return data


@lru_cache(maxsize=len(HASHES))
def _git_blob(name):
    git_path = (PREFIX / name).as_posix()
    result = subprocess.run(["git", "-C", REPOSITORY, "show", f"{REVISION}:{git_path}"], capture_output=True)
    if result.returncode:
        raise FileNotFoundError(
            f"Historical replay requires Git object {REVISION}:{git_path}. "
            "For a shallow checkout set OPH_RECIPROCAL_HISTORY_CHECKOUT to a checkout of that revision."
        )
    return result.stdout


def stage_sources(scratch, checkout=None):
    """Place authenticated C++ input and its header together in the caller's temporary run directory."""
    folder = Path(scratch) / "historical-coupled-v2"
    folder.mkdir(exist_ok=True)
    for name in ("coupled_run.cpp", "boundary_closure.hpp"):
        (folder / name).write_bytes(verified_blob(name, checkout))
    return folder

RUN_HASHES = {
    "level8-observer0.json": "ac2f92694725b6984fb5dd0d2501dd69b7c7fa34884ce043fe75f093d92628f9",
    "level8-observer0-route.txt.gz": "34e2fe2b2a9dffd35b42cd65603dfe8de3e0e876be1d270230f0868dc6847d21",
    "level8-observer0-journal.npz": "bee8b91a9d79a601788720279e46e80fd1056947d67f857588ec404fe89b3aca",
    "level8-observer0-clock.json": "2d12354b397ec314864a55748c8b4d8e205b35441a8211ef09283be856c366de",
    "level4-seed2026120113.npz": "ec194900cf8e45500cd22b701a0bf1a1ba6ac27989130995a68ccf48c2b6acf6",
    "level3-seed2026120113.npz": "9a8b11adcfbc3c3e37992c2527a1254704c2e56979920cb9204c484160116a26",
    "level202-r3000/level202-central-route.txt.gz": "af8111376a20644e0f4e99400a247dd9e32fa1cb0cf88f8316f2266a9e4dbdf2",
    "level202-r3000/level202-central-journal.npz": "678481eca82ea952d3d9fc9c170af75d252f8dd8d711c2205dca4f3813f22318",
    "level202-central.json": "1aaf8f87b781a5b9957082f2ae2c6a6d93e1ca40cb7d222816d281f7b6fb74c1",
    "level202-central-route.txt.gz": "0b90a4c270303cb811ff765be56dec4bd965f1796fe6f8db47c79cb8ca595c08",
    "level202-central-journal.npz": "17f9af9e78aa88b39f36c959d5cb8cc9c03ea14948d8ddb1e407eda6ee744350",
    "level2-seed2026120113.npz": "69e22fb5a43ade527d50ef049176284fe7d72ec076d74e8d7603874f1a3762e1",
    "level13-observer0.json": "108cd8cdc9521384061edb80f0bf60aa06794a97d9f79457ce4fe825ad754d82",
    "level13-material-identity.json": "c727c9448691c436977623859f26af357d9dc4b10240fb2cfd160d21027393ad",
    "level13-all-observers-prefix.json": "bcc95473bc7ecb03f80a0317a5e0c1d66eb345016fc9e901d04a3fe6808bacad",
    "level10-observer0-route.txt.gz": "8ad7b6d319784ea50d085e31d8c6b582afefd7dd751d4260f54070aac8afcdcd",
    "level10-observer0-journal.npz": "10686aed822a5a28d4b5c8a17cba049524f121d55e83e769d2687f457dcb0f1b",
    "level10-all-observers-prefix.json": "8d2647a422bb5d74920ce85626149ddd656946b77e3830521075577a75f289d3",
    "manifest.json": "cd9bdf8c9a494c056c9e828a1214dee6f369e1192a0e8839ae048c1a85dc4c45",
    "level1-seed2026120113.npz": "574d16d4b8dc1f89248b13d1d0348984a85098cab3195fd626b2b6affb014fd0",
    "level10-observer0.json": "3cd51f38bf94f75f4e1ec7199b187a91ba78e8b859fd606342e4b2baa05b3c6c",
    "level202-r3000/level202-central.json": "7b0cb2fbf44bc06bb86ce64ee9fb8cf8f8695e40c7859d21940c919c6df0f1ac",
}


@lru_cache(maxsize=len(RUN_HASHES))
def archived_run_bytes(name):
    """Read a named pre-electric measurement from its audited immutable source revision."""
    if name not in RUN_HASHES:
        raise ValueError(f"Unregistered historical run artifact {name}")
    relative = PREFIX.parent / "runs" / name
    external = os.environ.get("OPH_RECIPROCAL_HISTORY_CHECKOUT")
    if external:
        data = (Path(external) / relative).read_bytes()
    else:
        result = subprocess.run(["git", "-C", REPOSITORY, "show", f"{REVISION}:{relative.as_posix()}"],
                                capture_output=True)
        if result.returncode:
            raise FileNotFoundError(f"Historical measurement requires {REVISION}:{relative}. "
                                    "Point OPH_RECIPROCAL_HISTORY_CHECKOUT to the archived checkout.")
        data = result.stdout
    if sha256(data).hexdigest() != RUN_HASHES[name]:
        raise ValueError(f"Historical observation {name} differs from its registered SHA-256")
    return data


@lru_cache(maxsize=1)
def archived_decoder():
    """Load the authenticated decoder together with its original row schema."""
    import json
    namespace = {}
    code = compile(verified_blob("coupled_decode.py"), "<pinned coupled-v2 decoder>", "exec")
    exec(code, namespace)
    return namespace["decode_record"], json.loads(verified_blob("row_schema.json"))


@lru_cache(maxsize=1)
def _run_scratch():
    from tempfile import TemporaryDirectory
    return TemporaryDirectory(prefix="oph-pre-electric-run-")


@lru_cache(maxsize=len(RUN_HASHES))
def archived_run_path(name):
    """Stage one authenticated historical data file for libraries that require a path."""
    data = archived_run_bytes(name)
    path = Path(_run_scratch().name) / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    if name.endswith(".npz") and "-seed" in name:
        archived_run_path("manifest.json")
    if name.endswith("central.json"):
        # The journal reader resolves its companion file relative to this receipt.
        import json
        relative = Path(name).parent / json.loads(data)["journal"]
        archived_run_path(relative.as_posix())
    return path
