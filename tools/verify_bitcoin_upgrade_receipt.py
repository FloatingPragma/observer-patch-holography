"""Check the Bitcoin proofs of the frozen predictions offline.

Each folder ``evidence/custody/bitcoin_upgrades_<date>`` holds completed copies of OpenTimestamps proofs and one
``upgrade_audit.json`` with the block headers they lead to. The check binds every completed proof to its original proof
and to the stamped file, and checks each header's hash, proof of work and Merkle root. Where the official client is
installed it replays every proof. The headers were read from two public explorers that agreed on the best chain. To check
a proof against your own Bitcoin node, run ``ots verify -f <file> <proof>``.
"""
from __future__ import annotations

import hashlib
import json
import re
import shutil
import subprocess
from datetime import datetime, timezone
from pathlib import Path

CUSTODY = Path(__file__).resolve().parents[1] / "evidence" / "custody"
ATTESTATION = re.compile(r"verify BitcoinBlockHeaderAttestation\((\d+)\)\s*\n\s*# Bitcoin block merkle root ([0-9a-f]{64})")
DETACHED_SHA256 = bytes.fromhex("004f70656e54696d657374616d7073000050726f6f6600bf89e2e884e8929401") + b"\x08"
BITCOIN_TAG = bytes.fromhex("0588960d73d71901")


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(f"Bitcoin proofs: {message}")


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_block(height: str, block: dict) -> None:
    header = bytes.fromhex(block["header_hex"])
    require(len(header) == 80, f"block {height}: a header has 80 bytes")
    hashed = hashlib.sha256(hashlib.sha256(header).digest()).digest()
    require(hashed[::-1].hex() == block["block_hash"], f"block {height}: hash")
    target = int.from_bytes(header[72:75], "little") << (8 * (header[75] - 3))
    require(int.from_bytes(hashed, "little") <= target, f"block {height}: proof of work")
    require(header[36:68][::-1].hex() == block["merkle_root"], f"block {height}: Merkle root")
    time = datetime.fromtimestamp(int.from_bytes(header[68:72], "little"), timezone.utc)
    require(time.strftime("%Y-%m-%dT%H:%M:%SZ") == block["block_time_utc"], f"block {height}: time")


def check_proof(item: dict, folder: Path, blocks: dict, client: str | None) -> None:
    name = item["original_proof"]
    original, completed = CUSTODY / name, CUSTODY / item["upgraded_proof"]
    stamped = CUSTODY / name.removesuffix(".ots")
    require(completed.is_relative_to(folder), f"{name}: completed proof outside its folder")
    for path, key in ((original, "original_proof_sha256"), (completed, "upgraded_proof_sha256"), (stamped, "artifact_sha256")):
        require(path.is_file() and digest(path) == item[key], f"{path.name}: missing or changed")
    data = completed.read_bytes()
    require(data.startswith(DETACHED_SHA256 + bytes.fromhex(item["artifact_sha256"])), f"{name}: proof of another file")
    require(BITCOIN_TAG in data, f"{name}: no Bitcoin attestation")
    require(blocks[str(item["height"])]["merkle_root"] == item["merkle_root"], f"{name}: block")
    if client:
        info = subprocess.run([client, "info", str(completed)], capture_output=True, text=True)
        roots = [(int(height), root) for height, root in ATTESTATION.findall(info.stdout)]
        require(bool(roots) and min(roots) == (item["height"], item["merkle_root"]), f"{name}: replay")


def verify(custody: Path = CUSTODY) -> dict:
    """The proofs and blocks of every receipt, all checked."""
    client = shutil.which("ots")
    if client and subprocess.run([client, "--version"], capture_output=True).returncode:
        client = None
    proofs, blocks = [], {}
    for receipt in sorted(custody.glob("bitcoin_upgrades_*/upgrade_audit.json")):
        audit = json.loads(receipt.read_text(encoding="utf-8"))
        for height, block in audit["blocks"].items():
            check_block(height, block)
        require({str(item["height"]) for item in audit["proofs"]} == set(audit["blocks"]), f"{receipt.parent.name}: blocks")
        for item in audit["proofs"]:
            check_proof(item, receipt.parent, audit["blocks"], client)
        proofs += audit["proofs"]
        blocks |= audit["blocks"]
    stamped = {item["original_proof"] for item in proofs}
    require(len(stamped) == len(proofs), "a proof is listed twice")
    return {"proofs": proofs, "blocks": blocks, "replayed": bool(client)}


if __name__ == "__main__":
    result = verify()
    print(f"{len(result['proofs'])} Bitcoin proofs agree with {len(result['blocks'])} block headers"
          + (", each replayed" if result["replayed"] else ""))
