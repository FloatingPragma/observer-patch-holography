"""Exercise custody and execution boundaries using disposable packet copies."""
import hashlib
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("package_verifier", ROOT / "verify_package.py")
verifier = importlib.util.module_from_spec(spec)
spec.loader.exec_module(verifier)
UPSTREAM = ROOT / "upstream/openwave/xperiments/m10_oph/research/scripts/m10_5/headline.py"


def freeze(root):
    paths = sorted(p for p in root.rglob("*") if p.is_file()
                   and p.relative_to(root).as_posix() not in verifier.EXTERNAL
                   and not any(x in ("__pycache__", ".pytest_cache") for x in p.parts)
                   and p.name != ".DS_Store")
    (root / "MANIFEST.sha256").write_text("".join(
        hashlib.sha256(p.read_bytes()).hexdigest() + "  " + p.relative_to(root).as_posix() + "\n"
        for p in paths))


class PackagingBoundaries(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="ow08-custody-")
        self.root = Path(self.temp.name) / "packet"
        shutil.copytree(ROOT, self.root, ignore=shutil.ignore_patterns(
            "__pycache__", ".pytest_cache", "PUBLICATION.json", "publication.bundle"))

    def tearDown(self):
        self.temp.cleanup()

    def upstream(self):
        return subprocess.run([sys.executable, "-I", "-B", str(UPSTREAM),
                               "--packet", str(self.root)], capture_output=True, text=True)

    def test_missing_input_rejected_without_recreation(self):
        target = self.root / "evidence/row_08/acceptance_controls/results.json"
        target.unlink()
        result = self.upstream()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Invalid evidence path", result.stderr)
        self.assertFalse(target.exists())

    def test_changed_data_rejected_even_with_new_payload_manifest(self):
        target = self.root / "evidence/row_08/acceptance_controls/results.json"
        target.write_bytes(target.read_bytes() + b"\n")
        freeze(self.root)
        result = self.upstream()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Scientific evidence changed", result.stderr)

    def test_changed_evidence_manifest_rejected(self):
        target = self.root / "EVIDENCE.sha256"
        target.write_bytes(target.read_bytes() + b"\n")
        freeze(self.root)
        result = self.upstream()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Different scientific evidence manifest", result.stderr)

    def test_input_packet_code_is_never_executed(self):
        (self.root / "reader_lib.py").write_text("raise RuntimeError('PACKET CODE EXECUTED')\n")
        freeze(self.root)
        result = self.upstream()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertNotIn("PACKET CODE EXECUTED", result.stderr)

    def test_unlisted_payload_rejected(self):
        (self.root / "unlisted.txt").write_text("undeclared attachment\n")
        with self.assertRaisesRegex(ValueError, "complete payload"):
            verifier.check(self.root, require_review=False)

    def test_second_row_award_rejected(self):
        target = self.root / "PIN_TRANSITION.json"
        data = json.loads(target.read_text())
        next(row for row in data["row_plan"] if row["id"] == "OW-09")["proposed_mark_if_accepted"] = "✅"
        target.write_text(json.dumps(data))
        freeze(self.root)
        with self.assertRaisesRegex(ValueError, "Unexpected proposed award"):
            verifier.check(self.root, require_review=False)


if __name__ == "__main__":
    unittest.main()
