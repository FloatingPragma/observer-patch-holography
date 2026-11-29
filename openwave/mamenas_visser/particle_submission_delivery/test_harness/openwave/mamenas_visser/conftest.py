"""Collect byte-verified staged tests under their original Python package names."""
import importlib
import importlib.util
import json
import sys
from functools import cache
from pathlib import Path

import pytest

STAGING = Path(__file__).resolve().parent
REPO = STAGING.parents[1]
# These sealed archives retain relative imports into the original law package.
STAGED_SOURCES = {
    STAGING / "row_09_native_energy_transfer" / "payload": STAGING / "row_09_native_energy_transfer",
    **{manifest.parent: manifest.parent for manifest in STAGING.glob("*/SOURCE_MAP.json")
       if (manifest.parent / "evidence").is_dir()},
}


@cache
def verified_modules(base, packet):
    source_map = json.loads((packet / "SOURCE_MAP.json").read_text())
    modules = {}
    # Some packets record dependency checksums beside the evidence path map.
    for relative, source in source_map.get("evidence", source_map).items():
        staged = base / relative
        if staged.suffix != ".py" or not staged.name.startswith("test_"):
            continue
        if (REPO / source).read_bytes() != staged.read_bytes():
            raise pytest.UsageError(f"{staged.relative_to(STAGING)} differs from its recorded source")
        modules[staged] = ".".join(Path(source).with_suffix("").parts)
    return modules


class PacketHeadlineModule(pytest.Module):
    """Keep a standalone packet's absolute import bound to its own reader."""

    def _getobj(self):
        with pytest.MonkeyPatch.context() as context:
            context.syspath_prepend(str(self.path.parent))
            spec = importlib.util.spec_from_file_location("headline", self.path.with_name("headline.py"))
            reader = importlib.util.module_from_spec(spec)
            context.setitem(sys.modules, "headline", reader)
            spec.loader.exec_module(reader)
            qualified = ".".join(self.path.relative_to(REPO).with_suffix("").parts)
            return importlib.import_module(qualified)


class StagedSourceModule(pytest.Module):
    def _getobj(self):
        return importlib.import_module(self.source_module)


def pytest_pycollect_makemodule(module_path, parent):
    if module_path.name == "test_headline.py" and module_path.with_name("headline.py").is_file():
        return PacketHeadlineModule.from_parent(parent, path=module_path)
    for base, packet in STAGED_SOURCES.items():
        if module_path.is_relative_to(base):
            qualified = verified_modules(base, packet).get(module_path)
            if qualified is not None:
                node = StagedSourceModule.from_parent(parent, path=module_path)
                node.source_module = qualified
                return node
    return None
