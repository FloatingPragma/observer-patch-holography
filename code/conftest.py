"""Let each program's tests import the modules beside it.

The folders under ``code/`` are namespace packages, so pytest does not put a
test file's own folder on ``sys.path``. Each test file imports its program by
bare name (``import level202_chronometers``). Before a test module is imported,
its folder goes first on the path, and a module of the same name cached from
another folder is dropped, so two programs that both call a module
``measure.py`` do not see each other's.
"""

from __future__ import annotations

import sys
from pathlib import Path


def _own_folder_first(folder: Path) -> None:
    text = str(folder)
    if text in sys.path:
        sys.path.remove(text)
    sys.path.insert(0, text)
    for sibling in folder.glob("*.py"):
        cached = sys.modules.get(sibling.stem)
        origin = getattr(cached, "__file__", None)
        if cached is not None and origin and Path(origin).resolve().parent != folder:
            del sys.modules[sibling.stem]


def pytest_pycollect_makemodule(module_path, parent):
    _own_folder_first(Path(module_path).resolve().parent)
    return None
