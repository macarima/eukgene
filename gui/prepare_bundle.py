"""Collect what the installer ships: the workflow and the Windows tools.

  python gui/prepare_bundle.py TOOLS_DIR
"""
import shutil
import sys
from pathlib import Path

repo = Path(__file__).resolve().parent.parent
bundle = repo / "gui" / "src-tauri" / "bundle"
shutil.rmtree(bundle, ignore_errors=True)
pipeline = bundle / "pipeline"
skip = shutil.ignore_patterns("__pycache__", "*.pyc", "native")
for name in ("workflow", "config", "resources", "windows"):
    shutil.copytree(repo / name, pipeline / name, ignore=skip)
shutil.copytree(repo / "licenses", bundle / "licenses")
for name in ("LICENSE", "THIRD_PARTY_LICENSES.md"):
    shutil.copy2(repo / name, bundle / name)
tools = bundle / "tools"
tools.mkdir()
for exe in Path(sys.argv[1]).glob("*.exe"):
    if exe.stem != "Red":  # no licence to redistribute it, see THIRD_PARTY_LICENSES.md
        shutil.copy2(exe, tools)
shutil.copytree(Path(sys.argv[1]) / "config", tools / "config")  # of AUGUSTUS
if not any(tools.glob("*.exe")):
    sys.exit(f"no .exe files in {sys.argv[1]}")
