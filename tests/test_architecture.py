import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_analysis_code_does_not_depend_on_the_app() -> None:
    """fla_pipeline must stay usable from scripts, without Streamlit or Plotly."""
    script = """
import importlib, pkgutil, sys
import fla_pipeline
for module in pkgutil.walk_packages(fla_pipeline.__path__, "fla_pipeline."):
    importlib.import_module(module.name)
print(sorted({"streamlit", "plotly", "interface"} & set(sys.modules)))
"""
    result = subprocess.run(
        [sys.executable, "-c", script],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=True,
    )
    assert result.stdout.strip() == "[]"
