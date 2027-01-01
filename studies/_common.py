"""Shared setup so every study runs from anywhere: `python studies/0X_....py`."""
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
OUT = ROOT / "figures"
OUT.mkdir(exist_ok=True)
