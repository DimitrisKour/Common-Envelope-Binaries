"""Locate the checkout's data, including when using a non-editable installation."""
import os
from pathlib import Path


def data_directory():
    override = os.environ.get("CE_DATA_DIR")
    if override:
        return Path(override).expanduser().resolve()
    checkout = Path(__file__).resolve().parents[2] / "data"
    if (checkout / "lisasens.txt").is_file():
        return checkout
    for parent in (Path.cwd(), *Path.cwd().parents):
        if (parent / "data" / "lisasens.txt").is_file():
            return parent / "data"
    return checkout


DATA_DIR = data_directory()
MESA_DIR = DATA_DIR / "mesa"
LISA_NOISE = DATA_DIR / "lisasens.txt"
