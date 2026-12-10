"""Read self-describing run outputs and original thesis orbit dictionaries."""
import json
from pathlib import Path
import pickle
import tempfile

import numpy as np

from .catalogue import ARCHIVES, CASES, PROFILES, load_star

FIELDS = ("t", "r", "phi", "vr", "vphi")


def save_orbit(path, arrays, metadata):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as stream:
        temporary = Path(stream.name)
    try:
        with temporary.open("wb") as stream:
            np.savez_compressed(stream, metadata=json.dumps(metadata), **dict(zip(FIELDS, arrays)))
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def read_orbit(path):
    path = Path(path)
    if path.suffix == ".npz":
        with np.load(path, allow_pickle=False) as data:
            return tuple(data[key] for key in FIELDS), json.loads(str(data["metadata"]))

    archive = "/".join(path.parts[-2:])
    if "results/" + archive in ARCHIVES:
        archive = "results/" + archive
    if archive not in ARCHIVES:
        raise ValueError(f"Unknown archive {archive}. Supply a catalogue pickle or a runner .npz.")
    name, solver = ARCHIVES[archive]
    case = CASES[name]
    with path.open("rb") as stream:
        if stream.read(40).startswith(b"version https://git-lfs.github.com/"):
            raise ValueError(f"{path} is a Git LFS pointer. Run git lfs pull to retrieve the orbit.")
        stream.seek(0)
        data = pickle.load(stream)  # Original dictionaries from the trusted thesis repository.
    arrays = tuple(np.asarray(data[f"{key}_{solver.upper()}"]) for key in FIELDS)
    star = load_star(case.model)
    return arrays, {"case": name, "solver": solver, "m1": star[1], "m2": case.companion_mass,
                    "radius": star[2], "profile": PROFILES[case.model]["profile"]}
