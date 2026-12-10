"""Named stellar profiles, integration settings, and archived trajectories."""
import csv
from dataclasses import dataclass
from pathlib import Path

from .internal_structure import load_profile_files
from .paths import MESA_DIR


def _rows(name):
    with Path(__file__).with_name(name).open(newline="") as stream:
        return list(csv.DictReader(stream))


@dataclass(frozen=True)
class Case:
    name: str
    model: str
    tides: bool
    companion_mass: float
    drag: str
    start_depth: float
    eccentricity: float
    speed_factor: float
    periods: float
    h_outer: float
    h_middle: float
    h_inner: float
    outer_threshold: str
    inner_threshold: float
    stop_radii: float
    add_core: bool
    companion_radius: float | None

    @classmethod
    def from_row(cls, row):
        fields = dict(row)
        name = fields.pop("case")
        for key in ("tides", "add_core"):
            fields[key] = bool(int(fields[key]))
        for key in ("companion_mass", "start_depth", "eccentricity", "speed_factor",
                    "periods", "h_outer", "h_middle", "h_inner", "inner_threshold", "stop_radii"):
            fields[key] = float(fields[key])
        fields["companion_radius"] = float(fields["companion_radius"]) if fields["companion_radius"] else None
        return cls(name=name, **fields)

    def outer_radius(self, radius):
        if self.outer_threshold == "R1":
            return radius
        if self.outer_threshold == "R1 - 0.2":
            return radius - 0.2
        return float(self.outer_threshold)


CASES = {row["case"]: Case.from_row(row) for row in _rows("cases.csv")}
PROFILES = {row["model"]: row for row in _rows("profiles.csv")}
ARCHIVES = {row["path"]: (row["case"], row["solver"]) for row in _rows("archives.csv")}


def load_profile(model, mesa_dir=MESA_DIR, *, grid="mesa"):
    preset = PROFILES[model]
    directory = Path(mesa_dir) / preset["directory"]
    number = int(Path(preset["profile"]).stem.removeprefix("profile"))
    with (directory / "profiles.index").open() as stream:
        next(stream)
        matches = [int(cols[0]) for line in stream if (cols := line.split()) and int(cols[2]) == number]
    if len(matches) != 1:
        raise ValueError(f"{directory}/profiles.index: expected one entry for profile {number}")
    return load_profile_files(directory / "trimmed_history.data", directory / preset["profile"],
                              expected_model=matches[0], grid=grid)


def load_star(model, mesa_dir=MESA_DIR):
    return load_profile(model, mesa_dir).values
