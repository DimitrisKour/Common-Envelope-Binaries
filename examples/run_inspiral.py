"""Run one original simulation case and save its trajectory."""
import argparse
import math
from dataclasses import asdict, replace
from pathlib import Path

from common_envelope.catalogue import CASES, PROFILES, load_star
from common_envelope.inspiral import integrate
from common_envelope.orbits import save_orbit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=CASES, default="ms1")
    parser.add_argument("--solver", choices=("dp", "rkf"), default="dp")
    parser.add_argument("--backend", choices=("python", "cython"), default="python")
    parser.add_argument("--max-days", type=float, help="Shorten the integration for a trial run")
    parser.add_argument("--companion-mass", type=float, help="Override the case mass in solar masses")
    parser.add_argument("--output", type=Path, help="Destination .npz file")
    args = parser.parse_args()
    case = CASES[args.case]
    if args.companion_mass is not None:
        if not math.isfinite(args.companion_mass) or args.companion_mass <= 0:
            parser.error("Companion mass must be finite and positive.")
        case = replace(case, companion_mass=args.companion_mass)
    output = args.output or Path("runs") / f"{case.name}-{args.solver}-{args.backend}.npz"
    if output.suffix != ".npz":
        parser.error("--output must end in .npz")
    star = load_star(case.model)
    orbit = integrate(case, star, args.solver, args.backend, args.max_days)
    metadata = dict(case=case.name, solver=args.solver, backend=args.backend, m1=star[1],
                    m2=case.companion_mass, radius=star[2], profile=PROFILES[case.model]["profile"],
                    history_index=int(PROFILES[case.model]["history_index"]),
                    max_days=args.max_days, settings=asdict(case))
    save_orbit(output, orbit, metadata)
    print(f"{output}: {len(orbit[0])} samples, final t={orbit[0][-1]:.9g} d, r={orbit[1][-1]:.9g} Rsun")


if __name__ == "__main__":
    main()
