"""Run one original simulation case and save its trajectory."""
import argparse
import math
from dataclasses import asdict, replace
from pathlib import Path

from common_envelope.catalogue import CASES, load_profile
from common_envelope.inspiral import integrate
from common_envelope.endpoints import stopping_condition
from common_envelope.orbits import save_orbit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=CASES, default="ms1")
    parser.add_argument("--solver", choices=("dp", "rkf"), default="dp")
    parser.add_argument("--backend", choices=("python", "cython"), default="python")
    parser.add_argument("--stop-rule", choices=("auto", "roche", "contact", "thesis"), default="auto",
                        help="Giant core/companion Roche overflow, geometric contact, or historical cutoff")
    parser.add_argument("--profile-grid", choices=("mesa", "thesis"), default="mesa",
                        help="Cell-centered thermodynamics or historical outer-face assignment")
    parser.add_argument("--sound-speed", choices=("mesa", "thesis"), default="thesis",
                        help="Adiabatic MESA EOS or original ideal-gas prescription")
    parser.add_argument("--require-endpoint", action="store_true",
                        help="Reject initial overlaps or time-limited runs in production batches")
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
    profile = load_profile(case.model, grid=args.profile_grid)
    star = profile.values
    endpoint = stopping_condition(case, star, args.stop_rule)
    if args.require_endpoint and endpoint.rule == "thesis":
        parser.error("--require-endpoint requires a localized endpoint rule")
    orbit = integrate(case, star, args.solver, args.backend, args.max_days,
                      stop_rule=args.stop_rule,
                      sound_speed=profile.sound_speed if args.sound_speed == "mesa" else None)
    if orbit[1][0] <= endpoint.separation:
        reason = "initial_overlap"
    elif orbit[1][-1] == endpoint.separation:
        reason = endpoint.event
    elif endpoint.rule == "thesis":
        reason = "legacy_last_accepted_step"
    else:
        reason = "time_limit"
    if args.require_endpoint and reason != endpoint.event:
        raise RuntimeError(f"{case.name}: {reason} before {endpoint.event}")
    metadata = dict(case=case.name, solver=args.solver, backend=args.backend, m1=star[1],
                    m2=case.companion_mass, radius=star[2], **profile.metadata,
                    core_mass=star[3], core_radius=star[4], sound_speed=args.sound_speed,
                    endpoint=asdict(endpoint), termination=reason,
                    max_days=args.max_days, settings=asdict(case))
    save_orbit(output, orbit, metadata)
    print(f"{output}: {reason}, {len(orbit[0])} samples, final t={orbit[0][-1]:.9g} d, r={orbit[1][-1]:.9g} Rsun")


if __name__ == "__main__":
    main()
