"""Composition-search CLI options shared by the size and runtime experiments."""
from itertools import product
import argparse

COUNT_DEFAULTS = {
    "composition-orbit-rounds": 0,
    "composition-orbit-min-gain": 1,
    "composition-orbit-patience": 3,
    "composition-orbit-random-seed": 923407,
    "composition-orbit-pair-visits": 0,
    "composition-orbit-seed-terms": 65536,
    "composition-orbit-seed-basis": 0,
    "composition-orbit-time-limit-ms": 0,
    "composition-orbit-product-terms": 65536,
    "composition-nilpotent-rounds": 0,
    "composition-certificate-visits": 262144,
    "composition-nilpotent-seeds": 128,
    "composition-nilpotent-pair-visits": 524288,
    "composition-nilpotent-seed-terms": 256,
    "composition-nilpotent-product-terms": 65536,
}

# Archived certificate-only replays must retain the recorded six-control policy.
HISTORICAL_COUNT_DEFAULTS = dict(COUNT_DEFAULTS, **{
    "composition-nilpotent-products": 262144,
    "composition-nilpotent-seed-basis": 64,
})

COUNT_NAMES = {"composition-orbit-" + suffix: "broad-action-" + suffix
               for suffix in ("rounds", "min-gain", "patience", "random-seed", "pair-visits",
                              "seed-terms", "seed-basis", "time-limit-ms", "product-terms")}
COUNT_NAMES.update({"composition-nilpotent-rounds": "nilpotent-product-rounds",
                    "composition-certificate-visits": "nilpotent-certificate-visits",
                    "composition-nilpotent-seeds": "structured-action-trials",
                    "composition-nilpotent-seed-terms": "structured-action-seed-terms",
                    "composition-nilpotent-pair-visits": "composition-pair-visits",
                    "composition-nilpotent-product-terms": "composition-product-terms"})

STAGE_ALIASES = {"composition-certificates": "nilpotent-certificates",
                 "composition-lowering": "nilpotent-products",
                 "composition-seeds": "structured-action-generators",
                 "complement-orbit-generators": "broad-action-generators"}
STAGE_SWITCHES = tuple(STAGE_ALIASES.values())


def nonnegative_count(value):
    if not value.isascii() or not value.isdecimal() or int(value) > 2**64 - 1:
        raise ValueError("Expected a nonnegative 64-bit integer")
    return int(value)


def add_generator_arguments(parser, *, rounds=None, modes=None, defaults=None, skip_switches=()):
    skip_switches = {STAGE_ALIASES.get(name, name) for name in skip_switches}
    for name in STAGE_SWITCHES:
        if name in skip_switches:
            continue
        alias = next(old for old, current in STAGE_ALIASES.items() if current == name)
        parser.add_argument("--" + name, "--" + alias, dest=name.replace("-", "_"),
                            action=argparse.BooleanOptionalAction, default=None,
                            help="Override this composition stage; zero work budgets always disable it")
    parser.add_argument("--scaled-seeds", action=argparse.BooleanOptionalAction, default=True,
                        help="Scale seed-search budgets with dim Q (default: on); disable for absolute count limits")
    for name, default in COUNT_DEFAULTS.items():
        default = (defaults or {}).get(name, default)
        settings = dict(type=nonnegative_count, default=default,
                        help=f"Composition search count (default: {default})")
        if name == "composition-orbit-rounds" and rounds is not None:
            settings.update(nargs="+", default=rounds, help="Orbit round limits to compare (default: 3 6 12)")
        parser.add_argument("--" + COUNT_NAMES[name], "--" + name, dest=name.replace("-", "_"), **settings)
    settings = dict(choices=("sum", "random", "hybrid"), default="hybrid",
                    help="Orbit seeds: all remaining maps, random half-subsets, or alternating broad/random")
    if modes is not None:
        settings.update(nargs="+", default=modes)
    parser.add_argument("--broad-action-seed-mode", "--composition-orbit-seed-mode", dest="composition_orbit_seed_mode", **settings)


def generator_settings(args):
    return {**{name: getattr(args, name.replace("-", "_"))
               for name in (*COUNT_DEFAULTS, "composition-orbit-seed-mode")},
            "scaled-seeds": int(args.scaled_seeds),
            **{name: int(getattr(args, name.replace("-", "_"))) for name in STAGE_SWITCHES
               if getattr(args, name.replace("-", "_"), None) is not None}}


def generator_sweep(args):
    settings = generator_settings(args)
    rounds = settings["composition-orbit-rounds"]
    modes = settings["composition-orbit-seed-mode"]
    return {f"generators-{mode}-{count}": dict(settings, **{
                "composition-orbit-rounds": count, "composition-orbit-seed-mode": mode})
            for mode, count in product(dict.fromkeys(modes), dict.fromkeys(rounds))}


def generator_flags(settings, *, supports_scaling=True):
    settings = {STAGE_ALIASES.get(name, name): value for name, value in settings.items()}
    # Older benchmark workers do not know the new optional zero-default caps.
    optional = {"composition-orbit-seed-basis", "composition-orbit-time-limit-ms"}
    flags = [f"--{name}={value}" for name, value in settings.items()
             if name not in (*STAGE_SWITCHES, "scaled-seeds") and (name not in optional or value)]
    # Apply stage overrides after counts: positive round counts otherwise enable searches.
    flags.extend("--" + ("" if settings[name] else "no-") + name
                 for name in STAGE_SWITCHES if name in settings)
    if supports_scaling and not settings.get("scaled-seeds", True):
        flags.append("--no-scaled-seeds")
    return flags
