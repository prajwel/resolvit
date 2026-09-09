import argparse

from .resolvit import (
    process_observation,
    DEFAULT_BIN_SIZE,
    DEFAULT_MIN_EVENTS_AFTER_BKG,
    __version__,
)


def main():

    parser = argparse.ArgumentParser(
        prog="resolvit",
        description=(
            "Improve the PSF of UVIT Level2 event lists and "
            "generate Resolvit data products."
        ),
    )

    parser.add_argument(
        "observation_dir",
        help="Path to UVIT Level2 observation directory",
    )

    parser.add_argument(
        "--version",
        action="version",
        version=f"%(prog)s {__version__}",
    )

    parser.add_argument(
        "--bin-size",
        type=float,
        default=DEFAULT_BIN_SIZE,
        metavar="SECONDS",
        help=(f"Time bin size in seconds (default: {DEFAULT_BIN_SIZE})"),
    )

    parser.add_argument(
        "--min-events-after-bkg",
        type=int,
        default=DEFAULT_MIN_EVENTS_AFTER_BKG,
        metavar="EVENTS",
        help=(
            "Minimum number of events remaining after background removal "
            f"required for a bin (default: {DEFAULT_MIN_EVENTS_AFTER_BKG})"
        ),
    )

    args = parser.parse_args()

    process_observation(
        args.observation_dir,
        bin_size=args.bin_size,
        min_events_after_bkg=args.min_events_after_bkg,
    )


if __name__ == "__main__":
    main()
