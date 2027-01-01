"""Command-line entry point for the standalone grey atmosphere."""
import argparse
import sys

from .atmosphere import read_json, solve_atmosphere, validate_profile, write_profile


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(prog="stel-atm")
    sub = parser.add_subparsers(dest="command", required=True)
    solve = sub.add_parser("solve", help="solve a strict grey JSON configuration")
    solve.add_argument("--config", required=True)
    solve.add_argument("--output", required=True)
    verify = sub.add_parser("verify", help="check portable profile integrity and replay")
    verify.add_argument("--profile", required=True)
    args = parser.parse_args(argv)
    try:
        if args.command == "solve":
            result = solve_atmosphere(read_json(args.config))
            write_profile(args.output, result)
        else:
            validate_profile(read_json(args.profile))
            print("Verified grey reference profile")
    except (OSError, ValueError, ArithmeticError, RecursionError) as exc:
        print(f"stel-atm: {exc}", file=sys.stderr)
        return 2
    return 0
