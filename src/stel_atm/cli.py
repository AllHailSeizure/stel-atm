"""Command-line entry point for the standalone grey atmosphere."""
import argparse
import sys

from .atmosphere import read_json, solve_atmosphere, validate_profile, write_profile
from .surface_boundary import read_surface_request
from .surface_response import solve_surface_response
from .surface_verify import read_surface_response, write_surface_response


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(prog="stel-atm")
    sub = parser.add_subparsers(dest="command", required=True)
    solve = sub.add_parser("solve", help="solve a strict grey JSON configuration")
    solve.add_argument("--config", required=True)
    solve.add_argument("--output", required=True)
    verify = sub.add_parser("verify", help="check portable profile integrity and replay")
    verify.add_argument("--profile", required=True)
    surface_solve = sub.add_parser(
        "solve-surface-v1", help="solve and verify a sealed v1 matching-surface request")
    surface_solve.add_argument("--request", required=True)
    surface_solve.add_argument("--output", required=True)
    surface_verify = sub.add_parser(
        "verify-surface-v1", help="verify a v1 response against the separately retained request")
    surface_verify.add_argument("--request", required=True)
    surface_verify.add_argument("--response", required=True)
    args = parser.parse_args(argv)
    try:
        if args.command == "solve":
            result = solve_atmosphere(read_json(args.config))
            write_profile(args.output, result)
        elif args.command == "verify":
            validate_profile(read_json(args.profile))
            print("Verified grey reference profile")
        elif args.command == "solve-surface-v1":
            request = read_surface_request(args.request)
            result = solve_surface_response(request)
            write_surface_response(args.output, result, request=request)
        else:  # verify-surface-v1
            request = read_surface_request(args.request)
            read_surface_response(args.response, request=request)
            print("Verified manufactured matching-surface response (v1)")
    except (OSError, ValueError, ArithmeticError, RecursionError) as exc:
        print(f"stel-atm: {exc}", file=sys.stderr)
        return 2
    return 0
