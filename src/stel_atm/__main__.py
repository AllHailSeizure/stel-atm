"""Allow python -m stel_atm independently of the console entry point."""
from .cli import main

if __name__ == "__main__":
    raise SystemExit(main())
