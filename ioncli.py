"""Compatibility entry point for pre-0.2 invocations."""

from ioncli.cli import main

if __name__ == "__main__":
    raise SystemExit(main())
