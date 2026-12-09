"""Allow ``python -m genoqc`` as well as the installed console script."""

from genoqc.cli import main

if __name__ == "__main__":
    raise SystemExit(main())
