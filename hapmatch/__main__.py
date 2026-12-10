"""Allow `python -m hapmatch`."""

import sys

from hapmatch.cli import main

if __name__ == "__main__":
    sys.exit(main())
