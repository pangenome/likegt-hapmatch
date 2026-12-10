"""User-facing exception types.

All failures that the CLI reports as a diagnostic (rather than a traceback) derive from
`HapmatchError`; `cli.main` prints the message and exits with status 2.
"""


class HapmatchError(Exception):
    """Base class for errors reported to the user."""


class InputError(HapmatchError):
    """An input file or option violates the contract described in README.md."""


class ExternalToolError(HapmatchError):
    """A required external program (bcftools) is missing or unusable."""
