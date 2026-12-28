"""Use the reference law's release verifier for the package entry point."""

from .laws import NAME as NAME


def run(argv=None):
    from ..candidate_laws.level_indexed_repair import verify

    verify.main(argv, prog="python -m model")
    print("Level-indexed repair matched the released records. The final law remains open.")
    return 0
