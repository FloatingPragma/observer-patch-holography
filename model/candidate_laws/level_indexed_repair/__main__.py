"""Run the candidate from the repository root with python -m."""

from .run import main

if __name__ == "__main__":
    try:
        main()
    except BrokenPipeError:
        pass
