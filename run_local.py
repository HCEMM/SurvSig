"""Start Remastered from its own Python environment."""

import argparse
import os
import subprocess
from pathlib import Path

PROJECT = Path(__file__).resolve().parent


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--python", type=Path, default=PROJECT / ".venv/bin/python",
        help="Python interpreter with the Remastered requirements installed",
    )
    parser.add_argument("--port", type=int, default=8501, help="Local port")
    parser.add_argument("--max-samples", type=int,
                        help="Maximum selected samples (default 10205, 0 removes only the sample cap)")
    args = parser.parse_args()
    python = args.python.expanduser().absolute()
    if not python.is_file():
        parser.exit(1, "Set up the Remastered environment as described in README.md.\n")

    command = [
        str(python), "-E", "-s", "-B", "-m", "streamlit", "run", str(PROJECT / "app.py"),
        "--server.address", "127.0.0.1", "--server.port", str(args.port),
        "--server.headless", "true",
    ]
    env = os.environ.copy()
    if args.max_samples is not None:
        if args.max_samples < 0:
            parser.error("--max-samples must be zero or a positive integer")
        env["SURVSIG_MAX_SAMPLES"] = str(args.max_samples)
    work_dir = PROJECT / Path(env.get("SURVSIG_WORK_DIR", PROJECT)).expanduser()
    numba_cache = env.get("NUMBA_CACHE_DIR", ".numba_cache")
    if numba_cache:
        env["NUMBA_CACHE_DIR"] = str((work_dir / Path(numba_cache).expanduser()).resolve())
    try:
        return subprocess.call(command, cwd=PROJECT, env=env)
    except OSError as exc:
        parser.exit(1, f"Could not start SurvSig Remastered: {exc}\n")


if __name__ == "__main__":
    raise SystemExit(main())
