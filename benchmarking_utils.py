"""Shared utilities for the benchmarking pipeline."""
from __future__ import annotations

import subprocess
from pathlib import Path
from typing import Iterable, Sequence

from colorama import Fore, Style


def as_dir(path: str | Path) -> Path:
    """Return a Path and create it as a directory."""
    p = Path(path)
    p.mkdir(parents=True, exist_ok=True)
    return p


def ensure_trailing_path(path: str | Path) -> Path:
    """Normalize a user-supplied path without requiring a trailing slash."""
    return Path(path)


def pdb_ids(directory: str | Path) -> list[str]:
    """Return sorted PDB identifiers for *.pdb files directly under directory."""
    directory = Path(directory)
    if not directory.is_dir():
        raise FileNotFoundError(f"Input directory does not exist: {directory}")
    return sorted(p.stem for p in directory.iterdir() if p.is_file() and p.suffix.lower() == ".pdb")


def run_command(args: Sequence[str | Path], *, cwd: str | Path | None = None) -> str:
    """Run an external command safely and return stdout.

    Raises RuntimeError with stderr attached when the command fails.
    """
    cmd = [str(a) for a in args]
    completed = subprocess.run(
        cmd,
        cwd=str(cwd) if cwd is not None else None,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        check=False,
    )
    if completed.returncode != 0:
        raise RuntimeError(
            "Command failed with exit code "
            f"{completed.returncode}: {' '.join(cmd)}\n{completed.stderr.strip()}"
        )
    return completed.stdout


def announce(message: str) -> None:
    print("*" * 80)
    print(Fore.GREEN + message + Style.RESET_ALL)


def done() -> None:
    pass


def progress_bar(iterable, description: str, total: int | None = None):
    """Return a tqdm progress iterator when tqdm is installed.

    Falls back to the original iterable if tqdm is unavailable.
    """
    try:
        from tqdm import tqdm
        return tqdm(iterable, desc=description, total=total, unit="item")
    except ImportError:
        print(description)
        return iterable
