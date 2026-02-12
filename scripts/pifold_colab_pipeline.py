#!/usr/bin/env python3
"""Colab-friendly PiFold pipeline for AlphaFold PDB files.

This script automates:
1. (Optional) cloning and installing PiFold in the current environment.
2. Downloading AlphaFold PDB models for one or more UniProt accessions.
3. Running PiFold inverse folding/design on each downloaded structure.

It is designed for Google Colab, but works in any Linux environment with Python 3.9+.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, List, Optional
from urllib.error import HTTPError, URLError
from urllib.request import urlretrieve


ALPHAFOLD_PDB_TEMPLATE = "https://alphafold.ebi.ac.uk/files/AF-{uniprot}-F1-model_v4.pdb"


@dataclass
class RunResult:
    command: List[str]
    return_code: int
    stdout: str
    stderr: str


def run_command(command: List[str], cwd: Optional[Path] = None) -> RunResult:
    """Run command and capture output for logging/debugging."""
    process = subprocess.run(
        command,
        cwd=str(cwd) if cwd else None,
        check=False,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    return RunResult(
        command=command,
        return_code=process.returncode,
        stdout=process.stdout,
        stderr=process.stderr,
    )


def ensure_dir(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)


def install_pifold(repo_dir: Path, force_reinstall: bool = False) -> Path:
    """Clone PiFold and install requirements (best effort).

    Returns the local PiFold directory.
    """
    if repo_dir.exists() and force_reinstall:
        shutil.rmtree(repo_dir)

    if not repo_dir.exists():
        clone = run_command(["git", "clone", "https://github.com/A4Bio/PiFold.git", str(repo_dir)])
        if clone.return_code != 0:
            raise RuntimeError(
                "Failed to clone PiFold repository.\n"
                f"Command: {' '.join(clone.command)}\n{clone.stderr}"
            )

    requirements = repo_dir / "requirements.txt"
    if requirements.exists():
        install_reqs = run_command([sys.executable, "-m", "pip", "install", "-r", str(requirements)])
        if install_reqs.return_code != 0:
            raise RuntimeError(
                "Failed to install PiFold requirements.\n"
                f"Command: {' '.join(install_reqs.command)}\n{install_reqs.stderr}"
            )

    # install package itself if setup metadata exists
    if (repo_dir / "setup.py").exists() or (repo_dir / "pyproject.toml").exists():
        install_pkg = run_command([sys.executable, "-m", "pip", "install", "-e", str(repo_dir)])
        if install_pkg.return_code != 0:
            raise RuntimeError(
                "Failed to install PiFold package in editable mode.\n"
                f"Command: {' '.join(install_pkg.command)}\n{install_pkg.stderr}"
            )

    return repo_dir


def download_alphafold_pdb(uniprot_id: str, out_dir: Path) -> Path:
    """Download AlphaFold PDB for a UniProt accession."""
    ensure_dir(out_dir)
    url = ALPHAFOLD_PDB_TEMPLATE.format(uniprot=uniprot_id)
    out_path = out_dir / f"AF-{uniprot_id}-F1-model_v4.pdb"
    try:
        urlretrieve(url, out_path)
    except (HTTPError, URLError) as exc:
        raise RuntimeError(f"Failed to download {url}: {exc}") from exc
    return out_path


def discover_candidate_entrypoints(pifold_repo: Path) -> List[List[str]]:
    """Return likely PiFold inference commands.

    PiFold has had minor command naming differences across versions.
    We try known candidates and run the first one that succeeds.
    """
    candidates = [
        [sys.executable, "inference.py"],
        [sys.executable, "run_inference.py"],
        [sys.executable, "tools/inference.py"],
        [sys.executable, "src/inference.py"],
    ]
    existing = []
    for cmd in candidates:
        if (pifold_repo / cmd[1]).exists():
            existing.append(cmd)
    return existing


def run_pifold_on_structure(
    pifold_repo: Path,
    pdb_path: Path,
    output_dir: Path,
    num_samples: int = 8,
    temperature: float = 0.1,
    fixed_positions: Optional[str] = None,
) -> RunResult:
    """Run PiFold design on a single structure.

    `fixed_positions` can be a comma-separated list of residue indices
    to keep fixed (if supported by your PiFold version).
    """
    ensure_dir(output_dir)
    candidate_entrypoints = discover_candidate_entrypoints(pifold_repo)

    if not candidate_entrypoints:
        raise RuntimeError(
            "Could not find a known PiFold inference script in the cloned repository. "
            "Inspect the repo and update command assembly in this script."
        )

    attempted: List[RunResult] = []
    for entry in candidate_entrypoints:
        cmd = entry + [
            "--pdb_path", str(pdb_path),
            "--out_dir", str(output_dir),
            "--num_samples", str(num_samples),
            "--temperature", str(temperature),
        ]
        if fixed_positions:
            cmd.extend(["--fixed_positions", fixed_positions])

        result = run_command(cmd, cwd=pifold_repo)
        attempted.append(result)
        if result.return_code == 0:
            return result

    error_block = "\n\n".join(
        f"CMD: {' '.join(r.command)}\nRET: {r.return_code}\nSTDERR:\n{r.stderr[:2000]}"
        for r in attempted
    )
    raise RuntimeError(
        "All known PiFold inference command candidates failed. "
        "You may need to adapt arguments to the PiFold version in your environment.\n"
        f"Attempts:\n{error_block}"
    )


def parse_uniprot_ids(text: str) -> List[str]:
    values = [token.strip().upper() for token in text.replace(";", ",").split(",")]
    return [v for v in values if v]


def write_run_manifest(path: Path, payload: dict) -> None:
    ensure_dir(path.parent)
    with path.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run inverse protein folding with PiFold from AlphaFold PDB IDs.")
    parser.add_argument(
        "--uniprot_ids",
        required=True,
        help="Comma-separated UniProt accessions (for example: Q9M1W6,Q9S7I2).",
    )
    parser.add_argument(
        "--workspace",
        default="/content/pifold_workspace",
        help="Working directory (Colab default: /content/pifold_workspace).",
    )
    parser.add_argument("--num_samples", type=int, default=8, help="Number of designed sequences per structure.")
    parser.add_argument("--temperature", type=float, default=0.1, help="Sampling temperature.")
    parser.add_argument(
        "--fixed_positions",
        default=None,
        help="Optional comma-separated residue positions to hold fixed.",
    )
    parser.add_argument(
        "--skip_install",
        action="store_true",
        help="Skip cloning/installing PiFold (use if already installed).",
    )
    parser.add_argument(
        "--pifold_repo",
        default="/content/PiFold",
        help="PiFold repo path (used for install and inference).",
    )
    args = parser.parse_args()

    uniprot_ids = parse_uniprot_ids(args.uniprot_ids)
    if not uniprot_ids:
        raise SystemExit("No valid UniProt accessions were provided.")

    workspace = Path(args.workspace).expanduser().resolve()
    pdb_dir = workspace / "pdbs"
    outputs_dir = workspace / "outputs"
    ensure_dir(workspace)
    ensure_dir(pdb_dir)
    ensure_dir(outputs_dir)

    pifold_repo = Path(args.pifold_repo).expanduser().resolve()
    if not args.skip_install:
        print("[INFO] Installing PiFold...")
        install_pifold(pifold_repo)

    manifest = {
        "workspace": str(workspace),
        "pifold_repo": str(pifold_repo),
        "inputs": [],
        "runs": [],
    }

    for uniprot in uniprot_ids:
        print(f"[INFO] Downloading AlphaFold model for {uniprot}...")
        pdb_path = download_alphafold_pdb(uniprot, pdb_dir)
        run_dir = outputs_dir / uniprot
        print(f"[INFO] Running PiFold for {uniprot}...")
        result = run_pifold_on_structure(
            pifold_repo=pifold_repo,
            pdb_path=pdb_path,
            output_dir=run_dir,
            num_samples=args.num_samples,
            temperature=args.temperature,
            fixed_positions=args.fixed_positions,
        )

        manifest["inputs"].append({"uniprot": uniprot, "pdb_path": str(pdb_path)})
        manifest["runs"].append(
            {
                "uniprot": uniprot,
                "command": result.command,
                "return_code": result.return_code,
                "output_dir": str(run_dir),
            }
        )
        print(f"[OK] Completed {uniprot}. Output: {run_dir}")

    manifest_path = workspace / "run_manifest.json"
    write_run_manifest(manifest_path, manifest)
    print(f"[DONE] Manifest written to {manifest_path}")


if __name__ == "__main__":
    main()
