#!/usr/bin/env python3
"""Restore and archive immutable Phase 33 commissioning runs."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import zipfile


CHECKPOINT_REL = Path("03_validation/phase33/checkpoint")
PRIOR_ARCHIVE = "commissioning_run_52661730119_recovered.zip"


def verify_manifest(root: Path, filename: str) -> None:
    subprocess.run(["sha256sum", "-c", filename], cwd=root, check=True)


def extract_safe(archive: Path, destination: Path) -> None:
    destination.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(archive) as bundle:
        root = destination.resolve()
        for member in bundle.infolist():
            target = (destination / member.filename).resolve()
            if target != root and root not in target.parents:
                raise ValueError(f"unsafe archive path: {member.filename}")
        bundle.extractall(destination)


def restore(checkpoint: Path, root: Path, prior: Path) -> None:
    checkpoint = checkpoint.resolve()
    root.mkdir(parents=True, exist_ok=True)
    verify_manifest(checkpoint, "SHA256SUMS.txt")

    pointer = checkpoint / "CURRENT_COMMISSIONING.json"
    if pointer.is_file():
        archive_name = json.loads(pointer.read_text())["archive_path"]
        archive = Path(archive_name)
        if not archive_name.startswith(str(CHECKPOINT_REL) + "/") or not archive.is_file():
            raise ValueError("invalid current commissioning archive pointer")
        if prior.exists():
            shutil.rmtree(prior)
        extract_safe(archive, prior)

    if (prior / "CHECKPOINT_SHA256.txt").is_file():
        verify_manifest(prior, "CHECKPOINT_SHA256.txt")
        verify_manifest(prior, "STAGE_A_LOCK.sha256")
        shutil.copytree(prior, root, dirs_exist_ok=True)
        # The v1 Stage B outputs remain immutable in the saved prior archive. Reopen
        # only the locked Stage A cohort and original receipts for transport recovery.
        names = (
            "RAW_RECEIPTS.sha256", "STAGE_B_LOCK.sha256", "gaia_transits.csv",
            "gaia_transport.csv", "ztf_sources.csv", "ztf_times.csv",
            "ztf_transport.csv", "joint_windows.csv", "joint_qualified_windows.csv",
            "joint_qualified_window_bands.csv", "qualified_star_bands.csv",
            "stage_b_summary.json", "ztf_object_map.csv", "TRANSPORT_COMPLETE.json",
            "partial_transport_status.csv", "partial_transport_summary.json",
            "stage_b.log", "stage_b_resumed.log",
        )
        for name in names:
            (root / name).unlink(missing_ok=True)
        for name in ("sim_gate", "real_search"):
            shutil.rmtree(root / name, ignore_errors=True)
        print("Restored verified prior Stage B artifact; opened a clean transport-only Stage B recovery.")
    else:
        parts = sorted(checkpoint.glob("commissioning_checkpoint.zip.part-*"))
        if not parts:
            raise FileNotFoundError("no recovered run artifact or checkpoint ZIP parts")
        combined = Path("/tmp/phase33-b.zip")
        with combined.open("wb") as output:
            for part in parts:
                with part.open("rb") as source:
                    shutil.copyfileobj(source, output)
        extract_safe(combined, root)
        verify_manifest(root, "CHECKPOINT_SHA256.txt")
        print("Restored original checksummed commissioning checkpoint.")

    verify_manifest(root, "STAGE_A_LOCK.sha256")


def write_archive(source: Path, destination: Path) -> None:
    with zipfile.ZipFile(destination, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as bundle:
        for path in sorted(source.rglob("*")):
            if path.is_file():
                bundle.write(path, path.relative_to(source))


def archive_run(checkpoint: Path, root: Path, prior: Path, run_id: str, attempt: str, head_sha: str,
                v1: Path | None = None, prior_run_id: str | None = None) -> None:
    checkpoint.mkdir(parents=True, exist_ok=True)
    old = checkpoint / PRIOR_ARCHIVE
    original = v1 if v1 is not None else prior
    if (original / "CHECKPOINT_SHA256.txt").is_file() and not old.exists():
        verify_manifest(original, "CHECKPOINT_SHA256.txt")
        write_archive(original, old)
        metadata_path = checkpoint / "commissioning_run_52661730119.json"
        if metadata_path.is_file():
            metadata = json.loads(metadata_path.read_text())
            metadata.update(
                repository_archive_path=str(CHECKPOINT_REL / PRIOR_ARCHIVE),
                repository_archive_size_bytes=old.stat().st_size,
                repository_archive_sha256=hashlib.sha256(old.read_bytes()).hexdigest(),
            )
            metadata_path.write_text(json.dumps(metadata, indent=2) + "\n")

    if prior_run_id and prior_run_id.isdigit() and prior_run_id != '52661730119' and (prior / 'CHECKPOINT_SHA256.txt').is_file():
        recovered = checkpoint / f'commissioning_run_{prior_run_id}_recovered.zip'
        if not recovered.exists():
            verify_manifest(prior, 'CHECKPOINT_SHA256.txt')
            write_archive(prior, recovered)

    archive_name = f"commissioning_run_{run_id}_{attempt}.zip"
    write_archive(root, checkpoint / archive_name)
    summaries = {}
    for relative in ("stage_b_summary.json", "sim_gate/summary.json", "real_search/summary.json"):
        path = root / relative
        if path.is_file():
            summaries[relative] = json.loads(path.read_text())
    metadata = {
        "workflow_run_id": int(run_id),
        "run_attempt": int(attempt),
        "head_sha": head_sha,
        "archive_path": str(CHECKPOINT_REL / archive_name),
        "stage_summaries": summaries,
    }
    (checkpoint / f"commissioning_run_{run_id}_{attempt}.json").write_text(json.dumps(metadata, indent=2) + "\n")
    (checkpoint / "CURRENT_COMMISSIONING.json").write_text(
        json.dumps({"archive_path": metadata["archive_path"], "run_id": int(run_id), "run_attempt": int(attempt)}, indent=2) + "\n"
    )
    files = sorted(path for path in checkpoint.iterdir() if path.is_file() and path.name != "SHA256SUMS.txt")
    (checkpoint / "SHA256SUMS.txt").write_text(
        "".join(f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path.name}\n" for path in files)
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    commands = parser.add_subparsers(dest="command", required=True)
    restore_parser = commands.add_parser("restore")
    restore_parser.add_argument("--checkpoint", type=Path, default=CHECKPOINT_REL)
    restore_parser.add_argument("--root", type=Path, required=True)
    restore_parser.add_argument("--prior", type=Path, default=Path("/tmp/phase33-prior"))
    archive_parser = commands.add_parser("archive")
    archive_parser.add_argument("--checkpoint", type=Path, default=CHECKPOINT_REL)
    archive_parser.add_argument("--root", type=Path, required=True)
    archive_parser.add_argument("--prior", type=Path, default=Path("/tmp/phase33-prior"))
    archive_parser.add_argument("--v1", type=Path)
    archive_parser.add_argument("--prior-run-id")
    archive_parser.add_argument("--run-id", default=os.environ.get("GITHUB_RUN_ID", "0"))
    archive_parser.add_argument("--attempt", default=os.environ.get("GITHUB_RUN_ATTEMPT", "1"))
    archive_parser.add_argument("--head-sha", default=os.environ.get("HEAD_SHA", "unknown"))
    args = parser.parse_args()
    if args.command == "restore":
        restore(args.checkpoint, args.root, args.prior)
    else:
        archive_run(args.checkpoint, args.root, args.prior, args.run_id, args.attempt, args.head_sha, args.v1, args.prior_run_id)


if __name__ == "__main__":
    main()

