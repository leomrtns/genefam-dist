# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: MIT

"""Verify the archived Newick inputs and replay both guide-tree pilots."""

import argparse
import csv
from hashlib import file_digest
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile

import numpy as np


HERE = Path(__file__).resolve().parent


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def verify_archive(path, archive_row, members):
    with path.open("rb") as handle:
        digest = file_digest(handle, "sha256").hexdigest()
    if digest != archive_row["archived_sha256"]:
        raise ValueError(f"Archive checksum differs for {path.name}")
    remaining = {row["member"]: row for row in members if row["archive"] == path.name}
    if len(remaining) != int(archive_row["member_count"]):
        raise ValueError(f"Manifest count differs for {path.name}")
    with tarfile.open(path) as archive:
        for member in archive:
            row = remaining.pop(member.name, None)
            if row is None or not member.isfile() or member.size != int(row["bytes"]):
                raise ValueError(f"Unexpected member in {path.name}: {member.name}")
            with archive.extractfile(member) as handle:
                digest = file_digest(handle, "sha256").hexdigest()
            if digest != row["sha256"]:
                raise ValueError(f"Member checksum differs in {path.name}: {member.name}")
    if remaining:
        raise ValueError(f"Archive is missing {len(remaining)} entries from its manifest: {path.name}")


def compare_results(original, replayed):
    for filename in ("family-profile.tsv", "references.tsv", "spectra.tsv"):
        if (original / filename).read_bytes() != (replayed / filename).read_bytes():
            raise ValueError(f"{original.name}: {filename} differs from the archive")

    expected, actual = (json.loads((folder / "summary.json").read_text(encoding="utf-8"))
                        for folder in (original, replayed))
    for panel, values in expected["panels"].items():
        variance = "first_two_pc_variance_fractions"
        np.testing.assert_allclose(actual["panels"][panel].pop(variance), values.pop(variance), atol=1e-8)
    if actual != expected:
        raise ValueError(f"{original.name}: pilot summary differs from the archive")

    expected, actual = (read_tsv(folder / "pca.tsv") for folder in (original, replayed))
    if [(row["panel"], row["family"]) for row in actual] != [
            (row["panel"], row["family"]) for row in expected]:
        raise ValueError(f"{original.name}: PCA row order differs from the archive")
    max_error = 0.0
    for panel in ("empirical", "label_permuted"):
        left, right = (np.array([[float(row["pc1"]), float(row["pc2"])]
                                 for row in rows if row["panel"] == panel])
                       for rows in (expected, actual))
        right *= np.where((left * right).sum(axis=0) < 0, -1, 1)
        np.testing.assert_allclose(right, left, atol=0.005)
        max_error = max(max_error, float(np.max(np.abs(right - left))))
    print(f"{original.name}: exact profiles, reference panels and spectra; max PCA difference {max_error:.6g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="a new directory for the replay")
    output = parser.parse_args().output.resolve()
    output.mkdir(parents=True)
    environment = dict(os.environ, MPLBACKEND="Agg", MPLCONFIGDIR=str(output / ".matplotlib"))
    members = read_tsv(HERE / "inputs" / "members.tsv")
    for row in read_tsv(HERE / "inputs" / "archives.tsv"):
        archive = HERE / "inputs" / row["archive"]
        verify_archive(archive, row, members)
        dataset = archive.name.split("_", 1)[0]
        replayed = output / dataset
        with (output / f"{dataset}.log").open("w", encoding="utf-8") as log:
            subprocess.run([sys.executable, str(HERE / "guide_tree_pilot.py"), str(archive), str(replayed)],
                           env=environment, stdout=log, stderr=subprocess.STDOUT, check=True)
        compare_results(HERE / "results" / dataset, replayed)


if __name__ == "__main__":
    main()
