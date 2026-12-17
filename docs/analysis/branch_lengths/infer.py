# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: MIT

"""Freeze a small OMA HOG alignment panel and infer its gene trees with IQ-TREE."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import sha256
from pathlib import Path
import random
import re
import shutil
import subprocess
import tarfile


SEED = 20261216
INPUTS = Path(__file__).resolve().parent
AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
FIELDS = ("family", "partition", "species", "copies", "sites", "source_member",
          "source_sha256", "alignment_sha256")


def read_fasta(data):
    records = {}
    for record in data.decode("ascii").split(">")[1:]:
        name, *lines = record.splitlines()
        label = name.split()[0]
        if label in records or not re.fullmatch(r"[A-Z0-9]{5}\d+", label):
            raise ValueError(f"Invalid or duplicate OMA tip: {label}")
        sequence = "".join(lines).upper().replace(".", "-")
        if sum(state in AMINO_ACIDS for state in sequence) >= 20:
            records[label] = sequence
    if len({len(seq) for seq in records.values()}) > 1:
        raise ValueError("FASTA is not aligned")
    return records


def prepare(archive, output):
    source = {}
    presence = Counter()
    with tarfile.open(archive) as bundle:
        for member in bundle:
            if not member.isfile() or not member.name.endswith("_aa.fa"):
                continue
            with bundle.extractfile(member) as handle:
                data = handle.read()
            family = Path(member.name).name.removesuffix("_aa.fa")
            if family in source or not re.fullmatch(r"HOG_F\d+", family):
                raise ValueError(f"Invalid or duplicate family: {family}")
            sequences = read_fasta(data)
            presence.update({name[:5] for name in sequences})
            source[family] = (member.name, sha256(data).hexdigest(), sequences)

    species = sorted(sorted(presence, key=lambda code: (-presence[code], code))[:16])
    if len(species) != 16:
        raise ValueError("The source must have at least 16 OMA species codes")
    candidates = {}
    for family, (member, digest, sequences) in sorted(source.items()):
        retained = {name: seq for name, seq in sequences.items() if name[:5] in species}
        observed = {name[:5] for name in retained}
        if len(observed) < 8 or len(retained) > 36:
            continue
        columns = [col for col, states in enumerate(zip(*retained.values()))
                   if any(state in AMINO_ACIDS for state in states)]
        if len(columns) < 40:
            continue
        fasta = "".join(
            f">{name}\n{''.join(retained[name][col] for col in columns)}\n"
            for name in sorted(retained)
        ).encode("ascii")
        candidates[family] = (len(observed), len(retained), len(columns), member, digest, fasta)

    rng = random.Random(SEED)
    complete = [family for family, item in candidates.items() if item[0] == len(species)]
    backbone = rng.sample(complete, 8)
    remaining = [family for family in candidates if family not in backbone]
    rng.shuffle(remaining)
    test_single = [family for family in remaining if candidates[family][0] == candidates[family][1]][:12]
    test_multi = [family for family in remaining if candidates[family][0] < candidates[family][1]][:12]
    if len(test_single) != 12 or len(test_multi) != 12:
        raise ValueError("Too few eligible single- or multicopy test families")
    test = set(test_single + test_multi)
    train = set(backbone + [family for family in remaining if family not in test][:22])
    if len(train) != 30:
        raise ValueError("Too few eligible training families")

    output.mkdir(parents=True, exist_ok=False)
    (output / "alignments").mkdir()
    (output / "species.tsv").write_text("species\n" + "\n".join(species) + "\n", encoding="ascii")
    with (output / "families.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        for family in sorted(train | test):
            *metadata, fasta = candidates[family]
            (output / "alignments" / f"{family}.faa").write_bytes(fasta)
            writer.writerow((family, "train" if family in train else "test", *metadata,
                             sha256(fasta).hexdigest()))


def infer(inputs, iqtree, output, jobs):
    with (inputs / "families.tsv").open(encoding="utf-8", newline="") as handle:
        families = list(csv.DictReader(handle, delimiter="\t"))
    for row in families:
        alignment = inputs / "alignments" / (row["family"] + ".faa")
        if sha256(alignment.read_bytes()).hexdigest() != row["alignment_sha256"]:
            raise ValueError(f"Alignment hash mismatch: {alignment}")
    output.mkdir(parents=True, exist_ok=False)
    logs = output / "iqtree"
    logs.mkdir()
    version = subprocess.check_output([iqtree, "--version"], text=True)
    (output / "iqtree-version.txt").write_text(version.strip() + "\n", encoding="utf-8")

    def infer_family(row):
        family = row["family"]
        prefix = logs / family
        command = [iqtree, "-s", str(inputs / "alignments" / (family + ".faa")),
                   "-st", "AA", "-m", "LG+G4", "-fast", "-T", "1", "--seed", str(SEED),
                   "--prefix", str(prefix)]
        with prefix.with_suffix(".stdout").open("w", encoding="utf-8") as log:
            subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
        shutil.copyfile(prefix.with_suffix(".treefile"), output / (family + ".nwk"))

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(infer_family, families))
    with (output / "iqtree_warnings.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("family", "warning"))
        for row in families:
            family = row["family"]
            log = (logs / (family + ".stdout")).read_text(encoding="utf-8")
            writer.writerows((family, line) for line in log.splitlines() if line.startswith("WARNING:"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    selection = commands.add_parser("prepare")
    selection.add_argument("--archive", type=Path, required=True)
    selection.add_argument("--output", type=Path, required=True)
    inference = commands.add_parser("infer")
    inference.add_argument("--inputs", type=Path, default=INPUTS)
    inference.add_argument("--iqtree", default="iqtree2")
    inference.add_argument("--output", type=Path, required=True)
    inference.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    if args.command == "prepare":
        prepare(args.archive, args.output)
    else:
        infer(args.inputs.resolve(), args.iqtree, args.output.resolve(), args.jobs)


if __name__ == "__main__":
    main()
