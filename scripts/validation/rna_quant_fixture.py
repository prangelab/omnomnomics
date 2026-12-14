#!/usr/bin/env python3
"""Build a lightweight, offline RNA fixture for the two quantification routes."""

import argparse
import gzip
import random
import subprocess
import json
from pathlib import Path

import yaml

from omnomnomics.rna_quant import sha256


def reverse_complement(sequence):
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def prepare(root, quant_prefix, seed, layout):
    rng = random.Random(seed)
    root.mkdir(parents=True, exist_ok=False)
    assembly = root / "genomes/toyRNA"
    fasta_dir = assembly / "fasta"
    fasta_dir.mkdir(parents=True)
    (assembly / "annotation").mkdir()
    (assembly / "hisat2").mkdir()
    transcripts = {}
    genome = []
    features = []
    start = 1

    def dna(length):
        return "".join(rng.choices("ACGT", k=length))

    for gene_number in range(120):
        gene = f"gene{gene_number:03d}"
        strand = "+" if gene_number % 2 == 0 else "-"
        exon1, exon2 = dna(220), dna(220)
        intron = ("GT" + dna(86) + "AG") if strand == "+" else ("CT" + dna(86) + "AC")
        sequence = exon1 + intron + exon2
        genome.append(sequence)
        intervals = [(start, start + 219), (start + 310, start + 529)]
        if gene_number == 1:
            # One gene with two annotated effective lengths and no change in input molecules.
            intervals.append((start + 530, start + 749))
            genome.append(dna(220))
        for isoform, exons in enumerate([intervals[:2], intervals] if gene_number == 1 else [intervals]):
            transcript = f"{gene}.tx{isoform + 1}"
            tx_seq = exon1 + exon2 + (genome[-1] if isoform else "")
            transcripts[transcript] = tx_seq if strand == "+" else reverse_complement(tx_seq)
            for left, right in exons:
                features.append(f'chrToy\tfixture\texon\t{left}\t{right}\t.\t{strand}\t.\t'
                                f'gene_id "{gene}"; transcript_id "{transcript}";\n')
        start = intervals[-1][1] + 201
        genome.append(dna(200))

    fasta = fasta_dir / "genome.fa"
    fasta.write_text(">chrToy\n" + "".join(genome) + "\n")
    (assembly / "annotation/genes.gtf").write_text("".join(features))
    subprocess.run(["samtools", "faidx", str(fasta)], check=True)
    subprocess.run(["hisat2-build", str(fasta), str(assembly / "hisat2/toyRNA")], check=True)
    raw = root / "FASTQ"
    raw.mkdir()
    metadata = ["filename\tsample\tcondition\tread_layout\ttechnical_replicate\n"]
    for condition in ("control", "treated"):
        for replicate in (1, 2):
            sample = f"{condition}_{replicate}"
            # Each biological replicate has its own gene-level variation across both lanes.
            variation = [rng.gammavariate(6, 1 / 6) for _ in range(120)]
            variation[:2] = [1.0, 1.0]
            for lane in (1, 2):
                unit = f"{sample}_T{lane:02d}"
                metadata.append(f"{unit}\t{sample}\t{condition}\t{layout}\tT{lane:02d}\n")
                # A gap between files makes inter-lane mate swaps observable.
                mates = [[], []]
                for gene_number in range(120):
                    isoform = 2 if gene_number == 1 and condition == "treated" else 1
                    tx = transcripts[f"gene{gene_number:03d}.tx{isoform}"]
                    expected = (8 + 2 * (gene_number % 24)) * variation[gene_number]
                    if gene_number == 0 and condition == "treated":
                        expected *= 5
                    count = max(1, round(expected) + rng.randrange(-2, 3))
                    if gene_number == 1:
                        count = round(count * (len(tx) - 190) / (440 - 190))
                    for n in range(count):
                        length = rng.randrange(160, 220)
                        left = rng.randrange(len(tx) - length)
                        fragment = tx[left:left + length]
                        seqs = [fragment[:75], reverse_complement(fragment[-75:])]
                        for read, sequence in enumerate(seqs[:2 if layout == "PE" else 1]):
                            mates[read].append(f"@{unit}:{gene_number}:{n}/{read + 1}\n{sequence}\n+\n{'I' * 75}\n")
                for read in range(2 if layout == "PE" else 1):
                    stem = f"{unit}_R{read + 1}_001" if layout == "PE" else unit
                    with (raw / f"{stem}.fastq.gz").open("wb") as handle:
                        handle.write(gzip.compress("".join(mates[read]).encode(), mtime=0))

    (root / "fastq_sha256.json").write_text(json.dumps({path.name: sha256(path) for path in sorted(raw.iterdir())}))
    for method in ("salmon", "alignment"):
        project = root / method
        project.mkdir()
        (project / "FASTQ").symlink_to(raw, target_is_directory=True)
    (root / "metadata.tsv").write_text("".join(metadata))
    (root / "de.yaml").write_text(yaml.safe_dump({
        "design": {"formula": "~ condition", "reference_levels": {"condition": "control"}},
        "contrasts": {"mode": "explicit", "explicit": {"items": [["condition", "treated", "control"]]}},
        "enrichment": {"enabled": False},
        "deseq2": {"lfc_shrink": {"enabled": False}},
    }))
    (root / "site.yaml").write_text("## Omnomnomics pipeline config ##\n" + yaml.safe_dump({
        "genome_assembly_dir": str(root / "genomes"), "rna_quant_prefix": str(quant_prefix),
    }))
    (root / "transcripts.fa").write_text("".join(f">{name}\n{seq}\n" for name, seq in transcripts.items()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["prepare"])
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--quant-prefix", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=1337)
    parser.add_argument("--layout", choices=["SE", "PE"], default="PE")
    args = parser.parse_args()
    prepare(args.root.resolve(), args.quant_prefix.resolve(), args.seed, args.layout)


if __name__ == "__main__":
    main()
