"""Reference and sample contracts for transcript-based bulk RNA quantification."""

import csv
import fcntl
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

from omnomnomics.library_manifest import _fastq_inventory, _read_pair, write_stable_text
from omnomnomics.metadata import MetadataError, normalize_metadata_filename

SALMON_STEPS = (1, 2, 3, 11, 12)
SALMON_RULES = {3: "quantify_salmon", 11: "import_rna_quant"}
SALMON_VERSION = "2.12.0"
QUANT_BUNDLE = "DE_calling/quantification"
TARGET_HEADER = ["Name", "Length", "EffectiveLength", "TPM", "NumReads"]
MAPPING_NAME = "tx2gene.tsv"
REFERENCE_MANIFEST = "reference.json"


def write_json(path, value):
    write_stable_text(Path(path), json.dumps(value, sort_keys=True, indent=2) + "\n")


def sha256(path):
    with open(path, "rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def read_json(path):
    with open(path) as handle:
        return json.load(handle)


def project_method(root):
    root = Path(root)
    if (root / "run_configs/rna_quant.project.json").exists() or (root / QUANT_BUNDLE / "import.json").exists():
        return "salmon"
    if ((root / "DE_calling" / f"{root.name}.raw_read_quant.table.txt").exists()
            or (root / "DE_calling" / f"{root.name}.results.zip").exists()
            or any((root / "filtered_BAM").glob("*.bam")) or any((root / "BAM").glob("*.bam"))):
        return "alignment"
    return None


def biological_metadata(rows):
    by_sample = {}
    technical = {"filename", "filename_key", "technical_replicate", "lane"}
    for row in rows:
        sample = row["sample_id"]
        previous = by_sample.setdefault(sample, row)
        conflicts = sorted(key for key in row.keys() - technical if previous[key] != row[key])
        if conflicts:
            raise MetadataError(f"Technical units for {sample} disagree in: {', '.join(conflicts)}.")
    return [by_sample[sample] for sample in sorted(by_sample)]


def plan_reads(root, rows, raw):
    folder = Path(root) / ("FASTQ" if raw else "trimmed_FASTQ")
    inventory = _fastq_inventory(folder)
    by_key = {row["filename_key"]: row for row in rows}
    seen_keys, seen_paths = set(), set()
    libraries = {row["sample_id"]: [] for row in rows}
    layouts = set()
    for unit, reads in inventory.items():
        key = normalize_metadata_filename(unit + ".bam")
        row = by_key.get(key)
        if row is None:
            raise MetadataError(f"No metadata matched FASTQ unit {unit} in {folder}.")
        seen_keys.add(key)
        declared = row.get("read_layout", "").upper()
        if declared not in {"", "SE", "PE"}:
            raise MetadataError(f"Invalid read_layout for {unit}: {declared}.")
        paths, paired = _read_pair(unit, reads, declared)
        if not re.fullmatch(r"[A-Za-z0-9._-]+", unit) or unit in {".", ".."}:
            raise MetadataError(f"Unsupported FASTQ unit name: {unit!r}.")
        for path in paths:
            physical = Path(path).stat()
            identity = (physical.st_dev, physical.st_ino)
            if identity in seen_paths:
                raise MetadataError(f"FASTQ appears more than once in the input: {path}.")
            seen_paths.add(identity)
        libraries[row["sample_id"]].append({"unit": unit, "paths": paths})
        layouts.add(paired)
    missing = sorted(by_key.keys() - seen_keys)
    if missing:
        raise MetadataError(f"Missing FASTQ in {folder} for: {', '.join(missing)}.")
    if len(layouts) != 1:
        raise MetadataError("Use a homogeneous SE or PE project for Salmon.")
    return libraries, layouts.pop()


def executable(prefix, name):
    path = Path(prefix).expanduser().resolve() / "bin" / name
    if not path.is_file() or not os.access(path, os.X_OK):
        raise ValueError(f"{path} is unavailable. Set rna_quant_prefix in the site configuration.")
    return str(path)


def salmon_version(binary):
    version = subprocess.check_output([binary, "--version"], text=True).strip()
    if not re.search(rf"\b{re.escape(SALMON_VERSION)}\b", version):
        raise ValueError(f"Expected Salmon {SALMON_VERSION}, found {version}.")
    return version


def read_mapping(path):
    with open(path, newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        if next(reader, None) != ["transcript_id", "gene_id"]:
            raise ValueError(f"Invalid transcript-to-gene header: {path}.")
        pairs = {}
        for record in reader:
            if len(record) != 2 or not all(record) or record[0] in pairs:
                raise ValueError(f"Invalid or duplicate transcript-to-gene row in {path}: {record}.")
            pairs[record[0]] = record[1]
    if not pairs:
        raise ValueError(f"No transcript-to-gene records in {path}.")
    return pairs


def resolve_reference(assembly, manifest_path=None, verify_index=False):
    assembly = Path(assembly).resolve()
    if not manifest_path:
        manifests = sorted(assembly.glob(f"transcriptomes/*/indexes/salmon/*/{REFERENCE_MANIFEST}"))
        if len(manifests) != 1:
            raise ValueError(f"Found {len(manifests)} Salmon references under {assembly}. "
                             "Use genomes quant-index or select one with --salmon-reference.")
        manifest_path = manifests[0]
    manifest_path = Path(manifest_path).expanduser().resolve()
    manifest = read_json(manifest_path)
    if manifest.get("schema") != 1 or manifest.get("assembly") != assembly.name:
        raise ValueError(f"Incompatible Salmon reference for {assembly.name}: {manifest_path}.")
    ref = manifest_path.parent.parents[2]
    mapping = ref / MAPPING_NAME
    if sha256(mapping) != manifest["mapping_sha256"]:
        raise ValueError(f"tx2gene checksum mismatch: {mapping}.")
    if verify_index:
        index = manifest_path.parent / "index"
        for name, digest in manifest["index_files"].items():
            file = index / name
            if not file.is_file() or sha256(file) != digest:
                raise ValueError(f"Salmon index missing or damaged: {file}.")
    return manifest_path, mapping, manifest


def gtf_transcripts(gtf, parse_attributes):
    transcripts = {}
    with open(gtf) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"Malformed GTF row in {gtf}: {line[:120]}")
            if fields[2] != "exon":
                continue
            attrs = parse_attributes(fields[8])
            transcript, gene = attrs.get("transcript_id"), attrs.get("gene_id")
            if not transcript or not gene:
                raise ValueError(f"GTF exon lacks transcript_id or gene_id: {line[:120]}")
            for name in ("transcript", "gene"):
                identifier = transcript if name == "transcript" else gene
                version = attrs.get(f"{name}_version")
                if version:
                    suffix = re.search(r"\.([0-9]+)$", identifier)
                    if suffix and suffix.group(1) != version:
                        raise ValueError(f"Conflicting {name} versions for {identifier}.")
                    identifier = identifier if suffix else f"{identifier}.{version}"
                if name == "transcript":
                    transcript = identifier
                else:
                    gene = identifier
            chrom, strand = fields[0], fields[6]
            record = transcripts.setdefault(transcript, (gene, chrom, strand, set()))
            if record[:3] != (gene, chrom, strand):
                raise ValueError(f"Ambiguous annotation for transcript {transcript}.")
            start, end = int(fields[3]) - 1, int(fields[4])
            if start < 0 or end <= start or strand not in {"+", "-"}:
                raise ValueError(f"Invalid exon for transcript {transcript}.")
            record[3].add((start, end))
    if not transcripts:
        raise ValueError(f"No transcript exons in {gtf}.")
    return transcripts


def fasta_records(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        name, sequence = None, []
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(sequence).upper()
                name = line[1:].split()[0]
                sequence = []
            elif line.strip():
                if name is None:
                    raise ValueError(f"Sequence precedes the first FASTA header in {path}.")
                sequence.append(line.strip())
        if name is not None:
            yield name, "".join(sequence).upper()


def splice_transcript(reference, tx, record):
    _, chrom, strand, exons = record
    ordered = sorted(exons)
    if any(previous[1] > current[0] for previous, current in zip(ordered, ordered[1:])):
        raise ValueError(f"Overlapping exons for {tx}.")
    if chrom not in reference.references or ordered[-1][1] > reference.get_reference_length(chrom):
        raise ValueError(f"Transcript {tx} extends beyond the reference contig {chrom}.")
    sequence = "".join(reference.fetch(chrom, start, end) for start, end in ordered).upper()
    if strand == "-":
        sequence = sequence.translate(str.maketrans("ACGTRYMKBDHVSWN", "TGCAYRKMVHDBSWN"))[::-1]
    return sequence


def transcript_records(fasta, transcripts, provider_fasta=None):
    import pysam

    with pysam.FastaFile(str(fasta)) as reference:
        if provider_fasta:
            for tx, sequence in fasta_records(provider_fasta):
                if tx not in transcripts or sequence != splice_transcript(reference, tx, transcripts[tx]):
                    raise ValueError(f"External transcript {tx} disagrees with the installed FASTA/GTF.")
                yield tx, sequence
        else:
            for tx, record in sorted(transcripts.items()):
                yield tx, splice_transcript(reference, tx, record)


def identity(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def build_reference(assembly, prefix, parse_attributes, *, provider_fasta=None, release=None, threads=4):
    assembly = Path(assembly).resolve()
    fasta, gtf = assembly / "fasta/genome.fa", assembly / "annotation/genes.gtf"
    if not assembly.is_dir() or not fasta.is_file() or not gtf.is_file():
        raise ValueError(f"Install the genome FASTA and annotation GTF under {assembly} first.")
    if provider_fasta and not release:
        raise ValueError("An external transcript FASTA requires --annotation-release for provenance.")
    salmon = executable(prefix, "salmon")
    version = salmon_version(salmon)
    transcripts = gtf_transcripts(gtf, parse_attributes)
    provenance = {
        "assembly": assembly.name, "genome_sha256": sha256(fasta), "gtf_sha256": sha256(gtf),
        "annotation_release": release,
        "provider_fasta_sha256": sha256(provider_fasta) if provider_fasta else None,
        "schema": 1,
        "transcript_extraction": "gtf-exons-v1",
    }
    genomepy_notes = assembly / "notes/genomepy.README.txt"
    if genomepy_notes.is_file():
        provenance["genomepy"] = genomepy_notes.read_text()
    ref_key = identity(provenance)
    options = {"salmon_version": version, "salmon_sha256": sha256(salmon),
               "decoys": "genome", "kmer": 31, "keep_duplicates": True, "clip_poly_a": False}
    index_key = identity({"reference": ref_key, **options})
    refs = assembly / "transcriptomes"
    refs.mkdir(exist_ok=True)
    ref = refs / ref_key
    bucket = ref / "indexes/salmon"
    dest = bucket / index_key
    with (refs / ".salmon.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if dest.exists():
            return resolve_reference(assembly, dest / REFERENCE_MANIFEST, verify_index=True)[0]
        if not ref.exists():
            records = transcript_records(fasta, transcripts, provider_fasta)
            with tempfile.TemporaryDirectory(prefix=".ref-", dir=refs) as temp:
                staged = Path(temp) / "reference"
                staged.mkdir()
                seen, sequence_groups = set(), {}
                with (staged / "transcripts.fa").open("w") as out, (staged / MAPPING_NAME).open("w") as mapping:
                    mapping.write("transcript_id\tgene_id\n")
                    for tx, sequence in records:
                        if tx in seen or tx not in transcripts or not sequence or set(sequence) <= {"A"}:
                            raise ValueError(f"Duplicate, unmapped or invalid transcript: {tx}.")
                        seen.add(tx)
                        gene = transcripts[tx][0]
                        sequence_groups.setdefault(hashlib.sha256(sequence.encode()).hexdigest(), []).append((tx, gene))
                        out.write(f">{tx}\n{sequence}\n")
                        mapping.write(f"{tx}\t{gene}\n")
                if not seen:
                    raise ValueError("The reference contains no quantification targets.")
                write_json(staged / "targets.json", {
                    "excluded_annotation_transcripts": sorted(transcripts.keys() - seen),
                    "duplicate_sequences": [group for group in sequence_groups.values() if len(group) > 1],
                })
                staged.rename(ref)
        bucket.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix=".index-", dir=bucket) as temp:
            stage = Path(temp) / "published"
            stage.mkdir()
            gentle, decoys = Path(temp) / "targets.fa", stage / "decoys.txt"
            mapping = ref / MAPPING_NAME
            target_ids = read_mapping(mapping)
            with gentle.open("wb") as out, (ref / "transcripts.fa").open("rb") as tx:
                shutil.copyfileobj(tx, out)
                with fasta.open("rb") as genome, decoys.open("w") as names:
                    seen = set()
                    for line in genome:
                        if line.startswith(b">"):
                            name = line[1:].split()[0].decode()
                            if name in seen or name in target_ids:
                                raise ValueError(f"Duplicate or colliding genomic decoy ID: {name}.")
                            names.write(name + "\n")
                            seen.add(name)
                        out.write(line)
                if not seen:
                    raise ValueError(f"No genomic decoy sequences in {fasta}.")
            with tempfile.TemporaryDirectory(prefix="salmon-index-") as scratch:
                command = [salmon, "index", "-t", str(gentle), "-d", str(decoys), "-i", str(stage / "index"),
                           "-p", str(threads), "-k", "31", "--keepDuplicates", "--no-clip", "--tmpdir", scratch]
                with (stage / "build.log").open("w") as log:
                    result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
                if result.returncode:
                    details = (stage / "build.log").read_text(errors="replace").splitlines()[-12:]
                    raise ValueError(f"Salmon index command exited {result.returncode}: " + "\n".join(details))
            index_files = {str(path.relative_to(stage / "index")): sha256(path)
                           for path in sorted((stage / "index").rglob("*")) if path.is_file()}
            if not index_files:
                raise ValueError("Salmon did not produce an index.")
            write_json(stage / REFERENCE_MANIFEST, {
                **provenance, **options, "reference_id": ref_key, "index_id": index_key,
                "mapping_sha256": sha256(mapping), "transcripts_sha256": sha256(ref / "transcripts.fa"),
                "decoys_sha256": sha256(decoys), "index_files": index_files, "command": command,
            })
            stage.rename(dest)
    return dest / REFERENCE_MANIFEST


def check_quant(directory, targets, sample, index_id=None):
    directory = Path(directory)
    table = directory / "quant.sf"
    found = set()
    with table.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        if next(reader, None) != TARGET_HEADER:
            raise ValueError(f"Unexpected Salmon quant.sf header: {table}.")
        for row in reader:
            if (len(row) != 5 or row[0] in found or
                    not all(math.isfinite(float(value)) and float(value) >= 0 for value in row[1:])):
                raise ValueError(f"Invalid Salmon quantification row in {table}: {row}.")
            found.add(row[0])
    if found != targets:
        raise ValueError(f"Quantification for {sample} has a different transcript set "
                         f"({len(targets - found)} missing, {len(found - targets)} unexpected).")
    stats = read_json(directory / "aux_info/meta_info.json")
    if not stats.get("num_processed") or not stats.get("num_mapped"):
        raise ValueError(f"Salmon produced no mapped fragments for {sample}.")
    for filename in ("cmd_info.json", "lib_format_counts.json"):
        read_json(directory / filename)
    if index_id is not None:
        manifest = read_json(directory / "quant.json")
        if (manifest["index_id"], manifest["sample"], manifest["quant_sha256"]) != (index_id, sample, sha256(table)):
            raise ValueError(f"Quantification manifest mismatch for {sample}: {directory}.")
    return stats


def plan_salmon(root, assembly, args, config, steps, rows):
    root = Path(root)
    if not rows:
        raise MetadataError("Salmon requires -m/--metadata and --sample-name.")
    samples = [row["sample_id"] for row in biological_metadata(rows)]
    plan = {"samples": samples, "reads": {}, "paired": False}
    if set(steps) & {1, 2, 3}:
        plan["reads"], plan["paired"] = plan_reads(root, rows, raw=1 in steps)
    prefix = args.rna_quant_prefix or config.get("rna_quant_prefix")
    if set(steps) & {3, 11}:
        if not prefix:
            raise ValueError("Set rna_quant_prefix in your site configuration or use --rna-quant-prefix.")
        ref_file, mapping, reference = resolve_reference(
            assembly, args.salmon_reference, verify_index=3 in steps,
        )
        plan.update(reference_file=str(ref_file), mapping=str(mapping), index=str(ref_file.parent / "index"),
                    index_id=reference["index_id"], mapping_sha256=reference["mapping_sha256"])
    if 3 in steps:
        salmon = executable(prefix, "salmon")
        version = salmon_version(salmon)
        if sha256(salmon) != reference["salmon_sha256"]:
            raise ValueError("The Salmon executable differs from the build that created this index.")
        libtype = args.salmon_library_type
        types = {"IU", "ISF", "ISR"} if plan["paired"] else {"U", "SF", "SR"}
        if libtype != "A" and libtype not in types:
            raise ValueError(f"Salmon library type {libtype} conflicts with FASTQ layout. Use A or {', '.join(sorted(types))}.")
        if plan["paired"] and args.salmon_fragment_mean is not None:
            raise ValueError("Fragment mean and SD are only accepted for single-end Salmon input.")
        plan.update(salmon=salmon, salmon_version=version, libtype=libtype,
                    frag_mean=args.salmon_fragment_mean, frag_sd=args.salmon_fragment_sd,
                    index_bytes=sum((Path(plan["index"]) / name).stat().st_size for name in reference["index_files"]))
    if 11 in steps:
        plan["rscript"] = executable(prefix, "Rscript")
        plan["tximport_version"] = subprocess.check_output(
            [plan["rscript"], "--vanilla", "-e", 'cat(as.character(packageVersion("tximport")))'],
            text=True,
        ).strip()
        if plan["tximport_version"] != "1.38.2":
            raise ValueError(f"Expected tximport 1.38.2, found {plan['tximport_version']}.")
        if 3 not in steps:
            targets = set(read_mapping(mapping))
            for sample in samples:
                directory = root / "RNA_quant/salmon" / sample
                if not (directory / "quant.json").is_file():
                    raise ValueError(f"Missing completed Salmon quantification for {sample} at {directory}. Include step 3.")
                check_quant(directory, targets, sample, plan["index_id"])
    if 12 in steps and 11 not in steps:
        bundle = root / QUANT_BUNDLE
        if not (bundle / "import.json").is_file():
            raise ValueError(f"Missing completed RNA import at {bundle}. Select step 11 first.")
        imported = read_json(bundle / "import.json")
        if imported["samples"] != samples or imported["assembly"] != assembly.name:
            raise ValueError("The stored RNA import belongs to a different cohort or assembly. Include step 11.")
        for name, digest in imported["files"].items():
            if sha256(bundle / name) != digest:
                raise ValueError(f"RNA import file checksum mismatch: {bundle / name}. Include step 11.")
    return plan
