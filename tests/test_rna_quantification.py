import gzip
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

from omnomnomics import rna_quant
from omnomnomics.cli import DEFAULT_WORKFLOW_CONFIG, load_and_validate_yaml
from omnomnomics.genomes import parse_gtf_attributes
from omnomnomics.storage import capture_source_protection
from omnomnomics.metadata import MetadataError


class RNAQuantificationTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.fastq = self.root / "FASTQ"
        self.fastq.mkdir()

    def fastq_file(self, stem):
        path = self.fastq / f"{stem}.fastq.gz"
        path.write_bytes(gzip.compress(b"@test\nACGT\n+\nIIII\n"))
        return str(path)

    def test_source_discovery_without_persisting_dry_run_inputs(self):
        config = load_and_validate_yaml(DEFAULT_WORKFLOW_CONFIG, "## Omnomnomics pipeline config ##")
        path = self.fastq_file("lane")
        manifest, protected = capture_source_protection(self.root, config, persist=False)
        self.assertIn(str(Path(path).resolve()), protected)
        self.assertFalse(Path(manifest).exists())

    def test_orders_lanes_and_preserves_sample_identity(self):
        r2_second = self.fastq_file("technical_a_L002_R2_001")
        r1_first = self.fastq_file("technical_a_L001_R1_001")
        r1_second = self.fastq_file("technical_a_L002_R1_001")
        r2_first = self.fastq_file("technical_a_L001_R2_001")
        r1_other = self.fastq_file("technical_b_R1")
        r2_other = self.fastq_file("technical_b_R2")
        rows = [
            {"filename_key": "technical_a", "sample_id": "bio1", "technical_replicate": "a", "condition": "treated"},
            {"filename_key": "technical_b", "sample_id": "bio1", "technical_replicate": "b", "condition": "treated"},
        ]
        libraries, paired = rna_quant.plan_reads(self.root, rows, raw=True)
        self.assertTrue(paired)
        self.assertEqual(list(libraries), ["bio1"])
        self.assertEqual(
            [unit["paths"] for unit in libraries["bio1"]],
            [[r1_first, r2_first], [r1_second, r2_second], [r1_other, r2_other]],
        )
        self.assertEqual(len(rna_quant.biological_metadata(rows)), 1)
        rows[1]["condition"] = "control"
        with self.assertRaisesRegex(MetadataError, "disagree.*condition"):
            rna_quant.biological_metadata(rows)

    def test_unpaired_r1_requires_se_declaration(self):
        self.fastq_file("technical_R1_001")
        row = {"filename_key": "technical", "sample_id": "bio"}
        with self.assertRaisesRegex(MetadataError, "Only R1"):
            rna_quant.plan_reads(self.root, [row], raw=True)
        _, paired = rna_quant.plan_reads(self.root, [row | {"read_layout": "SE"}], raw=True)
        self.assertFalse(paired)

    def test_preserves_gtf_versions_and_rejects_ambiguous_relationship(self):
        annotation = self.root / "genes.gtf"
        attrs = 'gene_id "gene"; gene_version "2"; transcript_id "tx"; transcript_version "3";'
        prefix = "chr1\tfixture\texon\t1\t30\t.\t-\t.\t"
        annotation.write_text(prefix + attrs + "\n")
        self.assertEqual(rna_quant.gtf_transcripts(annotation, parse_gtf_attributes),
                         {"tx.3": ("gene.2", "chr1", "-", {(0, 30)})})
        with annotation.open("a") as out:
            out.write(prefix + attrs.replace('"gene"', '"other"') + "\n")
        with self.assertRaisesRegex(ValueError, "Ambiguous annotation"):
            rna_quant.gtf_transcripts(annotation, parse_gtf_attributes)

    @unittest.skipUnless(importlib.util.find_spec("pysam"), "requires pysam for FASTA validation")
    def test_provider_transcripts_match_spliced_reference_sequence(self):
        import pysam

        fasta = self.root / "genome.fa"
        fasta.write_text(">chr1\nAACAATTCCGAAA\n")
        pysam.faidx(str(fasta))
        provider = self.root / "transcripts.fa"
        provider.write_text(">tx\nTTCGTT\n")
        records = {"tx": ("gene", "chr1", "-", {(0, 3), (9, 12)})}
        self.assertEqual(list(rna_quant.transcript_records(fasta, records, provider)), [("tx", "TTCGTT")])
        provider.write_text(">tx\nTTCTTT\n")
        with self.assertRaisesRegex(ValueError, "disagrees with"):
            list(rna_quant.transcript_records(fasta, records, provider))

    def test_checks_native_output_and_detects_modified_quantification(self):
        quant = self.root / "sample"
        (quant / "aux_info").mkdir(parents=True)
        stats = {"num_processed": 40, "num_mapped": 30}
        (quant / "aux_info/meta_info.json").write_text(json.dumps(stats))
        (quant / "cmd_info.json").write_text("{}")
        (quant / "lib_format_counts.json").write_text("{}")
        table = quant / "quant.sf"
        table.write_text("Name\tLength\tEffectiveLength\tTPM\tNumReads\ntx\t100\t75\t1000000\t30\n")
        rna_quant.write_json(quant / "quant.json", {
            "sample": "sample", "index_id": "key", "quant_sha256": rna_quant.sha256(table),
        })
        self.assertEqual(rna_quant.check_quant(quant, {"tx"}, "sample", "key"), stats)
        table.write_text(table.read_text().replace("\t30\n", "\t29\n"))
        with self.assertRaisesRegex(ValueError, "manifest mismatch"):
            rna_quant.check_quant(quant, {"tx"}, "sample", "key")
