import math
import re
import subprocess
import sys
import tempfile
import textwrap
import unittest
from contextlib import redirect_stderr
from pathlib import Path
from shlex import join
from types import SimpleNamespace
from unittest.mock import Mock


RULE = Path(__file__).resolve().parents[1] / "src/omnomnomics/workflow/rules/13.peak_qc.smk"
NO_SCORE = (
    "Error in if ((crosscorr$rel.phantom.coeff >= 0) & (crosscorr$rel.phantom.coeff <  : \n"
    "  argument is of length zero\nExecution halted\n"
)


class SppQcTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.table = self.root / "sample.cross_correlation.tsv"
        self.pdf = self.root / "sample.cross_correlation.pdf"
        self.run_spp = Mock()
        self.log = Mock()
        self.sampled = {
            "bam_path": str(self.root / "reads with spaces.bam"),
            "input_alignments": 4,
            "counted_alignments": 4,
            "max_alignments": 10000000,
            "sampling_fraction": 1.0,
        }
        source = RULE.read_text()
        functions = source[source.index("        def spp_metric("):source.index("        def calculate_peak_qc_metrics(")]
        scope = {
            "math": math, "re": re, "subprocess": SimpleNamespace(run=self.run_spp, PIPE=subprocess.PIPE), "sys": sys,
            "tempfile": tempfile, "Path": Path, "join": join, "threads": 2, "config": {},
            "shutil": SimpleNamespace(which=lambda tool: tool),
            "prepare_sampled_bam_for_qc": lambda *args, **kwargs: self.sampled,
            "logfile": "run.log", "log_it": self.log, "log_once": self.log,
        }
        exec(textwrap.dedent(functions), scope)
        self.calculate = scope["calculate_cross_correlation_metrics"]

    def calculate_qc(self):
        with tempfile.TemporaryFile(mode="w+") as stderr, redirect_stderr(stderr):
            return self.calculate(self.sampled["bam_path"], self.root, "sample")

    def test_missing_phantom_peak_is_recorded_and_stale_assets_removed(self):
        self.table.touch()
        self.pdf.touch()
        self.run_spp.return_value = subprocess.CompletedProcess("run_spp.R", 1, stderr=NO_SCORE)
        row = self.calculate_qc()
        self.assertEqual((row["nsc"], row["rsc"], row["spp_status"]), ("NA", "NA", "not_computable"))
        self.assertEqual(row["spp_counted_alignments"], 4)
        self.assertFalse(self.table.exists())
        self.assertFalse(self.pdf.exists())
        self.log.assert_any_call("run.log", "SPP scores unavailable for sample: not_computable.")

    def test_unrelated_spp_failure_propagates(self):
        self.run_spp.return_value = subprocess.CompletedProcess(
            "run_spp.R", 1, stderr="Error in if (unrelated) :\n  argument is of length zero\n",
        )
        with self.assertRaises(subprocess.CalledProcessError):
            self.calculate_qc()

    def test_zero_eligible_alignments_skips_spp(self):
        self.sampled["counted_alignments"] = 0
        row = self.calculate_qc()
        self.assertEqual((row["nsc"], row["rsc"], row["spp_status"]), ("NA", "NA", "no_eligible_alignments"))
        self.run_spp.assert_not_called()

    def test_valid_scores_are_exported(self):
        def run(command, **kwargs):
            table = Path(next(arg.removeprefix("-out=") for arg in command if arg.startswith("-out=")))
            pdf = Path(next(arg.removeprefix("-savp=") for arg in command if arg.startswith("-savp=")))
            table.write_text("test.bam\t50\t150,200\t0.4\t30\t0.2\t1500\t0.1\t1.35\t0.92\n")
            pdf.write_bytes(b"synthetic pdf payload")
            return subprocess.CompletedProcess(command, 0, stderr="")

        self.run_spp.side_effect = run
        row = self.calculate_qc()
        self.assertEqual((row["nsc"], row["rsc"], row["spp_status"]), ("1.35", "0.92", "parsed"))
        self.assertEqual(row["est_frag_len"], "150,200")
        self.assertEqual(row["crosscorr_table"], str(self.table))
        self.assertEqual(row["crosscorr_pdf"], str(self.pdf))
        self.assertTrue(self.table.is_file())
        self.assertTrue(self.pdf.is_file())
