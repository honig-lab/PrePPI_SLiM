#!/usr/bin/env python3
"""Tests for fast step-3 validation through consolidated step-2 state."""

import csv
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from MODS.PipelineState import StatusTable
from tests.run_preppi_slim import Pipeline as LauncherPipeline


class LauncherHealthTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.genome = "synthetic"
        self.home = self.root / self.genome
        self.home.mkdir()
        with (self.home / "seqs.csv").open(
            "w", newline="", encoding="utf-8",
        ) as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow((
                "HFPD_ID", "UniProt_ID", "Description", "Sequence",
                "Length", "Source",
            ))
            writer.writerow(("000001", "P00001", "one", "AAAA", 4, "Full-length"))
            writer.writerow(("000002", "P00002", "two", "BBBB", 4, "Full-length"))
        self.launcher = LauncherPipeline.__new__(LauncherPipeline)
        self.launcher.genome_dir = self.root

    def tearDown(self):
        self.temporary.cleanup()

    def status_table(self):
        return StatusTable(
            self.home / "Pipeline" / "run_elm.pip" / "status.csv"
        )

    def test_complete_status_avoids_per_protein_filesystem_checks(self):
        table = self.status_table()
        for target in ("000001", "000002"):
            for method in self.launcher.annotation_methods:
                table.skip(target, method, "synthetic completed annotation")
        with patch.object(
            self.launcher,
            "any_exists",
            side_effect=AssertionError("legacy scan should not run"),
        ):
            self.launcher.verify_annotations(self.genome, "both")

    def test_incomplete_status_fails_without_legacy_scan(self):
        table = self.status_table()
        table.initialize([{
            "hfpd_id": "000001",
            "subtask_id": "FindMotifs_ELM",
            "status": "running",
            "health": "running",
            "outputs_complete": "no",
        }])
        with patch.object(
            self.launcher,
            "any_exists",
            side_effect=AssertionError("legacy scan should not run"),
        ), self.assertRaises(SystemExit):
            self.launcher.verify_annotations(self.genome, "both")

    def test_skip_health_check_only_skips_missing_legacy_status(self):
        with patch.object(
            self.launcher,
            "any_exists",
            side_effect=AssertionError("legacy scan should not run"),
        ):
            self.launcher.verify_annotations(
                self.genome, "both", scan_legacy=False,
            )


if __name__ == "__main__":
    unittest.main()
