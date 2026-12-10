import csv
import gzip
import json
import random
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from genomic_split_audit.audit import COLUMNS, load_windows
from genomic_split_audit.intervals import OtherSplits, Union, Window, gap, order, overlap

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "windows.tsv"


class IntervalTests(unittest.TestCase):
    def test_nested_interval_is_retained_as_a_nearest_overlap(self):
        long = Window("chr1", 10, 200, "long", "train")
        short = Window("chr1", 25, 30, "short", "train")
        query = Window("chr1", 100, 110, "q", "test")
        index = OtherSplits([long, short])
        self.assertEqual(index.nearest(query), long)
        self.assertEqual(index.union.covered(100, 110), 10)

    def test_interval_indexes_match_basewise_and_pairwise_oracles(self):
        rng = random.Random(7303)
        for _ in range(120):
            windows = []
            for label in ("a", "b"):
                items = []
                for i in range(rng.randrange(1, 14)):
                    start = rng.randrange(100)
                    end = start + rng.randrange(1, 31)
                    items.append(Window("chr1", start, end, f"{label}{i}", label))
                windows.append(sorted(items, key=order))
            first, second = windows
            left = {base for item in first for base in range(item.start, item.end)}
            right = {base for item in second for base in range(item.start, item.end)}
            index = OtherSplits(second)
            self.assertEqual(Union(first).shared_bases(index.union), len(left & right))
            for query in first:
                nearest = index.nearest(query)
                self.assertEqual(gap(query, nearest), min(gap(query, x) for x in second))
                expected = len(set(range(query.start, query.end)) & right)
                self.assertEqual(index.union.covered(query.start, query.end), expected)
                self.assertEqual(overlap(query, nearest) > 0, expected > 0)

    def test_shared_ranges_remain_length_independent(self):
        first = Union([Window("chr1", 1, 200_000_000, "a", "train")])
        second = Union([Window("chr1", 2, 180_000_000, "b", "test")])
        self.assertEqual(first.shared_bases(second), 179_999_998)
        self.assertEqual(first.covered(10, 12), 2)


class ManifestTests(unittest.TestCase):
    def test_rejects_wrong_build_bounds_and_duplicate_ids(self):
        with tempfile.TemporaryDirectory() as temp:
            manifest = Path(temp) / "manifest.tsv"
            head = "\t".join(COLUMNS) + "\nchr1\t10\t20\talpha\ttrain\n"
            for line, reason in (
                ("chr1\t50\t60\talpha\ttest\n", "duplicate"),
                ("chr1\t50\t400000000\tbeta\ttest\n", "invalid half-open"),
                ("chr25\t50\t60\tbeta\ttest\n", "unsupported"),
                ("chr1\t50\t50\tbeta\ttest\n", "invalid half-open"),
            ):
                with self.subTest(reason=reason):
                    manifest.write_text(head + line, encoding="utf-8")
                    with self.assertRaisesRegex(ValueError, reason):
                        load_windows(manifest)


class CLITests(unittest.TestCase):
    def run_cli(self, manifest, out, *flags):
        return subprocess.run(
            [
                sys.executable,
                "-m",
                "genomic_split_audit.cli",
                str(manifest),
                "--buffer-bp",
                "10",
                "--output",
                str(out),
                *flags,
            ],
            capture_output=True,
            text=True,
            check=False,
        )

    def test_demo_from_compressed_manifest(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "windows.tsv.gz"
            path.write_bytes(gzip.compress(EXAMPLE.read_bytes()))
            out = Path(temp) / "audit"
            run = self.run_cli(path, out)
            self.assertEqual(run.returncode, 0, run.stderr)
            result = json.loads((out / "summary.json").read_text())
            self.assertEqual(
                [p["shared_unique_bp"] for p in result["pairwise_overlap"]], [35, 20, 5]
            )
            self.assertEqual(sum(x["overlap"] for x in result["splits"].values()), 4)
            with (out / "windows.tsv").open(newline="") as stream:
                rows = {row["window_id"]: row for row in csv.DictReader(stream, delimiter="\t")}
            self.assertEqual(rows["e1"]["cross_split_overlap_bp"], "50")
            self.assertEqual(rows["e3"]["status"], "within_buffer")
            self.assertEqual(rows["e3"]["gap_bp"], "0")
            self.assertEqual(rows["e2"]["status"], "clear")
            self.assertEqual(rows["t5"]["status"], "no_other_split_on_chromosome")

    def test_bad_manifest_leaves_no_output(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "invalid.tsv"
            path.write_text("bad format\n")
            out = Path(temp) / "audit"
            self.assertEqual(self.run_cli(path, out).returncode, 2)
            self.assertFalse(out.exists())

    def test_ci_gate_keeps_the_report(self):
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp) / "audit"
            result = self.run_cli(EXAMPLE, out, "--fail-on-overlap")
            self.assertEqual(result.returncode, 1, result.stderr)
            self.assertTrue((out / "summary.json").is_file())
