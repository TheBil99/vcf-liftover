import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import pysam


class PipelineTest(unittest.TestCase):
    def test_complete_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "reference.fa").write_text(">chr1\n" + "A" * 7 + "N" + "A" * 32 + "\n>chr2\n" + "A" * 40 + "\n")
            blocks = [(0, 10, "chr1", "+", 1), (12, 14, "chr2", "+", 12),
                      (15, 17, "chr1", "+", 15), (15, 17, "chr1", "+", 18),
                      (20, 22, "chr1", "-", 20)]
            with (root / "map.chain").open("w") as out:
                for i, (start, end, target, strand, dest) in enumerate(blocks):
                    size = end - start
                    out.write(f"chain 100 chr1 40 + {start} {end} {target} 40 {strand} {dest} {dest + size} {i+1}\n{size}\n\n")
            rows = [(1, "multi", "A", "C,G", "1|2"), (2, "ins", "A", "AT", "0|1"),
                    (3, "del", "AA", "A", "1|0"), (5, "equal", "G", "A", "1|1"),
                    (7, "ambiguous", "A", "T", "0|1"), (11, "gap", "A", "C", "0|1"),
                    (13, "otherchr", "A", "G", "0|1"), (16, "multiple", "A", "T", "0|1"),
                    (21, "reverse", "T", "G", "0|1"), (24, "sv", "A", "<DEL>", "0|1")]
            vcf = root / "in.vcf"
            with vcf.open("w") as out:
                out.write('##fileformat=VCFv4.2\n##contig=<ID=1,length=40>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
                out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n")
                for pos, name, ref, alt, gt in rows:
                    out.write(f"1\t{pos}\t{name}\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{gt}\n")
            pysam.tabix_compress(str(vcf), str(vcf) + ".gz")
            cmd = [sys.executable, str(Path(__file__).resolve().parents[1] / "liftover.py"),
                   str(vcf) + ".gz", "map.chain", "reference.fa", "out"]
            run = subprocess.run(cmd, check=True, cwd=root, stdout=subprocess.PIPE, text=True)
            self.assertIn("6/11 split records (54.55%)", run.stdout)
            with pysam.VariantFile(root / "out/lifted.vcf.gz") as result:
                calls = [(r.pos, r.id, r.ref, r.alts[0], str(r).strip().split("\t")[-1])
                         for r in result.fetch("1")]
            self.assertEqual(calls, [(2, "multi", "A", "C", "1|0"), (2, "multi", "A", "G", "0|1"),
                                     (3, "ins", "A", "AT", "0|1"), (4, "del", "AA", "A", "1|0"),
                                     (20, "reverse", "A", "C", "0|1")])
            with (root / "out/rejected.tsv").open() as report:
                self.assertEqual({r["id"]: r["reason"] for r in csv.DictReader(report, delimiter="\t")},
                                 {"equal": "Fail(REF==ALT)", "ambiguous": "noncanonical_target_ref",
                                  "gap": "Fail(Unmap)", "otherchr": "chromosome_mismatch",
                                  "multiple": "Fail(Multiple_hits)", "sv": "outside_small_variant_scope"})
            summary = json.loads((root / "out/summary.json").read_text())
            self.assertEqual(summary["split_records"], 11)
            self.assertEqual(summary["not_lifted_count"], 6)
            self.assertAlmostEqual(summary["not_lifted_percent"], 100 * 6 / 11)
