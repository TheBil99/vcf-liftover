"""Lift small variants using the Phase 3 comparison procedure of Byrska-Bishop et al."""
import argparse
import csv
import json
import re
import subprocess
import sys
import tempfile
from collections import Counter
from importlib.metadata import version
from pathlib import Path

import pysam
import pysam.bcftools as bcftools


def records(path):
    with path.open() as stream:
        for line in stream:
            if not line.startswith("#"):
                yield line.rstrip("\n").split("\t")


def prepare(split, prepared, reject):
    count = 0
    with split.open() as stream, prepared.open("w") as out:
        for line in stream:
            if line.startswith("#"):
                out.write(line)
                continue
            fields = line.rstrip("\n").split("\t")
            chrom, pos, ident, ref, alt = fields[:5]
            count += 1
            if (not re.fullmatch("[ACGTNacgtn]+", alt)
                    or re.search(r"(?:^|;)SVTYPE=", fields[7])
                    or abs(len(ref) - len(alt)) >= 50
                    or len(ref) == len(alt) > 1):
                reject(chrom, pos, ident, ref, alt, "outside_small_variant_scope")
                continue
            # Carry source coordinates through CrossMap even for missing or duplicate IDs.
            fields[2] = "|".join((chrom, pos, ref, alt, ident))
            fields[4] = alt.upper()
            out.write("\t".join(fields) + "\n")
    return count


def run(args, work, result):
    split = work / "split.vcf"
    prepared = work / "prepared.vcf"
    mapped = work / "mapped.vcf"
    retained = work / "retained.vcf"
    bcftools.norm("-m", "-any", "-Ov", "-o", str(split), str(args.vcf), catch_stdout=False)
    counts = Counter()
    with (result / "rejected.tsv").open("w") as report:
        writer = csv.writer(report, delimiter="\t", lineterminator="\n")
        writer.writerow(["source_chrom", "source_pos", "id", "source_ref", "source_alt", "reason"])

        def reject(chrom, pos, ident, ref, alt, reason):
            writer.writerow([chrom, pos, ident, ref, alt, reason])
            counts[reason] += 1

        total = prepare(split, prepared, reject)
        subprocess.run([sys.executable, str(Path(sys.executable).parent / "CrossMap.py"),
                        "vcf", str(args.chain), str(prepared), str(args.reference),
                        str(mapped)], check=True)
        for fields in records(work / "mapped.vcf.unmap"):
            chrom, pos, ref, alt, ident = fields[2].split("|", 4)
            if fields[-1] == "Fail(KeyError)":
                raise ValueError(f"target reference lookup failed for {chrom}:{pos}, check FASTA and chain")
            reject(chrom, pos, ident, ref, alt, fields[-1])

        with mapped.open() as stream, retained.open("w") as out:
            for line in stream:
                if line.startswith("#"):
                    if line.startswith("##originalFile="):
                        line = f"##originalFile={args.vcf}\n"
                    elif line.startswith(("##liftOverProgram=", "##liftOverChainFile=",
                                          "##targetRefGenome=", "##liftOverDate=")):
                        # CrossMap 0.5.3 encloses free-text metadata in structured-header brackets.
                        key, value = line.rstrip("\n").split("=", 1)
                        line = f"{key}={value.removeprefix('<').removesuffix('>')}\n"
                    out.write(line)
                    continue
                fields = line.rstrip("\n").split("\t")
                chrom, pos, ref, alt, ident = fields[2].split("|", 4)
                if fields[0].removeprefix("chr") != chrom.removeprefix("chr"):
                    reject(chrom, pos, ident, ref, alt, "chromosome_mismatch")
                elif not re.fullmatch("[ACGT]+", fields[3]):
                    reject(chrom, pos, ident, ref, alt, "noncanonical_target_ref")
                else:
                    fields[2] = ident
                    out.write("\t".join(fields) + "\n")
                    counts["retained"] += 1

    if sum(counts.values()) != total:
        raise ValueError("split and output allele counts disagree")
    final = result / "lifted.vcf.gz"
    bcftools.sort("-T", str(work / "sort"), "-Oz", "-o", str(final), str(retained), catch_stdout=False)
    pysam.tabix_index(str(final), preset="vcf")
    rejected = total - counts["retained"]
    percentage = 100 * rejected / total if total else None
    summary = {"input": str(args.vcf), "chain": str(args.chain), "reference": str(args.reference),
               "CrossMap": version("CrossMap"), "pysam": pysam.__version__,
               "split_records": total, "not_lifted_count": rejected,
               "not_lifted_percent": percentage, "counts": dict(counts)}
    (result / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return rejected, total, percentage


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("vcf", "chain", "reference", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("output must be a new directory")
    if version("CrossMap") != "0.5.3":
        parser.error("install the pinned CrossMap 0.5.3 release")
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        work = Path(tmp)
        result = work / "result"
        result.mkdir()
        rejected, total, percentage = run(args, work, result)
        result.rename(args.output)
    rate = f"{percentage:.2f}%" if percentage is not None else "N/A"
    print(f"Not lifted: {rejected}/{total} split records ({rate})")


if __name__ == "__main__":
    main()
