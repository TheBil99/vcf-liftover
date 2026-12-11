# GRCh37 to GRCh38 small-variant liftover

Convert your own GRCh37 VCF to GRCh38 using the procedure Byrska-Bishop et al. used to compare Phase 3 SNVs and indels with their high-coverage call set. You supply a VCF, an assembly chain and the target reference FASTA. No 1000 Genomes sample or genotype data are required.

## Installation

Use a terminal on Linux or macOS. You need Python **3.11** with pip and venv, and enough free space for uncompressed intermediate VCFs. If Python 3.11 is already installed, start at the virtual environment commands below.

- On macOS with Homebrew, run `brew install python@3.11`. If a dependency needs compiling, install the Apple command line tools with `xcode-select --install`.
- On Debian 12, run `sudo apt-get install python3.11 python3.11-venv python3.11-dev build-essential zlib1g-dev libcurl4-openssl-dev curl`. On other Linux distributions, install the equivalent Python, development headers, compiler, zlib, libcurl and curl packages.

From the repository directory, create and activate a private environment, then install all pinned Python modules:

```sh
python3.11 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
```

On macOS, set the following in the same terminal before running the test or pipeline. This lets pyBigWig find the system zlib when loaded by CrossMap:

```sh
export DYLD_FALLBACK_LIBRARY_PATH="/usr/lib${DYLD_FALLBACK_LIBRARY_PATH:+:$DYLD_FALLBACK_LIBRARY_PATH}"
```

Verify the installation:

```sh
python -m pip check
python -m unittest discover -s tests -v
```

The test builds a tiny reference, chain and phased sample VCF locally. It checks multiallelic genotype splitting, insertions, deletions, reverse-strand mapping, rejection reasons and indexed retrieval. CrossMap's VCF command is installed by pip. The pipeline uses the bcftools and tabix functionality bundled with pysam. For a later terminal session, reactivate the environment and repeat the macOS export if applicable.

## Reference files

To use UCSC's hg19-to-hg38 chain and hg38 FASTA, run once:

```sh
mkdir -p refs
curl -fL --retry 3 -o refs/hg19ToHg38.over.chain.gz https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz
curl -fL --retry 3 -o refs/hg38.fa.gz https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz
gunzip refs/hg38.fa.gz
python -c 'import pysam; pysam.faidx("refs/hg38.fa")'
```

Alternatively, supply local copies of the forward chain and its compatible GRCh38 FASTA. Use an uncompressed FASTA with its current .fai beside it. The release README identifies UCSC as the chain source. The UCSC FASTA above is an explicit choice for this implementation.

## Run

```sh
python liftover.py sample.GRCh37.vcf.gz refs/hg19ToHg38.over.chain.gz refs/hg38.fa sample.GRCh38
```

Input may be a plain or BGZF-compressed VCF. Supply a valid GRCh37 VCF with declared contigs, INFO and FORMAT fields, and a consistent chromosome naming convention (e.g. 1 or chr1). Check compatibility for non-primary contigs and mitochondrial sequences. The program cannot infer the source build from positions. Choose a new output directory under an existing parent. Temporary files are written beside the output directory, so allow space for several uncompressed copies of the input, especially for multisample VCFs.

| Output | Contents |
| --- | --- |
| lifted.vcf.gz and lifted.vcf.gz.tbi | Sorted, indexed GRCh38 calls with sample genotypes |
| rejected.tsv | One row per excluded split allele, with original coordinates, ID, alleles and reason |
| summary.json | Input paths, software versions and split-allele counts by outcome, not_lifted_count and not_lifted_percent |

The terminal also prints the count and percentage excluded from the final VCF. The denominator is all input records after multiallelic splitting. The numerator includes out-of-scope alleles, CrossMap failures and post-liftover filter exclusions. With zero input records, the percentage is null in JSON and N/A in the terminal.

## Method and implementation choices

1. Split multiallelic records before mapping. This implementation uses bcftools norm -m -any through pysam. Allele-indexed fields and genotypes follow bcftools splitting semantics. For example, a phased 1|2 genotype becomes 1|0 and 0|1 for the two alternate alleles.
2. Select sequence-resolved SNVs and small indels. The paper excludes structural variants and does not specify a complete classifier for arbitrary VCFs. Here symbolic alleles, breakends, spanning deletions, missing ALT, SVTYPE-tagged records, equal-length multi-base substitutions and absolute allele-length changes of 50 bp or more are outside scope. A mixed multiallelic record is screened after splitting.
3. Run **CrossMap 0.5.3** in VCF mode with its default allele comparison. CrossMap obtains REF from the target FASTA, handles strand reversal, and rejects unmapped records, multiple hits and records with identical target REF and ALT. A target FASTA lookup error stops the run so it can be corrected.
4. Exclude mappings to a different chromosome and records whose target REF contains bases outside A/C/G/T. Report original IDs, including missing and duplicate IDs. Sort, compress and index retained records.

The STAR Methods specify CrossMap 0.5.3. The NYGC release README specifies 0.5.4. This implementation follows the paper's version. The authors report no original code, so the splitting command, arbitrary-VCF scope rules and reporting are implementation choices. Their 99.9% retention figure applies to their Phase 3 input.

This reproduces historical CrossMap allele handling, including its limitations for reverse-strand indels. It does not add indel re-anchoring or post-liftover normalization. Assembly-dependent annotations carried over from the input (for example CSQ, gene consequences or embedded coordinates) require separate reannotation or removal before downstream use.

[Byrska-Bishop et al., STAR Methods, p. 23](https://www.cell.com/article/S0092867422009916/pdf#page=23) · [NYGC release README](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/phase3_liftover_nygc_dir/phase3.crossmap.GRCh38.07302021.README.html) · [CrossMap 0.5.3](https://pypi.org/project/CrossMap/0.5.3/)
