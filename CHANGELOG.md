# nf-core/aceseq: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0dev - [date]

Initial release of nf-core/aceseq, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- nf-prov plugin: BioCompute Object provenance report in `pipeline_info/` [#31](https://github.com/ghga-de/nf-aceseq/issues/31)
- Standard VCF output (`standard_vcf = true`, default): each `*_most_important_info*.txt` result table is also written as VCF 4.3 (`*_most_important_info*.vcf.gz` with tabix index) to `results/` by `bin/aceseq2vcf.py` (after nf-sophia's `sophia2vcf.py`): one record per segment, DEL/HomoDel as `<DEL>`, DUP/AMP as `<DUP>`, copy number neutral segments with ALT `.`, LOH as INFO flag, rounded TCN in `FORMAT/CN`, purity/ploidy in the header, contig lengths from the FASTA index and every table column in INFO (works with `truvari bench --sizemax -1 --pctseq 0`); nf-test module test `tests/modules/local/aceseq_to_vcf.nf.test`

### `Fixed`

- Purity/ploidy plots (`*_tcn_distances_combined_star.png` etc.) are now published to `plots/`; `*_most_important_info*.txt` files moved to `results/` [#27](https://github.com/ghga-de/nf-aceseq/issues/27)
- Segmentation: a last segment without data that starts after the chromosome length in `chrom_sizes` (ACGT-only lengths, shorter for chromosomes 13, 14, 15, 21, 22) no longer gets end < start, which made HRD estimation fail with `bedtools intersect` "Invalid record" (e.g. an SV breakpoint near the end of chr13); such segments are set to 1 bp with a warning [#41](https://github.com/ghga-de/nf-aceseq/issues/41)

### `Dependencies`

### `Deprecated`
