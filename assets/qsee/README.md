# qsee threshold overrides for ~30x whole genomes

qsee's default QC thresholds are Hartwig's, made for tumors sequenced to about 100x and normals to about 35x
(`DefaultThresholdsWriter` lists them). Tumors sequenced to 30-40x fail the tumor coverage checks by design: mean
coverage under 70x, under 90% of bases at 20x and 30x, under 80% at 60x; and nearly every exon of the driver genes
counts as low coverage, because the exon check (`EXON_VARIANT_LOD`) marks an exon when a variant needs more than 10%
VAF to be detected 95% of the time, which needs about 60x.

These files give the tumor the thresholds qsee already uses for normals, which are made for the depth of these
tumors; the normal's are unchanged:

| Tumor check | qsee default | here |
|---|---|---|
| mean coverage (WARN below) | 70 | 20 |
| bases at 20x or more | 90% | 80% |
| bases at 30x or more | 90% | 40% |
| bases at 60x or more | 80% | not checked |
| bases at 100x or more | 10% | not checked |
| exon limit of detection (an exon is low coverage above it; WARN when more than 10% of exons are) | VAF 0.1 | VAF 0.3 |

- `qsee.threshold_overrides.wgs_30x.tsv`: all six, for qsee from upstream `bdceb2302a` on (the exon check), which is
  the Rust port (`rust_qsee`, `rust_ports`).
- `qsee.threshold_overrides.wgs_30x.qsee_1.0.tsv`: the five coverage rows, for the pipeline's Java qsee 1.0, which has
  no exon check and stops on a threshold it does not know.

`--qsee_threshold_overrides none` keeps qsee's defaults; another file can be given the same way (columns as
`DefaultThresholdsWriter` writes them, `NaN` for no check). Whole genomes only; targeted runs keep qsee's targeted
thresholds.

Effect (2026-11-28, qsee-rs at `883ab11bba`): a ~33x tumor keeps two real coverage warnings, 79.8% of bases at 20x
(limit 80%) and 17% of driver exons needing more than 30% VAF (a clonal heterozygous variant in a tumor of purity 0.6
is at 30%), and loses the five that only said "not 100x". A 71x tumor (GIAB HG008-T) passes every coverage check
(low coverage exons 43% to 0.2%).
