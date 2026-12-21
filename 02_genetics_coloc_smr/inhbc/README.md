# INHBC colocalization and LD sensitivity analyses

Run from this folder with NumPy, pandas, SciPy, R, `coloc` 5.2.3 and
[`moloc` 0.1.0](https://github.com/clagiamba/moloc/tree/f083d8e44577c9a0c3a562f0d99957851f50fa68).

## Inputs

Supply tab-separated chromosome 12 summary statistics (GRCh37) spanning
the INHBC cis region, ±1 Mb from the GENCODE v19 transcription start site
at 57,828,543. Each file needs `SE` and `N` in addition to these columns.

| File | Chromosome, position, rsID | Other and effect alleles | Frequency and effect |
|---|---|---|---|
| `inhbc.tsv` | CHROM, POS19, rsid | ALLELE0, ALLELE1 | A1FREQ, BETA |
| `ldl.tsv` | CHROM, POS_b37, rsID | REF, ALT | POOLED_ALT_AF, EFFECT_SIZE |
| `egfr.tsv` | CHR, POS, MarkerName | REF, ALT | Freq_ALT, MAF, BETA |

Use numeric chromosome codes. Supply the PLINK prefix for the 1000 Genomes
Phase 3 European reference panel (503 individuals, MAF ≥ 0.05) with complete
genotypes. Keep the reference A1 allele coding for frequency-based pruning.

## Run

```bash
python prepare_ld.py /path/to/summaries /path/to/reference/prefix /path/to/output
Rscript colocalization.R /path/to/output
```

Alternatively, pass the path to the upstream
[`R/functions_moloc.R`](https://github.com/clagiamba/moloc/blob/f083d8e44577c9a0c3a562f0d99957851f50fa68/R/functions_moloc.R)
as a second argument to the R script to use that source directly.

## Outputs

- **S41** · `moloc.csv` gives the 15 configurations for INHBC (a), LDL-C (b)
  and eGFR (c). Within the Figure 4A interval (57,545,789–58,522,642), retain
  the first record per rsID and align alleles to INHBC before taking the
  three-way intersection. The fully shared configuration is `abc`.
- **S44A** · `masking.csv` gives principal-signal PP.H4 for each pair,
  variant set, masking threshold and shared prior. Match by position,
  alleles and rsID in the same interval. All three frequencies must be
  within 0.10 of the reference. The sample-size subset requires both GWAS
  sample sizes to reach 80% of their respective maxima.
- **Figure 4B–C and S44B** · `unpruned.csv` uses all allele-aligned pairs
  across the full cis region. `pruning.csv` uses separate reference matches
  for each pair and 30 settings per outcome. A variant is retained only
  when its r² with every previously retained variant is below the cutoff.
  Pearson P values are nominal.
