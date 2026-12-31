# wf-shrimpseq_v4

Based on [wf-shrimpseq_v3](https://github.com/kuttichantran/wf-shrimpseq_v3) by Kuttichantran.

Workflow that maps ONT reads to reference shrimp pathogens and reports per-pathogen SimpleRatio
using a water control.

## Inputs
- `--reads` : folder or glob of FASTQ/FASTQ.GZ files, e.g. `data` or `data/*.fastq.gz` (not a comma-separated list)
- `--ref`   : optional reference FASTA; defaults to the bundled one
- `--water_id` : filename stem of the water control (default: `water_control`)

## Outputs
Written to `--out_dir` (default: `./results`):
- `bam/` : sorted BAM + BAI per sample
- `counts/` : `*.counts.tsv` (samtools idxstats), `*.bamstats.txt` and `*.alnstats.tsv`
- `summary/` :
  - `positive_samples.csv`
  - `sample_summary.csv` (includes the final two-target EHP interpretation)

The summary files are comma-separated. Multiple pathogens in one cell are joined with `;`, and
fields containing a comma, semicolon or quote are quoted.

## Identity and coverage

`positive_samples.csv` has three extra columns per pathogen, also written per sample (water control
included) to `counts/*.alnstats.tsv`. They are informational and do not affect POS/INC/NEG.

- `MeanIdentity_pct`: matching bases / alignment length including gaps, averaged over reads
- `MeanReadCov_pct`: aligned read bases / full read length (clipped bases count as unaligned), averaged over reads
- `RefCov_pct`: percent of the reference with at least one aligned base

They use primary alignments only (one per read) and are `NA` when a pathogen has none. `_Reads` and
`_SimpleRatio` use `samtools idxstats`, which also counts supplementary alignments, so `_Reads` can
be higher than `PrimaryReads` in `alnstats.tsv`.

## EHP interpretation

EHP is evaluated from the two independent targets `EHP_SSUrRNA` and
`EHP_spore-capsule` (SWP). `EHP_combined` is not used as a reference target.

- Both POS: `EHP_POSITIVE`
- SSU POS and SWP NEG/INC: `EHP_SUSPECT_SSU_ONLY`
- SSU NEG/INC and SWP POS: `EHP_SUSPECT_SWP_ONLY`
- Both NEG: `EHP_NEGATIVE`
- INC+NEG, NEG+INC, or INC+INC: `EHP_INCONCLUSIVE`

## Example run (local)
```bash
nextflow run main.nf -profile standard \
  --reads "data/*.fastq.gz" \
  --out_dir results
```


## Reference FASTA (bundled)

This workflow ships with a bundled reference at `assets/reference.fasta`, so you do **not** need to upload/provide `--ref` for normal runs.

- To use a different reference, either:
  - replace `assets/reference.fasta` in the workflow package, **or**
  - run with `--ref /path/to/your/custom.fasta` to override.
