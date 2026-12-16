# What this copy adds

This is a modified copy of [kennethban/varcall-rs](https://github.com/kennethban/varcall-rs) (MIT License, see `LICENSE` and `NOTICE`), taken at commit `20f034e`.

## 1. More HaplotypeCaller settings
Upstream accepts only a few HaplotypeCaller arguments and fixes the rest at GATK's defaults. Here the settings used by SN107 (Minos) can all be changed with GATK's own argument names, for example:

```
--min-base-quality-score  --base-quality-score-threshold  --minimum-mapping-quality  --standard-min-confidence-threshold-for-calling
--min-pruning  --min-dangling-branch-length  --active-probability-threshold  --assembly-region-padding  --max-assembly-region-size
--pcr-indel-model  --pair-hmm-gap-continuation-penalty  --phred-scaled-global-read-mismapping-rate  --heterozygosity
```
The code is in `variant-rs/src/tune.rs` and `variant-rs/src/gatk_cli.rs`.

Checked against 25 saved GATK 4.5.0.0 runs with 1 to 22 settings changed: same variants and genotypes in all 25. 31 of 471,764 records differed in side numbers only.

## 2. Trace output (off unless the variable is set)
- `VARIANT_RS_TRACE=file`: every event that reaches genotyping
- `VARIANT_RS_ASM_TARGETS=positions` with `VARIANT_RS_ASM_TRACE=file`: assembly input and result of the regions holding those positions

## 3. Quick scorer
`scorer/quick_score.py` needs only Python 3.

```
python3 scorer/quick_score.py ROUND_FOLDER --ref reference.fa calls.vcf.gz
```
`ROUND_FOLDER` holds `round.json`, `truth.vcf.gz` and `mutations.vcf.gz`. Against 2,204 official results it was off by +0.02 on average, and the difference between two configs was off by 0.02 on average (0.19 at worst). Confirm final choices with the official scorer.

## Build with the GPU PairHMM
Needs Rust, htslib and the CUDA toolkit; see `docs/building.md`.

```
make -C variant-rs/cuda-pairhmm
cargo build --release -p variant-rs
target/release/variant-rs HaplotypeCaller -R ref.fa -I in.bam -O out.vcf.gz -L chr6:1-1000000 --threads 4 --pairhmm cuda
```
Leave out the `make` step for a CPU-only build and use `--pairhmm cpu`. CPU and GPU output were identical on the round tested.
