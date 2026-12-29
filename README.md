# assembly-error-ml

**Can a model learn where a genome assembly is wrong, using only signals available without a
truth genome?**

In real projects nobody has a finished telomere-to-telomere (T2T) genome of the same person, so
assemblers' mistakes have to be guessed from indirect signs. The companion project
[hifiasm-vs-truth](https://github.com/lera-sy/hifiasm-vs-truth) produced 12 hifiasm assembly
haplotypes: 2 trios (HG002, KSA001) × 3 phasing modes (HiFi-only, trio, Hi-C). Both trios have
finished T2T genomes, so every base of every assembly can be labelled correct or wrong. This
project turns that into a supervised learning problem.

**Status: Phase 1 (labels, read mapping) done; Phase 2 (features) in progress.** Results and write-up follow.

## Plan

| Phase | What |
|---|---|
| 1a | **Labels.** Each assembly haplotype is aligned to both truth haplotypes. Every 10 kb window, in the assembly's own coordinates, gets: base errors, phasing differences (the other parent's exact base), indels, unaligned sequence, false duplications, and overlap with the truth's own low-confidence regions (excluded) |
| 1b | **Read mapping.** The child's HiFi reads are mapped to both haplotypes of each assembly at once |
| 2 | **Features without a truth.** Read depth and its spread, mapping quality, clipping, mismatches and mixed alleles; sequence context (GC, homopolymers, repeated k-mers); assembly k-mers missing from the reads |
| 3 | **Models.** Gradient boosting baseline, then a small 1D CNN on per-base tracks. Whole chromosomes held out (no leakage between neighbouring windows); precision-recall and calibration |
| 4 | **Benchmarks and transfer.** Against rule-based flaggers (Flagger, NucFlag) on the same windows; trained on HG002 (independent truth), tested on KSA001 (different read quality, a daughter) |

**Label caveat for KSA001:** its reference was built from the same HiFi reads, so its labels are
*differences against the reference*, not certain errors. Training uses HG002 only.

## Running it

The workflow uses the files kept from hifiasm-vs-truth (`config/config.yaml`, section `paths`):

- the assemblies and reference haplotypes, in `$VSC_DATA/hvt_keep/{trio}/`
- the 30× child HiFi reads

```bash
# set your Slurm account in profiles/vsc/config.yaml and slurm/run_snakemake.slurm
snakemake labels --profile profiles/vsc -n
sbatch --clusters=wice slurm/run_snakemake.slurm labels map_reads   # Phase 1
sbatch --clusters=wice slurm/run_snakemake.slurm features           # Phase 2
pytest -q tests            # synthetic checks of labels and features (needs mappy, pysam)
```
