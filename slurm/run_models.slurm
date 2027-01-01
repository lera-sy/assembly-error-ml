#!/bin/bash
#SBATCH --job-name=aem-models
#SBATCH --clusters=wice
#SBATCH --partition=batch
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --output=results/model/models.%j.log
# Within-trio CV for all 6 assemblies, then HG002 -> KSA001 transfer per mode.
set -eo pipefail
source ~/.bashrc
conda activate "${VSC_DATA}/conda-envs/aem-model"
set -u
D="${VSC_SCRATCH_GPFS1}/aem/dataset"
S=workflow/scripts
for t in HG002 KSA001; do
  for m in trio hic hifi_only; do
    [ -s "results/model/$t.$m/summary.json" ] && continue
    python $S/train_model.py --data $D/$t.$m.hap1.tsv.gz $D/$t.$m.hap2.tsv.gz \
      --loci config/repeat_loci.tsv --trio $t --mode $m --out results/model/$t.$m
  done
done
for m in trio hic hifi_only; do
  python $S/transfer_model.py --train $D/HG002.$m.hap1.tsv.gz $D/HG002.$m.hap2.tsv.gz --train-trio HG002 \
    --test $D/KSA001.$m.hap1.tsv.gz $D/KSA001.$m.hap2.tsv.gz --test-trio KSA001 \
    --mode $m --loci config/repeat_loci.tsv --out results/transfer/KSA001.$m
done
