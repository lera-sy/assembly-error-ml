#!/usr/bin/env python3
"""Train truth-free assembly-error classifiers on 10 kb window datasets.

Labels come from the truth genome (label_windows.py); features do not
(build_dataset.py). Three targets per window:

  base_error    any SNV or indel that matches neither parent
  phasing_diff  any SNV or indel that matches the other parent
  structural    duplicated, unaligned or multiply aligned bases

Windows overlapping truth issues are dropped. Base/phasing targets use
windows with >= --min-scored bp scored. The named lost-allele repeat
windows (config/repeat_loci.tsv, held_out == 1) are never trained on;
they are scored by the final model and written out as test cases.

Cross-validation is grouped by haplotype:contig, so no contig is split
between train and test.

Usage:
  train_model.py --data HG002.trio.hap1.tsv.gz HG002.trio.hap2.tsv.gz \
      --loci config/repeat_loci.tsv --trio HG002 --mode trio --out results/model/HG002.trio
"""
import argparse
import json
import os

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold

FEATS = ["gc", "hp10", "log_contig_len", "log_dist_end", "depth", "depth_q20",
         "rel_depth", "frac_q0_depth", "starts", "supp_rate", "mapq0_rate",
         "mean_mapq", "clip_events", "nm_rate", "het_calls", "homalt_calls",
         "indel_calls", "asm_only_kmer_bp", "max_indel_reads", "max_indel_share",
         "abs_indel_len"]


def load(paths):
    out = []
    for p in paths:
        d = pd.read_csv(p, sep="\t")
        d["hap"] = "hap1" if ".hap1." in os.path.basename(p) else "hap2"
        out.append(d)
    df = pd.concat(out, ignore_index=True)
    df["log_dist_end"] = np.log10(df.dist_end + 1)
    df["abs_indel_len"] = df.max_indel_len.abs()
    return df


def targets(df, min_scored):
    base = (df.issue_bp == 0) & ~df.held_out
    scored = base & (df.scored_bp >= min_scored)
    return {
        "base_error": ((df.snv_err + df.indel_err) > 0, scored),
        "phasing_diff": ((df.snv_phase + df.indel_phase) > 0, scored),
        "structural": ((df.dup_bp > 0) | (df.unaligned_bp > 0) | (df.multi_bp > 0), base),
    }


def model(seed):
    return HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05,
                                          max_leaf_nodes=31, l2_regularization=1.0,
                                          random_state=seed)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", nargs="+", required=True)
    ap.add_argument("--loci", required=True)
    ap.add_argument("--trio", required=True)
    ap.add_argument("--mode", required=True)
    ap.add_argument("--window", type=int, default=10000)
    ap.add_argument("--min-scored", type=int, default=5000)
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    df = load(a.data)
    loci = pd.read_csv(a.loci, sep="\t", comment="#")
    L = loci[(loci.trio == a.trio) & (loci["mode"] == a.mode) & (loci.held_out == 1)]
    held = {(r.hap, r.contig, int(r.position) // a.window * a.window) for r in L.itertuples()}
    df["held_out"] = [(h, c, s) in held for h, c, s in zip(df.hap, df.contig, df.start)]
    groups = (df.hap + ":" + df.contig).values

    summary, preds = {}, df[["hap", "contig", "start", "end"]].copy()
    for name, (y, m) in targets(df, a.min_scored).items():
        X, yy, g = df.loc[m, FEATS].values, y[m].values.astype(int), groups[m.values]
        oof = np.full(len(yy), np.nan)
        for tr, te in GroupKFold(n_splits=a.folds).split(X, yy, g):
            clf = model(a.seed).fit(X[tr], yy[tr])
            oof[te] = clf.predict_proba(X[te])[:, 1]
        preds[f"{name}_label"] = np.where(m, y.astype(int), -1)
        preds[f"{name}_oof"] = np.nan
        preds.loc[m, f"{name}_oof"] = oof
        final = model(a.seed).fit(X, yy)
        preds[f"{name}_full"] = final.predict_proba(df[FEATS].values)[:, 1]
        summary[name] = {"n": int(len(yy)), "positives": int(yy.sum()),
                         "prevalence": float(yy.mean()),
                         "pr_auc": float(average_precision_score(yy, oof)),
                         "roc_auc": float(roc_auc_score(yy, oof))}
    preds["held_out"] = df.held_out.values
    preds.to_csv(os.path.join(a.out, "predictions.tsv.gz"), sep="\t", index=False)
    with open(os.path.join(a.out, "summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
