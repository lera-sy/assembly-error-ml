#!/usr/bin/env python3
"""Train on one trio's windows (e.g. HG002), score another trio (e.g. KSA001).

Same targets, features and exclusions as train_model.py. Held-out repeat
loci of both trios are left out of training; the test trio's held-out loci
are reported as named cases (score and percentile among its windows).

Usage:
  transfer_model.py --train HG002.trio.hap1.tsv.gz HG002.trio.hap2.tsv.gz --train-trio HG002 \
      --test KSA001.trio.hap1.tsv.gz KSA001.trio.hap2.tsv.gz --test-trio KSA001 \
      --mode trio --loci config/repeat_loci.tsv --out results/transfer/KSA001.trio
"""
import argparse
import json
import os

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

from train_model import FEATS, load, model, targets


def mark_held(df, loci, trio, mode, window):
    L = loci[(loci.trio == trio) & (loci["mode"] == mode) & (loci.held_out == 1)]
    names = {(r.hap, r.contig, int(r.position) // window * window): r.locus for r in L.itertuples()}
    keys = list(zip(df.hap, df.contig, df.start))
    df["held_out"] = [k in names for k in keys]
    df["locus"] = [names.get(k, "") for k in keys]
    return df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--train", nargs="+", required=True)
    ap.add_argument("--train-trio", required=True)
    ap.add_argument("--test", nargs="+", required=True)
    ap.add_argument("--test-trio", required=True)
    ap.add_argument("--mode", required=True)
    ap.add_argument("--loci", required=True)
    ap.add_argument("--window", type=int, default=10000)
    ap.add_argument("--min-scored", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    loci = pd.read_csv(a.loci, sep="\t", comment="#")
    tr = mark_held(load(a.train), loci, a.train_trio, a.mode, a.window)
    te = mark_held(load(a.test), loci, a.test_trio, a.mode, a.window)

    summary, cases = {}, te.loc[te.held_out, ["locus", "hap", "contig", "start"]].copy()
    preds = te[["hap", "contig", "start", "end"]].copy()
    ttr, tte = targets(tr, a.min_scored), targets(te, a.min_scored)
    for name in ttr:
        ytr, mtr = ttr[name]
        yte, mte = tte[name]
        clf = model(a.seed).fit(tr.loc[mtr, FEATS].values, ytr[mtr].values.astype(int))
        p = clf.predict_proba(te[FEATS].values)[:, 1]
        preds[f"{name}_label"] = np.where(mte, yte.astype(int), -1)
        preds[f"{name}_score"] = p
        y, s = yte[mte].values.astype(int), p[mte.values]
        summary[name] = {"n": int(len(y)), "positives": int(y.sum()), "prevalence": float(y.mean()),
                         "pr_auc": float(average_precision_score(y, s)),
                         "roc_auc": float(roc_auc_score(y, s))}
        ps = p[te.held_out.values]
        cases[f"{name}_score"] = ps
        cases[f"{name}_pct"] = [100 * (p < v).mean() for v in ps]
    summary["held_out_loci"] = cases.round(4).to_dict(orient="records")
    preds.to_csv(os.path.join(a.out, "predictions.tsv.gz"), sep="\t", index=False)
    with open(os.path.join(a.out, "summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
