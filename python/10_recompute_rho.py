#!/usr/bin/env python3
"""重算 snRNA 方向一致性 ρ 值（全转录组 library size），用于修正稿中 0.57/0.71。"""
import os, csv, math, statistics as st
import numpy as np
from scipy.stats import spearmanr

SN = "/home/ubuntu/research_iris/sn"
ROOT = "/home/ubuntu/research_iris"

# 1. 读 pseudobulk 原始 counts（999 基因）
rows = list(csv.reader(open(os.path.join(SN, "sn_pseudobulk_selected.csv"))))
genes = [r[0] for r in rows[1:]]
mat = {r[0]: [float(x) for x in r[1:]] for r in rows[1:]}
samples = rows[0][1:]

# 2. 全转录组 library size
umi_arr = np.load(os.path.join(SN, "sample_total_umi.npy"))
libsize = {samples[i]: float(umi_arr[i]) for i in range(len(samples))}

meta = list(csv.DictReader(open(os.path.join(SN, "sn_sample_meta.csv"))))
ORDER = ["NORMAL", "AAH", "AIS", "MIA", "LUAD"]

def stage_mean(v, stage):
    idx = [i for i, m in enumerate(meta) if m["stage"] == stage]
    return st.mean([v[i] for i in idx]) if idx else None

# 3. log2CPM（全转录组归一化）
logn = {g: [math.log2(mat[g][i] / libsize[samples[i]] * 1e6 + 1)
            for i in range(len(samples))] for g in genes}

# 4. bridge 基因
det = {r["gene"]: r for r in csv.DictReader(open(os.path.join(ROOT, "bridge_genes_detailed.csv")))}

def is_bridge(fdr, lfc):
    try:
        return float(fdr) < 0.05 and abs(float(lfc)) > 0.5
    except (ValueError, TypeError):
        return False

onset, prog = [], []
for g, r in det.items():
    if g not in logn:
        continue
    if is_bridge(r.get("onset_FDR"), r.get("onset_logFC")):
        a = stage_mean(logn[g], "NORMAL"); b = stage_mean(logn[g], "AAH")
        if a is not None and b is not None:
            onset.append((float(r["onset_logFC"]), b - a))
    if is_bridge(r.get("prog_FDR"), r.get("prog_logFC")):
        a = stage_mean(logn[g], "AAH"); b = stage_mean(logn[g], "LUAD")
        if a is not None and b is not None:
            prog.append((float(r["prog_logFC"]), b - a))

print(f"onset 组合数 = {len(onset)}, progression 组合数 = {len(prog)}")
rho_o, p_o = spearmanr([x[0] for x in onset], [x[1] for x in onset])
rho_p, p_p = spearmanr([x[0] for x in prog], [x[1] for x in prog])
print(f"onset Spearman ρ = {rho_o:.3f} (p={p_o:.3g})")
print(f"progression Spearman ρ = {rho_p:.3f} (p={p_p:.3g})")
