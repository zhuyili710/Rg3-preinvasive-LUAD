#!/usr/bin/env python3
"""患者层面 delta（配对）重算 snRNA 相关性，替代 'patient-stage means'。

对每个患者算窗口内配对 delta（onset=AAH−NL, progression=LUAD−AAH），
只保留同时有两端样本的患者（paired），再与 bulk logFC 相关 / 报告 ME18 中位 delta。
另跑 mixed model（stage 固定, patient 随机）作稳健性检查。
"""
import os, csv, math, statistics as S
import numpy as np
from scipy.stats import spearmanr, wilcoxon

SN = "/home/ubuntu/research_iris/sn"
ROOT = "/home/ubuntu/research_iris"

rows = list(csv.reader(open(os.path.join(SN, "sn_pseudobulk_selected.csv"))))
genes = [r[0] for r in rows[1:]]
mat = {r[0]: [float(x) for x in r[1:]] for r in rows[1:]}
samples = rows[0][1:]

umi = np.load(os.path.join(SN, "sample_total_umi.npy"))
lib = {samples[i]: float(umi[i]) for i in range(len(samples))}

meta = list(csv.DictReader(open(os.path.join(SN, "sn_sample_meta.csv"))))
pat = {m["sample"]: m["patient"] for m in meta}
stg = {m["sample"]: m["stage"] for m in meta}

logn = {g: [math.log2(mat[g][i] / lib[samples[i]] * 1e6 + 1)
            for i in range(len(samples))] for g in genes}

# 每个患者每阶段的样本索引
from collections import defaultdict
ps_idx = defaultdict(list)
for i, s in enumerate(samples):
    ps_idx[(pat[s], stg[s])].append(i)

# 每个患者的可用阶段
pat_stages = defaultdict(set)
for (p, st), idx in ps_idx.items():
    pat_stages[p].add(st)

def patient_mean(g, p, st):
    idx = ps_idx.get((p, st), [])
    return S.mean([logn[g][i] for i in idx]) if idx else None

# 配对 delta 患者名单
onset_pats = sorted(p for p in pat_stages if {"NORMAL", "AAH"} <= pat_stages[p])
prog_pats = sorted(p for p in pat_stages if {"AAH", "LUAD"} <= pat_stages[p])
print(f"onset 配对患者 n={len(onset_pats)}: {onset_pats}")
print(f"progression 配对患者 n={len(prog_pats)}: {prog_pats}")

det = {r["gene"]: r for r in csv.DictReader(open(os.path.join(ROOT, "bridge_genes_detailed.csv")))}

def is_bridge(fdr, lfc):
    try:
        return float(fdr) < 0.05 and abs(float(lfc)) > 0.5
    except (ValueError, TypeError):
        return False

# --- 基因层面：patient-level delta 再相关 ---
for win, lo, hi, fdrk, lfck in [("onset", "NORMAL", "AAH", "onset_FDR", "onset_logFC"),
                                ("progression", "AAH", "LUAD", "prog_FDR", "prog_logFC")]:
    pats = onset_pats if win == "onset" else prog_pats
    bulk_lfc, sn_delta = [], []
    for g, r in det.items():
        if g not in logn or not is_bridge(r.get(fdrk), r.get(lfck)):
            continue
        # 每患者 delta 的均值（跨配对患者）
        deltas = []
        for p in pats:
            a = patient_mean(g, p, lo); b = patient_mean(g, p, hi)
            if a is not None and b is not None:
                deltas.append(b - a)
        if deltas:
            bulk_lfc.append(float(r[lfck]))
            sn_delta.append(S.mean(deltas))
    rho, p = spearmanr(bulk_lfc, sn_delta)
    print(f"\n=== 基因层面 patient-delta {win} (n_genes={len(bulk_lfc)}, n_patients={len(pats)}) ===")
    print(f"  Spearman ρ = {rho:.3f} (p={p:.3g})")

# --- ME18 模块分：patient-level delta ---
mod = list(csv.reader(open(os.path.join(ROOT, "WGCNA_all_modules.csv"))))
me18 = [r[0] for r in mod[1:] if r[1] == "ME18"]
assert all(g in logn for g in me18), "ME18 基因不全"

def me18_patient_mean(p, st):
    return S.mean([patient_mean(g, p, st) for g in me18 if patient_mean(g, p, st) is not None])

print("\n=== ME18 patient-level delta（配对）===")
for win, lo, hi, pats in [("onset", "NORMAL", "AAH", onset_pats),
                          ("progression", "AAH", "LUAD", prog_pats)]:
    deltas = []
    for p in pats:
        a = me18_patient_mean(p, lo); b = me18_patient_mean(p, hi)
        if a is not None and b is not None:
            deltas.append(b - a)
    deltas = np.array(deltas)
    print(f"  {win}: n={len(deltas)}, median Δ={np.median(deltas):.3f}, mean Δ={deltas.mean():.3f}, "
          f"负delta比例={np.mean(deltas < 0):.2f} ({sum(deltas < 0)}/{len(deltas)})")

# --- ME18 mixed model (stage 固定, patient 随机) ---
print("\n=== ME18 mixed model (statsmodels MixedLM) ===")
try:
    import statsmodels.api as sm
    from statsmodels.regression.mixed_linear_model import MixedLM
    score = np.array([S.mean([logn[g][i] for g in me18]) for i in range(len(samples))])
    stages = [stg[s] for s in samples]
    patients = [pat[s] for s in samples]
    import pandas as pd
    df = pd.DataFrame({"score": score, "stage": stages, "patient": patients})
    # 有序 stage（数值 rank）
    order = {"NORMAL": 0, "AAH": 1, "AIS": 2, "MIA": 3, "LUAD": 4}
    df["stage_rank"] = df["stage"].map(order)
    md = MixedLM.from_formula("score ~ stage_rank", df, groups=df["patient"])
    mdf = md.fit(reml=True)
    print(mdf.summary().tables[1])
    print("stage_rank 系数 p:", mdf.pvalues.get("stage_rank", "NA"))
except Exception as e:
    print("mixed model 失败:", e)
