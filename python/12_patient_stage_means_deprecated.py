#!/usr/bin/env python3
"""患者层面重算 snRNA 相关性：样本层 vs 患者层（每个患者每个阶段一个均值，n=23）。"""
import os, csv, math, statistics as S
import numpy as np
from scipy.stats import spearmanr

SN = "/home/ubuntu/research_iris/sn"
ROOT = "/home/ubuntu/research_iris"

# 1. pseudobulk 原始 counts
rows = list(csv.reader(open(os.path.join(SN, "sn_pseudobulk_selected.csv"))))
genes = [r[0] for r in rows[1:]]
mat = {r[0]: [float(x) for x in r[1:]] for r in rows[1:]}
samples = rows[0][1:]

# 2. 全转录组 library size
umi = np.load(os.path.join(SN, "sample_total_umi.npy"))
lib = {samples[i]: float(umi[i]) for i in range(len(samples))}

meta = list(csv.DictReader(open(os.path.join(SN, "sn_sample_meta.csv"))))
# sample -> (patient, stage)
pat = {m["sample"]: m["patient"] for m in meta}
stg = {m["sample"]: m["stage"] for m in meta}

ORDER = ["NORMAL", "AAH", "AIS", "MIA", "LUAD"]

# 3. log2CPM
logn = {g: [math.log2(mat[g][i] / lib[samples[i]] * 1e6 + 1)
            for i in range(len(samples))] for g in genes}

# 4. 患者-阶段 均值（每个患者每个阶段一个均值）
#    patient-stage -> list of sample indices
ps_groups = {}
for i, s in enumerate(samples):
    ps_groups.setdefault((pat[s], stg[s]), []).append(i)
# 每个 (patient, stage) 的 log2CPM 均值
def ps_mean(g):
    return {(p, st): S.mean([logn[g][i] for i in idx])
            for (p, st), idx in ps_groups.items()}

# 5. 样本层 stage 均值（跨样本） vs 患者层 stage 均值（跨患者-阶段均值，患者等权）
def stage_means_sample(g):
    return {st: S.mean([logn[g][i] for i in range(len(samples)) if stg[samples[i]] == st])
            for st in ORDER}

def stage_means_patient(g):
    m = ps_mean(g)
    return {st: S.mean([v for (p, s), v in m.items() if s == st]) for st in ORDER}

# 6. 桥接基因方向 + ρ
det = {r["gene"]: r for r in csv.DictReader(open(os.path.join(ROOT, "bridge_genes_detailed.csv")))}

def is_bridge(fdr, lfc):
    try:
        return float(fdr) < 0.05 and abs(float(lfc)) > 0.5
    except (ValueError, TypeError):
        return False

for level, smfn in [("sample", stage_means_sample), ("patient", stage_means_patient)]:
    onset, prog = [], []
    for g, r in det.items():
        if g not in logn:
            continue
        sm = smfn(g)
        if is_bridge(r.get("onset_FDR"), r.get("onset_logFC")):
            if sm["NORMAL"] is not None and sm["AAH"] is not None:
                onset.append((float(r["onset_logFC"]), sm["AAH"] - sm["NORMAL"]))
        if is_bridge(r.get("prog_FDR"), r.get("prog_logFC")):
            if sm["AAH"] is not None and sm["LUAD"] is not None:
                prog.append((float(r["prog_logFC"]), sm["LUAD"] - sm["AAH"]))
    rho_o, p_o = spearmanr([x[0] for x in onset], [x[1] for x in onset])
    rho_p, p_p = spearmanr([x[0] for x in prog], [x[1] for x in prog])
    print(f"=== 基因层面 {level}-level (bridge {len(onset)} onset / {len(prog)} prog) ===")
    print(f"  onset Spearman ρ = {rho_o:.3f} (p={p_o:.3g})")
    print(f"  progression Spearman ρ = {rho_p:.3f} (p={p_p:.3g})")

# 7. ME18 模块分（149 基因均值）样本层 vs 患者层，与 stage 顺序的相关
mod = list(csv.reader(open(os.path.join(ROOT, "WGCNA_all_modules.csv"))))
me18 = [r[0] for r in mod[1:] if r[1] == "ME18"]
assert all(g in logn for g in me18), "ME18 基因不全在 pseudobulk"

def me18_score_sample(i):
    return S.mean([logn[g][i] for g in me18])

# 样本层
scores_s = [me18_score_sample(i) for i in range(len(samples))]
stages_s = [ORDER.index(stg[samples[i]]) for i in range(len(samples))]
rho_s, p_s = spearmanr(scores_s, stages_s)

# 患者层（患者-阶段均值）
m = {g: ps_mean(g) for g in me18}
ps_pairs = sorted(ps_groups.keys())
scores_p = [S.mean([m[g][(p, st)] for g in me18]) for (p, st) in ps_pairs]
stages_p = [ORDER.index(st) for (p, st) in ps_pairs]
rho_p, p_p = spearmanr(scores_p, stages_p)

print(f"\n=== ME18 模块分 === ")
print(f"  sample-level: n={len(scores_s)} Spearman ρ = {rho_s:.3f} (p={p_s:.3g})")
print(f"  patient-level: n={len(scores_p)} patient-stage pairs Spearman ρ = {rho_p:.3f} (p={p_p:.3g})")
