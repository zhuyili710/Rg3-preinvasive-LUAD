#!/usr/bin/env python3
"""GSE282617 作为第三个独立队列，验证 22 个桥接基因的方向一致性。"""
import csv, gzip, math

BRIDGE = {
    "APP": ("onset", -0.55, -0.18), "CA4": ("both", -1.35, -2.13),
    "CNR1": ("both", 0.74, -1.26), "CXCR1": ("onset", -1.25, -0.67),
    "DCTPP1": ("onset", 0.59, 0.12), "F2RL1": ("both", 0.95, 0.88),
    "HSP90AA1": ("progression", -0.30, 0.52), "IDH1": ("onset", 0.94, 0.21),
    "KDR": ("onset", -0.89, -0.25), "MAOB": ("onset", -0.58, -0.32),
    "NOTCH1": ("progression", -0.45, -0.51), "PGR": ("onset", -0.56, -0.31),
    "PLA2G1B": ("progression", 0.37, -1.81), "PRKCE": ("both", -0.74, -0.94),
    "PRKCH": ("onset", -0.65, -0.10), "PRKCQ": ("progression", 0.05, -1.13),
    "SSTR4": ("progression", -0.25, -0.72), "SYNJ2": ("progression", -0.32, 0.84),
    "TLR2": ("both", 1.03, -0.84), "TLR4": ("onset", -0.70, -0.17),
    "TTL": ("onset", -0.53, -0.18), "VDR": ("onset", 0.57, 0.09),
}
ONSET_SIG = {"APP","CA4","CNR1","CXCR1","DCTPP1","F2RL1","IDH1","KDR","MAOB",
             "PGR","PRKCE","PRKCH","TLR2","TLR4","TTL","VDR"}
PROG_SIG = {"CA4","CNR1","F2RL1","HSP90AA1","NOTCH1","PLA2G1B","PRKCE","PRKCQ",
            "SSTR4","SYNJ2","TLR2"}

data = {}  # gene -> {group: [values]}
group_counts = {}
with gzip.open("GSE282617_processed_data.csv.gz", "rt") as f:
    r = csv.reader(f)
    header = next(r)
    col_group = []
    for h in header:
        if h.startswith("FPKM."):
            g = "".join(c for c in h.split(".")[1] if not c.isdigit())
            col_group.append(g)
        else:
            col_group.append(None)
    for row in r:
        gn = row[1]
        if gn not in BRIDGE:
            continue
        d = {}
        for i, g in enumerate(col_group):
            if g:
                if g == "WYA":  # 原始数据一个 AIS 样本列名笔误 FPKM.WYA12 → 实为 YWA12
                    g = "YWA"
                d.setdefault(g, []).append(float(row[i]))
                group_counts[g] = group_counts.get(g, 0) + 1
        data[gn] = d

print("各组样本数:", {g: c//len(BRIDGE) for g, c in group_counts.items()})

def mean(gene, g):
    v = data[gene].get(g, [])
    return sum(v)/len(v) if v else 0.0

def log2fc(a, b, pc=1.0):
    return math.log2((a+pc)/(b+pc))

print(f"\n{'gene':10} {'窗口':5} {'发现logFC(on/prog)':>18} {'GSE282617 on(正常→AIS)':>14} {'prog(AIS→IAC)':>14}  一致?")
onset_conc, prog_conc = [], []
ox, oy, px, py = [], [], [], []

for gene in sorted(BRIDGE):
    win, on, pr = BRIDGE[gene]
    o3 = log2fc(mean(gene,"YWA"), mean(gene,"ZCF"))
    p3 = log2fc(mean(gene,"JRX"), mean(gene,"YWA"))
    tag = ""
    if gene in ONSET_SIG:
        ok = (o3 > 0) == (on > 0)
        onset_conc.append(ok); ox.append(on); oy.append(o3)
        tag += ("✓" if ok else "✗") + "o "
    if gene in PROG_SIG:
        ok = (p3 > 0) == (pr > 0)
        prog_conc.append(ok); px.append(pr); py.append(p3)
        tag += ("✓" if ok else "✗") + "p"
    print(f"{gene:10} {win:5} {on:8.2f}/{pr:6.2f}   {o3:14.2f} {p3:14.2f}  {tag}")

def spearman(xs, ys):
    rx = [sorted(xs).index(v) for v in xs]
    ry = [sorted(ys).index(v) for v in ys]
    n = len(xs); d2 = sum((rx[i]-ry[i])**2 for i in range(n))
    return 1 - 6*d2/(n*(n*n-1)) if n > 1 else 0.0

print(f"\n=== 结果 ===")
print(f"onset 窗口 (正常→AIS)：{sum(onset_conc)}/{len(onset_conc)} 一致；Spearman ρ = {spearman(ox,oy):.3f}")
print(f"progression 窗口 (AIS→IAC)：{sum(prog_conc)}/{len(prog_conc)} 一致；Spearman ρ = {spearman(px,py):.3f}")
tot = onset_conc + prog_conc
print(f"总计 {sum(tot)}/{len(tot)} 基因-窗口对方向一致 ({100*sum(tot)/len(tot):.1f}%)")
