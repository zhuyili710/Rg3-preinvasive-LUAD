#!/usr/bin/env python3
"""点8.3 修正：KEGG 过度富集改用单侧超几何检验 + BH 覆盖全部可检验通路。"""
import csv, os, urllib.request
from math import comb

ROOT = "/home/ubuntu/research_iris"
CACHE = os.path.join(ROOT, "kegg_cache")
os.makedirs(CACHE, exist_ok=True)

def kegg(path):
    f = os.path.join(CACHE, path.replace("/", "_") + ".txt")
    if not os.path.exists(f):
        with urllib.request.urlopen("https://rest.kegg.jp/" + path, timeout=300) as r:
            open(f, "wb").write(r.read())
    return [l.rstrip("\n").split("\t") for l in open(f) if l.strip()]

names = {p: n for p, n in kegg("list/pathway/hsa")}
sym = {}
for row in kegg("list/hsa"):
    if len(row) >= 4 and row[1] == "CDS":
        s = row[3].split(";")[0].split(",")[0].strip()
        if s and " " not in s:
            sym[row[0]] = s
members = {}
for p, g in kegg("link/hsa/pathway"):
    p = p.replace("path:", "")
    if g in sym:
        members.setdefault(p, set()).add(sym[g])

ds = {r["gene"] for r in csv.DictReader(open(os.path.join(ROOT, "DEG_onset_full.csv")))}
bg = set().union(*members.values()) & ds
paths = {p: m & bg for p, m in members.items() if len(m & bg) >= 5}
print("KEGG background:", len(bg), "| testable pathways:", len(paths))

def hypergeom_upper(k, N, K, n):
    lo, hi = max(0, n - (N - K)), min(K, n)
    return sum(comb(K, i) * comb(N - K, n - i) for i in range(k, hi + 1)) / comb(N, n)

def bh(ps):
    m = len(ps); order = sorted(range(m), key=lambda i: ps[i]); q = [0.0] * m; prev = 1.0
    for rank, i in reversed(list(enumerate(order, 1))):
        prev = min(prev, ps[i] * m / rank); q[i] = prev
    return q

def run(query, out):
    q = set(query) & bg
    N, n = len(bg), len(q)
    rows = []
    for p, m in paths.items():
        k = len(m & q)
        rows.append([p.replace("hsa", ""), names.get(p, p), k, len(m),
                     hypergeom_upper(k, N, len(m), n)])   # 全部 231 条都算 P（k=0 → P=1）
    fdr = bh([r[4] for r in rows])
    rows = [r + [f] for r, f in zip(rows, fdr)]
    rows.sort(key=lambda r: r[4])
    sig = sum(1 for r in rows if r[5] < 0.05)
    with open(os.path.join(ROOT, out), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["pathway_id", "pathway", "n_hit", "n_pathway", "p", "fdr"]); w.writerows(rows)
    print(f"{out}: mapped {n}; 显著(FDR<0.05) = {sig} 条")
    for r in rows[:4]:
        print(f"   {r[1][:55]:55s} k={r[2]} p={r[4]:.3g} fdr={r[5]:.3g}")

tg = {r["gene"] for r in csv.DictReader(open(os.path.join(ROOT, "rg3_targets_swisstarget.csv"))) if r["gene"] not in ("", "N/A", "N")}
br = [r["gene"] for r in csv.DictReader(open(os.path.join(ROOT, "bridge_genes.csv")))]
run(tg, "KEGG_targets_onesided.csv")
run(br, "KEGG_bridge22_onesided.csv")
