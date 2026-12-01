#!/usr/bin/env python3
"""点2a/2c：重跑对接 exhaustiveness=32、网格 25->20Å，5 靶点。
复用已有受体 *_rec.pdbqt 与 rg3.pdbqt；共晶配体中心从原始 .pdb 重算。
"""
import subprocess, csv, os

D = "/home/ubuntu/research_iris/docking"
TARGETS = {"3FW3": "CA4", "2V5Z": "MAOB", "1T0L": "IDH1", "6NJS": "STAT3", "4AG8": "KDR"}
LIG_RES = {"3FW3": "ETS", "2V5Z": "SAG", "1T0L": "ICT", "6NJS": "KQV", "4AG8": "AXI"}
LIG = os.path.join(D, "rg3.pdbqt")
BOX = 20.0
EXH = 32

def run(cmd):
    return subprocess.run(cmd, shell=True, capture_output=True, text=True)

def ligand_centroid(pdb, res):
    xs, ys, zs = [], [], []
    for line in open(pdb):
        if line.startswith("HETATM") and line[17:20].strip() == res:
            xs.append(float(line[30:38])); ys.append(float(line[38:46])); zs.append(float(line[46:54]))
    if not xs:
        raise SystemExit(f"{pdb}: 找不到共晶配体 {res}")
    return sum(xs)/len(xs), sum(ys)/len(ys), sum(zs)/len(zs)

results = []
for pdb, name in TARGETS.items():
    cx, cy, cz = ligand_centroid(os.path.join(D, pdb + ".pdb"), LIG_RES[pdb])
    rec = os.path.join(D, pdb + "_rec.pdbqt")
    out = os.path.join(D, pdb + "_dock_v2.pdbqt")
    r = run(f"vina --receptor {rec} --ligand {LIG} --center_x {cx:.2f} --center_y {cy:.2f} "
            f"--center_z {cz:.2f} --size_x {BOX} --size_y {BOX} --size_z {BOX} "
            f"--exhaustiveness {EXH} --num_modes 9 --out {out}")
    best = None
    for line in (r.stdout or "").splitlines():
        p = line.split()
        if len(p) >= 2 and p[0] == "1":
            best = float(p[1]); break
    if best is None:
        print(f"!! {name}: 未解析。stdout尾: {(r.stdout or '')[-200:]}")
    print(f"  {name:6} 最佳结合能 {best} kcal/mol (exh={EXH}, box={BOX}Å)", flush=True)
    results.append((name, pdb, best))

with open(os.path.join(D, "docking_results_v2.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["target", "pdb", "best_affinity_kcal_mol", "exhaustiveness", "box_A"])
    for name, pdb, best in results:
        w.writerow([name, pdb, best, EXH, BOX])

print("\n=== 汇总（exhaustiveness=32, grid=20Å）===")
for name, pdb, best in sorted(results, key=lambda x: (x[2] is None, x[2])):
    print(f"{name:6}  {best} kcal/mol")
