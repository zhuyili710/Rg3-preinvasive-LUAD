#!/usr/bin/env python3
"""KDR 格点中心敏感性测试：中心平移 ±2 Å 重对接 Rg3，验证 -4.1 是否稳健。"""
import subprocess, re, os

REC = "/home/ubuntu/research_iris/docking/4AG8_rec.pdbqt"
LIG = "/home/ubuntu/research_iris/docking/rg3.pdbqt"
if not os.path.exists(LIG):
    LIG = "/home/ubuntu/research_iris/docking/rg3_lig.pdbqt"
BOX = 20.0
EXH = 32

# axitinib 质心（原中心）
xs = ys = zs = [], [], []
xs, ys, zs = [], [], []
for l in open("/home/ubuntu/research_iris/docking/4AG8.pdb"):
    if l.startswith("HETATM") and l[17:20].strip() == "AXI":
        xs.append(float(l[30:38])); ys.append(float(l[38:46])); zs.append(float(l[46:54]))
cx, cy, cz = sum(xs)/len(xs), sum(ys)/len(ys), sum(zs)/len(zs)
print(f"原中心 {cx:.2f} {cy:.2f} {cz:.2f}", flush=True)

shifts = [(0,0,0), (2,2,2), (-2,-2,-2)]
for i, (sx, sy, sz) in enumerate(shifts):
    out = f"/tmp/kdr_shift{i}.pdbqt"
    cmd = (f"vina --receptor {REC} --ligand {LIG} "
           f"--center_x {cx+sx:.2f} --center_y {cy+sy:.2f} --center_z {cz+sz:.2f} "
           f"--size_x {BOX} --size_y {BOX} --size_z {BOX} "
           f"--exhaustiveness {EXH} --num_modes 9 --out {out}")
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    best = None
    for line in (r.stdout or "").splitlines():
        p = line.split()
        if len(p) >= 2 and p[0] == "1":
            best = float(p[1]); break
    print(f"中心平移 ({sx:+d},{sy:+d},{sz:+d}) -> 最佳结合能 {best}", flush=True)
