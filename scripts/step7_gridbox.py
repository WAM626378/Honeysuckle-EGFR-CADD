# -*- coding: utf-8 -*-
# 任务6: 计算对接盒子的中心和尺寸(以原配体AQ4为锚点)
xs, ys, zs = [], [], []
with open("ligand_AQ4.pdb", encoding="utf-8") as f:
    for line in f:
        if line.startswith("HETATM"):
            xs.append(float(line[30:38]))   # x坐标在第31-38列
            ys.append(float(line[38:46]))
            zs.append(float(line[46:54]))

cx, cy, cz = sum(xs)/len(xs), sum(ys)/len(ys), sum(zs)/len(zs)
print(f"盒子中心: --center_x {cx:.2f} --center_y {cy:.2f} --center_z {cz:.2f}")
print(f"配体尺寸: {max(xs)-min(xs):.1f} x {max(ys)-min(ys):.1f} x {max(zs)-min(zs):.1f} Å")