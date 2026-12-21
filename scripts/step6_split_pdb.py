# -*- coding: utf-8 -*-
# 任务6第二步: 把1M17.pdb拆成 蛋白/配体/水 三份
protein, ligand, n_water = [], [], 0

with open("1M17.pdb", encoding="utf-8") as f:
    for line in f:
        if line.startswith("ATOM"):
            protein.append(line)                    # 蛋白原子,留下
        elif line.startswith("HETATM"):
            resname = line[17:20].strip()           # 残基名在第18-20列
            if resname == "AQ4":
                ligand.append(line)                 # 厄洛替尼,留下
            elif resname == "HOH":
                n_water += 1                        # 水,数一下,扔掉

with open("protein.pdb", "w", encoding="utf-8") as f:
    f.writelines(protein)
with open("ligand_AQ4.pdb", "w", encoding="utf-8") as f:
    f.writelines(ligand)

print(f"蛋白原子数: {len(protein)}  (预期~2511)")
print(f"配体原子数: {len(ligand)}   (厄洛替尼,预期30个左右)")
print(f"丢弃水分子: {n_water} 个   (预期20)")