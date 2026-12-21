# -*- coding: utf-8 -*-
# 一致性分析: QSAR预测 vs Vina对接 的排名相关性
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
from rdkit import Chem

plt.rcParams["font.sans-serif"] = ["SimHei"]
plt.rcParams["axes.unicode_minus"] = False

qsar = pd.read_csv("lonicera_screening_results.csv")
vina = pd.read_csv("lonicera_vina_results.csv")
comp = pd.read_csv("lonicera_compounds.csv")

# 用smiles算重原子数 → 配体效率
def heavy_atoms(name):
    row = comp[(comp["name_cn"] == name) | (comp["name_en"] == name)]
    if len(row) == 0 or pd.isna(row.iloc[0]["smiles"]):
        return np.nan
    return Chem.MolFromSmiles(row.iloc[0]["smiles"]).GetNumHeavyAtoms()

df = qsar.merge(vina, on="name")
df["heavy_atoms"] = df["name"].apply(heavy_atoms)
df["ligand_eff"] = df["vina_affinity"] / df["heavy_atoms"]

# ---- Spearman秩相关: 全体 vs 仅域内 ----
rho_all, p_all = spearmanr(df["pred_pChEMBL"], df["vina_affinity"])
in_ad = df[df["max_similarity"] >= 0.3]
rho_ad, p_ad = spearmanr(in_ad["pred_pChEMBL"], in_ad["vina_affinity"])
print(f"全体{len(df)}个:  Spearman rho = {rho_all:.3f} (p={p_all:.3f})")
print(f"域内{len(in_ad)}个: Spearman rho = {rho_ad:.3f} (p={p_ad:.3f})")

# ---- 一致性散点图(论文图): 颜色=适用性域 ----
fig, ax = plt.subplots(figsize=(7, 6))
for ad, color, label in [(True, "#d62728", "适用性域内"),
                          (False, "#7f7f7f", "域外(存疑)")]:
    sub = df[(df["max_similarity"] >= 0.3) == ad]
    ax.scatter(sub["pred_pChEMBL"], sub["vina_affinity"],
               c=color, s=60, alpha=0.8, label=label)
for _, r in df.iterrows():
    ax.annotate(r["name"], (r["pred_pChEMBL"], r["vina_affinity"]),
                fontsize=7, alpha=0.7)
ax.axhline(-6.9, ls="--", c="green", alpha=0.5)
ax.text(df["pred_pChEMBL"].min(), -6.8, "厄洛替尼 -6.9", fontsize=8, color="green")
ax.set_xlabel("QSAR预测 pChEMBL")
ax.set_ylabel("Vina结合能 (kcal/mol)")
ax.set_title(f"QSAR vs Vina 一致性 (域内 rho={rho_ad:.2f})")
ax.legend()
plt.tight_layout()
plt.savefig("consistency_qsar_vina.png", dpi=200)
print("\n图已保存: consistency_qsar_vina.png")

df.to_csv("lonicera_full_analysis.csv", index=False, encoding="utf-8-sig")
print("汇总表已保存: lonicera_full_analysis.csv")