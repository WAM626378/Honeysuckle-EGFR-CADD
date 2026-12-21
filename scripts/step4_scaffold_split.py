# -*- coding: utf-8 -*-
# 任务4：Scaffold Split 诚实评估 —— 模型见到"全新骨架"时还剩几成功力
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.model_selection import train_test_split
from sklearn.metrics import r2_score, mean_squared_error
from xgboost import XGBRegressor
from collections import defaultdict

df = pd.read_csv("egfr_clean.csv")
print(f"载入 {len(df)} 个分子")

# ---- 提取每个分子的Murcko骨架 ----
def get_scaffold(smi):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return ""
    return MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)

df["scaffold"] = df["smiles"].apply(get_scaffold)
n_scaf = df["scaffold"].nunique()
print(f"共 {n_scaf} 种骨架,平均每个骨架 {len(df)/n_scaf:.1f} 个分子")

# ---- 按骨架分组划分:同骨架的分子必须全进同一侧 ----
scaf2idx = defaultdict(list)
for i, s in enumerate(df["scaffold"]):
    scaf2idx[s].append(i)
groups = sorted(scaf2idx.values(), key=len, reverse=True)  # 大骨架优先

train_idx, test_idx = [], []
for g in groups:
    if len(train_idx) < 0.8 * len(df):
        train_idx += g
    else:
        test_idx += g
print(f"骨架划分: 训练集 {len(train_idx)} / 测试集 {len(test_idx)}")

# ---- 特征:和任务3完全一样的指纹+描述符融合 ----
def mol2fp(smi):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    return np.array(AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=2048))

def mol2desc(smi):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    return [Descriptors.MolWt(mol), Descriptors.MolLogP(mol), Descriptors.TPSA(mol),
            Descriptors.NumHDonors(mol), Descriptors.NumHAcceptors(mol),
            Descriptors.NumRotatableBonds(mol), Descriptors.NumAromaticRings(mol),
            Descriptors.FractionCSP3(mol)]

X, y = [], []
for smi, val in zip(df["smiles"], df["pchembl_value"]):
    fp, de = mol2fp(smi), mol2desc(smi)
    if fp is not None and de is not None:
        X.append(np.hstack([fp, de])); y.append(val)
X, y = np.array(X), np.array(y)

# ---- 用任务3的冠军模型,在骨架划分上重考一次 ----
model = XGBRegressor(n_estimators=500, max_depth=8, learning_rate=0.1,
                     n_jobs=-1, random_state=42, tree_method="hist")
model.fit(X[train_idx], y[train_idx])
pred = model.predict(X[test_idx])
r2 = r2_score(y[test_idx], pred)
rmse = np.sqrt(mean_squared_error(y[test_idx], pred))
print(f"\n=== Scaffold Split ===")
print(f"R2 = {r2:.3f}   RMSE = {rmse:.3f}")
print(f"(对比任务3随机划分: R2 = 0.714)")

plt.figure(figsize=(6, 6))
plt.scatter(y[test_idx], pred, alpha=0.3, s=8)
plt.plot([4, 11], [4, 11], "r--")
plt.xlabel("Actual pChEMBL"); plt.ylabel("Predicted pChEMBL")
plt.title(f"XGB fused / Scaffold Split  R2={r2:.3f}")
plt.savefig("scaffold_split_scatter.png", dpi=150)
print("散点图已保存: scaffold_split_scatter.png")