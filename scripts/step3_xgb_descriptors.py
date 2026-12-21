# -*- coding: utf-8 -*-
# 任务3：XGBoost对比 + 指纹&描述符双特征融合
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
from sklearn.model_selection import train_test_split
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import r2_score, mean_squared_error
from xgboost import XGBRegressor

df = pd.read_csv("E:\长期计划\AIDD\egfr-qsar\egfr_clean.csv")
print(f"载入 {len(df)} 个分子")

# ---- 特征1：Morgan指纹(和任务2一样) ----
def mol2fp(smi):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=2048)
    return np.array(fp)

# ---- 特征2：RDKit理化描述符 ----
def mol2desc(smi):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    return [
        Descriptors.MolWt(mol),          # 分子量
        Descriptors.MolLogP(mol),        # 脂溶性(logP)
        Descriptors.TPSA(mol),           # 极性表面积
        Descriptors.NumHDonors(mol),     # 氢键供体数
        Descriptors.NumHAcceptors(mol),  # 氢键受体数
        Descriptors.NumRotatableBonds(mol),  # 可旋转键数
        Descriptors.NumAromaticRings(mol),   # 芳香环数
        Descriptors.FractionCSP3(mol),   # sp3碳比例
    ]

X_fp, X_desc, y = [], [], []
for smi, val in zip(df["smiles"], df["pchembl_value"]):
    fp = mol2fp(smi)
    de = mol2desc(smi)
    if fp is not None and de is not None:
        X_fp.append(fp); X_desc.append(de); y.append(val)

X_fp   = np.array(X_fp)
X_desc = np.array(X_desc)
X_both = np.hstack([X_fp, X_desc])   # 拼接 = 双特征融合
y = np.array(y)
print(f"指纹维度{X_fp.shape[1]} + 描述符{X_desc.shape[1]} = 融合后{X_both.shape[1]}")

# 用同一个种子划分,保证三个模型公平对比
idx = np.arange(len(y))
tr, te = train_test_split(idx, test_size=0.2, random_state=42)

def evaluate(model, X, name):
    model.fit(X[tr], y[tr])
    pred = model.predict(X[te])
    r2 = r2_score(y[te], pred)
    rmse = np.sqrt(mean_squared_error(y[te], pred))
    print(f"{name:35s}  R2={r2:.3f}  RMSE={rmse:.3f}")
    return r2, rmse, pred

print("\n=== 三场比赛,同一起跑线 ===")
evaluate(RandomForestRegressor(n_estimators=200, n_jobs=-1, random_state=42),
         X_fp, "RF / 只用指纹(任务2基线)")
evaluate(XGBRegressor(n_estimators=500, max_depth=8, learning_rate=0.1,
                      n_jobs=-1, random_state=42, tree_method="hist"),
         X_fp, "XGBoost / 只用指纹")
best_r2, best_rmse, best_pred = evaluate(
    XGBRegressor(n_estimators=500, max_depth=8, learning_rate=0.1,
                 n_jobs=-1, random_state=42, tree_method="hist"),
    X_both, "XGBoost / 指纹+描述符融合")

# 画冠军模型的散点图
plt.figure(figsize=(6, 6))
plt.scatter(y[te], best_pred, alpha=0.3, s=8)
plt.plot([4, 11], [4, 11], "r--")
plt.xlabel("Actual pChEMBL"); plt.ylabel("Predicted pChEMBL")
plt.title(f"XGB fused  R2={best_r2:.3f}  RMSE={best_rmse:.3f}")
plt.savefig("xgb_fused_scatter.png", dpi=150)
print("\n散点图已保存: xgb_fused_scatter.png")