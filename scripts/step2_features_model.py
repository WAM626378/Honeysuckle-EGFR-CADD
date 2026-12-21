# -*- coding: utf-8 -*-
"""任务2: Morgan指纹 + 随机森林, EGFR活性预测基线模型"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit import RDLogger
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import train_test_split
from sklearn.metrics import r2_score, mean_squared_error

RDLogger.DisableLog("rdApp.*")

# ---------- 1. 读数据 ----------
df = pd.read_csv("E:\长期计划\AIDD\egfr-qsar\egfr_clean.csv")
print(f"分子数: {len(df)}")

# ---------- 2. SMILES -> Morgan指纹 ----------
def smiles_to_fp(s, radius=2, nbits=2048):
    """把一个SMILES转成Morgan指纹(0/1向量)"""
    mol = Chem.MolFromSmiles(s)
    fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius, nBits=nbits)
    return np.array(fp)

print("计算分子指纹...")
X = np.array([smiles_to_fp(s) for s in df["smiles"]])
y = df["pchembl_value"].values
print(f"特征矩阵: {X.shape}")   # (分子数, 2048)

# ---------- 3. 划分训练/测试集 (随机划分 8:2) ----------
X_train, X_test, y_train, y_test = train_test_split(
    X, y, test_size=0.2, random_state=42
)
print(f"训练集 {len(X_train)} / 测试集 {len(X_test)}")

# ---------- 4. 训练随机森林 ----------
print("训练随机森林(约1-3分钟)...")
rf = RandomForestRegressor(
    n_estimators=200,      # 200棵树
    n_jobs=-1,             # 用满所有CPU核
    random_state=42,
)
rf.fit(X_train, y_train)

# ---------- 5. 评估 ----------
y_pred = rf.predict(X_test)
r2 = r2_score(y_test, y_pred)
rmse = np.sqrt(mean_squared_error(y_test, y_pred))
print(f"\n===== 随机划分结果 =====")
print(f"R²   = {r2:.3f}")
print(f"RMSE = {rmse:.3f}")

# ---------- 6. 画预测值-真实值散点图 ----------
plt.figure(figsize=(6, 6))
plt.scatter(y_test, y_pred, alpha=0.3, s=8)
plt.plot([y.min(), y.max()], [y.min(), y.max()], "r--", lw=1.5)
plt.xlabel("Actual pChEMBL")
plt.ylabel("Predicted pChEMBL")
plt.title(f"RF on EGFR (random split)  R2={r2:.3f}  RMSE={rmse:.3f}")
plt.tight_layout()
plt.savefig("rf_random_scatter.png", dpi=200)
print("散点图已保存: rf_random_scatter.png")