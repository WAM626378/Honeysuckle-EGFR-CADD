# -*- coding: utf-8 -*-
# 任务5：用QSAR模型筛选金银花成分 + 适用性域(AD)分析
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, Descriptors
from xgboost import XGBRegressor

plt.rcParams["font.sans-serif"] = ["SimHei"]  # 中文显示
plt.rcParams["axes.unicode_minus"] = False

# ---- 1. 载入训练集并重建冠军模型 ----
train = pd.read_csv("egfr_clean.csv")
print(f"训练集 {len(train)} 个分子")

def mol2desc(mol):
    return [Descriptors.MolWt(mol), Descriptors.MolLogP(mol), Descriptors.TPSA(mol),
            Descriptors.NumHDonors(mol), Descriptors.NumHAcceptors(mol),
            Descriptors.NumRotatableBonds(mol), Descriptors.NumAromaticRings(mol),
            Descriptors.FractionCSP3(mol)]

X_train, y_train, train_fps = [], [], []
for smi, val in zip(train["smiles"], train["pchembl_value"]):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        continue
    fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=2048)
    X_train.append(np.hstack([np.array(fp), mol2desc(mol)]))
    train_fps.append(fp)          # 留着算相似度
    y_train.append(val)

model = XGBRegressor(n_estimators=500, max_depth=8, learning_rate=0.1,
                     n_jobs=-1, random_state=42, tree_method="hist")
model.fit(np.array(X_train), np.array(y_train))
print("模型训练完成")

# ---- 2. 载入金银花成分 ----
comp = pd.read_csv("lonicera_compounds.csv")
comp = comp[comp["smiles"].notna()].reset_index(drop=True)
print(f"金银花成分 {len(comp)} 个(有SMILES的)")

# ---- 3. 逐个预测 + 计算与训练集的最大相似度 ----
results = []
for _, row in comp.iterrows():
    mol = Chem.MolFromSmiles(row["smiles"])
    if mol is None:
        continue
    fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=2048)
    feat = np.hstack([np.array(fp), mol2desc(mol)]).reshape(1, -1)
    p_pred = model.predict(feat)[0]
    # 和这个成分最像的训练集分子有多像?(Tanimoto相似度)
    sims = DataStructs.BulkTanimotoSimilarity(fp, train_fps)
    max_sim = max(sims)
    results.append({
        "name": row["name_cn"] if pd.notna(row["name_cn"]) else row["name_en"],
        "pred_pChEMBL": round(p_pred, 3),
        "pred_IC50_uM": round(10 ** (9 - p_pred) / 1000, 3),  # 换算成微摩尔
        "max_similarity": round(max_sim, 3),
        "in_AD": "可信" if max_sim >= 0.3 else "存疑(靠对接验证)",
    })

res = pd.DataFrame(results).sort_values("pred_pChEMBL", ascending=False)
res.to_csv("lonicera_screening_results.csv", index=False, encoding="utf-8-sig")
print("\n===== 金银花成分 EGFR 抑制活性预测排行 =====")
print(res.to_string(index=False))

# ---- 4. 画排行条形图(论文图1) ----
plt.figure(figsize=(8, 6))
colors = ["#d62728" if s >= 0.3 else "#7f7f7f" for s in res["max_similarity"]]
plt.barh(res["name"], res["pred_pChEMBL"], color=colors)
plt.xlabel("预测 pChEMBL(越大活性越强)")
plt.title("金银花成分的 EGFR 抑制活性预测(红=适用性域内)")
plt.gca().invert_yaxis()
plt.tight_layout()
plt.savefig("lonicera_ranking.png", dpi=200)
print("\n排行图已保存: lonicera_ranking.png")
print("结果表已保存: lonicera_screening_results.csv")