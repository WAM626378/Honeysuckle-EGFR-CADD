# -*- coding: utf-8 -*-
"""任务1: 从ChEMBL拉取EGFR(CHEMBL203)活性数据并清洗"""
import pandas as pd
from chembl_webresource_client.new_client import new_client

print("[1/4] 分批查询CHEMBL203活性数据...")
import time

activity = new_client.activity
base_query = activity.filter(
    target_chembl_id="CHEMBL203",
    standard_type="IC50",
    standard_units="nM",
    pchembl_value__isnull=False,
).only(["molecule_chembl_id", "canonical_smiles", "pchembl_value"])

records = []
BATCH = 5000
offset = 0
while True:
    for attempt in range(3):                       # 每批失败最多重试3次
        try:
            chunk = list(base_query[offset:offset + BATCH])
            break
        except Exception as e:
            print(f"    第{offset}条起拉取失败,第{attempt+1}次重试...")
            time.sleep(5)
    else:
        raise RuntimeError(f"第{offset}条起连续3次失败,请检查网络/VPN")
    if not chunk:
        break
    records.extend(chunk)
    print(f"    已拉取 {len(records)} 条...")
    if len(chunk) < BATCH:                         # 不足一批说明拉完了
        break
    offset += BATCH
    time.sleep(1)                                  # 礼貌间隔,别打爆服务器

df = pd.DataFrame(records)
print("    拉取记录数:", len(df))
df.to_csv("egfr_raw.csv", index=False, encoding="utf-8-sig")

print("[2/4] 清洗空值...")
df = df.dropna(subset=["canonical_smiles", "pchembl_value"])
df["pchembl_value"] = pd.to_numeric(df["pchembl_value"], errors="coerce")
df = df.dropna(subset=["pchembl_value"])

print("[3/4] 分子级去重(同一分子多条记录取中位数)...")
df = (df.groupby("canonical_smiles")
        .agg(pchembl_value=("pchembl_value", "median"),
             n_records=("pchembl_value", "size"))
        .reset_index()
        .rename(columns={"canonical_smiles": "smiles"}))

print("[4/4] RDKit结构合法性过滤...")
from rdkit import Chem
from rdkit import RDLogger
RDLogger.DisableLog("rdApp.*")   # 关掉RDKit的警告刷屏

def is_valid(s):
    m = Chem.MolFromSmiles(s)
    return m is not None and m.GetNumHeavyAtoms() >= 5   # 至少5个重原子,排除小碎片

df = df[df["smiles"].map(is_valid)]

df.to_csv("egfr_clean.csv", index=False, encoding="utf-8-sig")
print(f"\n完成! 唯一分子数: {len(df)}")
print("pChEMBL分布:")
print(df["pchembl_value"].describe().round(2).to_string())
print("已保存: egfr_clean.csv")