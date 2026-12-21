# -*- coding: utf-8 -*-
# 从SMILES现场构建厄洛替尼3D结构
from rdkit import Chem
from rdkit.Chem import AllChem

# 厄洛替尼的SMILES (来自PubChem CID 176870)
smi = "COCCOc1cc2ncnc(Nc3cccc(c3)C#C)c2cc1OCCOC"

mol = Chem.MolFromSmiles(smi)      # 1. 解析SMILES → 平面结构
mol = Chem.AddHs(mol)              # 2. 补上氢原子(对接需要)
AllChem.EmbedMolecule(mol, randomSeed=42)  # 3. 生成3D坐标
AllChem.MMFFOptimizeMolecule(mol)  # 4. 力场优化,让构象更合理
Chem.MolToMolFile(mol, "erlotinib.sdf")    # 5. 存成SDF
print(f"erlotinib.sdf 已生成,原子数: {mol.GetNumAtoms()}")