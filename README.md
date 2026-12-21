\# Honeysuckle-EGFR-CADD



\*\*An end-to-end computer-aided drug discovery (CADD) pipeline: QSAR modeling + applicability-domain gating + molecular docking, applied to virtual screening of honeysuckle (\*Lonicera japonica\*) constituents against EGFR.\*\*



\&gt; 中文摘要见文末 | \[中文摘要](#中文摘要)



\---



\## 1. Project Overview



This project builds a complete, reproducible virtual-screening workflow and applies it to a real question: \*\*which constituents of honeysuckle are the most plausible EGFR inhibitors?\*\*



The pipeline combines two independent computational methods — machine-learning QSAR and structure-based molecular docking — and cross-validates their outputs. Rather than reporting only headline metrics, the project explicitly quantifies model reliability (scaffold split), gates every prediction by an applicability domain (AD), and corrects known docking-score artifacts with ligand efficiency.



\*\*Design philosophy: no single algorithm is trustworthy on its own. Five independent lines of evidence (QSAR, applicability domain, docking, ligand efficiency, literature) must agree before a conclusion is drawn.\*\*



\## 2. Pipeline



```

TCMSP honeysuckle compounds (OB ≥ 30, DL ≥ 0.18, n = 23; 17 with valid SMILES)

&#x20;       │

&#x20;       ▼

\[Stage 1] QSAR activity prediction (EGFR / CHEMBL203)

&#x20;       │  Morgan fingerprints + RDKit descriptors → XGBoost

&#x20;       │  gated by Tanimoto applicability domain

&#x20;       ▼

\[Stage 2] Consistency \& reliability analysis

&#x20;       │  scaffold-split generalization, AD flagging, ligand efficiency

&#x20;       ▼

\[Stage 3] Molecular docking (AutoDock Vina, PDB: 1M17)

&#x20;       │  validated by erlotinib re-docking (positive control)

&#x20;       ▼

Cross-validated ranking of candidate active constituents

```



\## 3. Data



| Dataset | Source | Size | Processing |

|---|---|---|---|

| EGFR bioactivity (CHEMBL203, IC₅₀) | ChEMBL API | 18,123 records → \*\*10,406 unique molecules\*\* | de-duplication by median pChEMBL, RDKit structure validation |

| Honeysuckle constituents | TCMSP (OB ≥ 30, DL ≥ 0.18) | 23 compounds, 17 with SMILES | SMILES curated via PubChem |



\## 4. Methods \& Key Results



\### 4.1 QSAR modeling

\- \*\*Features\*\*: Morgan fingerprints (radius 2, 2048 bits) + 8 RDKit physicochemical descriptors (fused, 2056-dim)

\- \*\*Models compared\*\* (random 8:2 split, seed 42):



| Model | Features | R² | RMSE |

|---|---|---|---|

| Random Forest | fingerprint | 0.708 | 0.702 |

| XGBoost | fingerprint | 0.705 | 0.707 |

| \*\*XGBoost\*\* | \*\*fingerprint + descriptors\*\* | \*\*0.714\*\* | \*\*0.696\*\* |



\- \*\*Generalization (honest evaluation)\*\*: Murcko \*\*scaffold split\*\* → \*\*R² = 0.402\*\*, RMSE = 0.987. The large gap vs. random split reflects the real difficulty of extrapolating to novel chemotypes and is why every downstream prediction is AD-gated.



\### 4.2 Applicability domain (AD)

\- Max Tanimoto similarity (Morgan FP) to the training set; threshold 0.3

\- \*\*6/17\*\* honeysuckle compounds fell inside the AD — all flavonoids; their predictions (pChEMBL 5.4–5.9, i.e. IC₅₀ ≈ 1.5–4 µM) are consistent with reported experimental EGFR inhibition of quercetin/luteolin/kaempferol

\- The remaining 11/17 (carotenoids, phytosterols, fatty-acid esters; logP up to 14) were flagged as unreliable and referred to docking for a second opinion



\### 4.3 Molecular docking (AutoDock Vina 1.2.7)

\- Receptor: EGFR kinase domain, PDB \*\*1M17\*\* (2.6 Å); waters removed, alternate locations resolved (altloc A); prepared with \*\*Meeko\*\*

\- Grid box centered on the co-crystallized ligand (22.01, 0.25, 52.79), 24 Å edge

\- \*\*Positive control\*\*: erlotinib re-docking → −6.9 kcal/mol, pose recovered in the ATP pocket → workflow validated

\- Batch docking of all 17 compounds (fully automated Python pipeline: SMILES → 3D embedding → MMFF optimization → Meeko → Vina, seed 42)



\### 4.4 Cross-validation of two independent methods



\- \*\*Ligand efficiency (LE = affinity / heavy atoms)\*\* corrects Vina's known bias toward large lipophilic molecules:



| Constituent | QSAR pChEMBL (in-AD) | Vina (kcal/mol) | LE | Literature |

|---|---|---|---|---|

| Quercetin 槲皮素 | 5.8 ✅ | −8.52 | −0.39 | reported EGFR inhibitor |

| Eriodictyol 圣草酚 | 5.8 ✅ | −8.45 | −0.39 | reported |

| Chryseriol 金圣草黄素 | 5.4 ✅ | −8.49 | −0.39 | related reports |

| Luteolin 木犀草素 | 5.4 ✅ | −8.34 | −0.38 | reported |

| Kaempferol 山奈酚 | 5.6 ✅ | −8.22 | −0.37 | reported |

| Carotenoids/sterols | 6.0–7.0 ❌ out-of-AD | −8.7 \~ −9.6 | ≈ −0.24 | implausible (no hinge H-bond) |



\- \*\*Rank consistency\*\*: overall Spearman ρ = 0.444 (p = 0.074, n = 17); both methods agree on the active set (flavonoids) and the inactive set (fatty-acid esters, bottom-ranked by both). Disagreement is concentrated in out-of-AD lipophilic molecules, matching Vina's known scoring bias.



\## 5. Conclusions



\*\*Quercetin, luteolin, kaempferol, eriodictyol and chryseriol are the most plausible EGFR-inhibitory constituents of honeysuckle\*\*, supported by converging evidence from QSAR (within-AD), docking (affinity + highest ligand efficiency) and published experimental data. High docking scores of carotenoids/sterols were shown to be scoring-function artifacts (out-of-domain, low ligand efficiency, no hinge hydrogen bond) and were rejected.



\## 6. Limitations (read me!)



1\. \*\*Compound collection\*\*: TCMSP thresholds (OB ≥ 30, DL ≥ 0.18) are a convention, not a physicochemical truth; an experimentally measured compound list (e.g. HPLC-verified) would be stronger

2\. \*\*Domain shift\*\*: the QSAR model was trained on mostly synthetic, drug-like ChEMBL molecules; natural products lie at the edge of its chemical space (12/17 out-of-AD) — predictions outside the AD were not used for conclusions

3\. \*\*Docking scores are relative, not absolute\*\*: the positive-control drug (−6.9) scores below several natural products; Vina systematically favors large lipophilic ligands, which is why ligand efficiency and pose inspection are required

4\. \*\*Rigid receptor\*\*: protein flexibility, solvation and entropy are not modeled

5\. \*\*No experimental validation\*\*: conclusions are computational hypotheses supported by literature, pending wet-lab confirmation



\## 7. Repository Structure



```

├── data/       # egfr\_clean.csv (10,406 molecules), honeysuckle compound table

├── scripts/    # numbered pipeline scripts (step1 → step9)

│               #   1 fetch ChEMBL data   2 baseline RF      3 model comparison

│               #   4 scaffold split      5 screening + AD   6 PDB preprocessing

│               #   7 grid box            8 batch docking    9 consistency analysis

└── results/    # figures \& result tables (scatter plots, rankings, consistency)

```



\## 8. Reproduce



```bash

conda create -n aidd python=3.10

conda activate aidd

conda install -c conda-forge rdkit pandas numpy scikit-learn matplotlib

pip install xgboost chembl\_webresource\_client meeko gemmi

\# AutoDock Vina 1.2.x standalone executable is also required



python scripts/step1\_fetch\_data.py     # \~minutes, ChEMBL API

python scripts/step2\_features\_model.py

python scripts/step3\_xgb\_descriptors.py

python scripts/step4\_scaffold\_split.py

python scripts/step5\_screen\_lonicera.py

python scripts/step6\_split\_pdb.py      # requires 1M17.pdb

python scripts/step8\_batch\_dock.py     # requires protein.pdbqt + vina

python scripts/step9\_consistency.py

```



\## 9. Tech Stack



Python · RDKit · scikit-learn · XGBoost · AutoDock Vina · Meeko · PyMOL · pandas



\## 10. Status



Project concluded as a \*\*methodological learning portfolio\*\*. Next step: graph neural network (GNN) re-implementation of the QSAR stage on the same dataset and splits, for a controlled traditional-ML vs. deep-learning comparison.



\---



\## 中文摘要



本项目搭建了一条端到端的计算机辅助药物发现流程，回答一个具体问题：\*\*金银花中哪些成分最可能抑制 EGFR？\*\*



从 ChEMBL 构建 10,406 分子的 EGFR 活性数据集，比较 RF/XGBoost 与特征融合方案（最优 R²=0.714），并用 Murcko 骨架划分诚实评估泛化能力（R²=0.402）；引入 Tanimoto 适用性域为每个预测标记可信度；以 AutoDock Vina 完成 17 个金银花成分的批量对接（厄洛替尼阳性对照 -6.9 kcal/mol 验证流程），并用配体效率校正打分偏差。



\*\*结论\*\*：槲皮素、木犀草素、山奈酚、圣草酚、金圣草黄素为金银花中最可能的 EGFR 活性成分（QSAR 域内 + 对接高亲和 + 最高配体效率 + 文献佐证）；类胡萝卜素/甾醇的虚高分数被证实为打分假象并剔除。项目作为方法论作品集完结，下一步计划在同一数据集上实现 GNN 对比实验。

