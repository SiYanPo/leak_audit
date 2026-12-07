# leak_audit —— 训练集泄漏审计（独立工具）

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24939278.svg)](https://doi.org/10.5281/zenodo.24939278)

**DOI**：`10.5281/zenodo.24939278` · **GitHub**：https://github.com/SiYanPo/leak_audit · **交互 Demo**：https://leakaudit-mdjnam62yxdqf6zfcrz5en.streamlit.app/

```bibtex
@software{leak_audit_2026,
  title  = {leak_audit: Training-set leakage audit for structure-based virtual screening},
  author = {SiYanPo},
  year   = {2026},
  doi    = {10.5281/zenodo.24939278},
  url    = {https://github.com/SiYanPo/leak_audit}
}
```

**Tested on RCSB ligands (7/7) + near cases (3/3)** · self-test 4/4

一个**单文件、零项目依赖**的 CLI：检查你的评估分子是否出现在模型训练集里。

深度打分器（GNINA / DiffDock 等）在 PDBbind 上训练。如果评估集的阳性本身就在训练集里，
指标会被系统性高估。本工具用 ECFP4 最大 Tanimoto 做快速筛查。

---

## 安装

只需要 RDKit：

```bash
conda install -c conda-forge rdkit
# 或
pip install rdkit
```

把 `leak_audit.py` 复制到任意位置即可运行，不需要安装本项目的其他代码。

## 三种用法

### A. 有 PDBbind（或任何参考集 SDF 目录）

```bash
python leak_audit.py \
  --reference /path/to/PDBbind_v2020/refined-set \
  --queries my_eval_set.sdf \
  --out leak_report.json --csv leak_report.csv
```

### B. 无 PDBbind，用 RCSB 公开配体

```bash
mkdir rcsb_ligands && cd rcsb_ligands
for c in STL EMO QUE LU2 AGI KMP GEN; do
  curl -O https://files.rcsb.org/ligands/download/${c}_ideal.sdf
done
cd ..

python leak_audit.py --reference rcsb_ligands --queries my_eval_set.sdf --out r.json
```

这条路径**不需要任何账户**：只要知道复合物的 PDB ID 与配体三字母码，就能复核
「训练集里是否存在同一分子」。

### C. 自检与回归测试

```bash
python leak_audit.py --self-test          # 4 项构造用例
python leak_audit.py --regression-rcsb /path/to/library.sdf \
       --rcsb-cache ./rcsb_ligands        # 7 个 RCSB 公开配体，须 7/7 LEAK
```

`--regression-rcsb` 是**真实数据回归**（区别于 self-test 的构造用例）：从 RCSB 下载
STL/EMO/QUE/LU2/AGI/KMP/GEN 的 `ideal.sdf`，与库内同名分子比 ECFP4，
要求 7 个全部 `LEAK` 且 Tanimoto ≥0.99。

v5.41.0 补充了**近邻区间回归**（原测试只覆盖 Tanimoto=1.000 的上界）：

| 案例 | Tanimoto | 期望判定 |
|---|---|---|
| quercetin vs kaempferol | 0.7838 | **LEAK**（≥0.70；评审曾写「NEAR」，与该阈值定义冲突，未采纳） |
| genistein vs daidzein | 0.5897 | **NEAR** |
| resveratrol vs caffeine | 0.0476 | **NO_NEIGHBOR** |

通过时输出 `badge: Tested on RCSB ligands (7/7) + near cases (3/3)`。

用于 CI 时，把这一步作为 job：

```yaml
- run: python leak_audit.py --self-test
- run: python leak_audit.py --regression-rcsb tests/fixtures/library.sdf
```

（把 195 个分子裁剪成只含这 7 个的小 SDF 作为 fixture，测试可在 5 秒内跑完，不依赖网络。）

---

## 参数

| 参数 | 说明 |
|---|---|
| `--reference` | 参考集：SDF 文件 / 目录（递归找 `*.sdf`）/ `.smi` |
| `--queries` | 待测分子：同上 |
| `--threshold` | LEAK 阈值，默认 **0.70** |
| `--near` | NEAR 阈值，默认 0.50 |
| `--out` | JSON 输出（默认 `leak_audit.json`） |
| `--csv` | 可选 CSV 清单 |
| `--topk` | 每个待测分子保留几个最近邻（默认 5） |

## 输出

```json
{
  "meta": {
    "fingerprint": "ECFP4 (Morgan r=2, 2048 bit)",
    "thresholds": {"leak": 0.7, "near": 0.5},
    "epistemic_caveat": "LEAK 是充分证据；NO_NEIGHBOR 不能证明无泄漏。",
    "typical_caveats": ["2D-proxy limitation ...", "3D Grid Blind Spot ...", "..."]
  },
  "summary": {"n_leak": 10, "leak_rate": 0.0513},
  "rows": [
    {"query": "resveratrol", "max_tanimoto": 1.0,
     "closest_reference": "STL", "verdict": "LEAK",
     "top5": [{"reference": "STL", "tanimoto": 1.0}, ...]}
  ]
}
```

`verdict` 三档：`LEAK`（≥0.70）/ `NEAR`（0.50–0.70）/ `NO_NEIGHBOR`（<0.50）。

---

## 两个必须随结果引用的限制

1. **2D 代理**：ECFP4 是 2D 指纹。**Tanimoto 低（<0.4）不能证明无泄漏**——
   模型可能通过 3D 网格识别同一结合模式。
2. **3D 网格盲区**：GNINA / DiffDock 的输入是 3D 体素网格，不是指纹。两个分子在 2D 上差异大，
   但形状与静电分布相同（如经典 bioisostere 替换）时，模型仍可能"认出"它们。
   **完全严谨的 3D 泄漏审计需要形状/网格比对（USRCAT / ROCS / 体素重叠），本工具未实现。**

→ 因此：`LEAK` 可直接据此行动；`NO_NEIGHBOR` 只能表述为「未发现 2D 泄漏证据」。

### 拿到结果之后该做什么（可操作建议）

| 你的结果 | 下一步动作 | 为什么 |
|---|---|---|
| **LEAK**（≥0.70） | **直接排除该分子**，不要用它做评估；若它是你的阳性，换阳性或换评估集 | 训练集里有同一分子，指标必然高估，无可争议 |
| **NEAR**（0.50–0.70） | 做一个**骨架级**检查：Murcko 骨架是否相同？相同则按 LEAK 处理 | 同骨架不同取代基，3D 上常高度相似 |
| **NO_NEIGHBOR**（<0.50） | **建议再用 3D 形状比对交叉验证**：RDKit `rdMolDescriptors.GetUSRCAT` + `GetUSRScore`。**判据必须按分子量级标定，不要用「>0.8」**——实测见下 | 2D 差异大不代表 3D 不同构；bioisostere 替换是典型反例 |

USRCAT 的最小可执行写法（RDKit 自带，无需额外安装）：

```python
from rdkit.Chem import AllChem, rdMolDescriptors

def usrcat(mol, seed=42):
    m = AllChem.AddHs(mol)
    ps = AllChem.ETKDGv3(); ps.randomSeed = seed
    if AllChem.EmbedMolecule(m, ps) != 0:
        return None
    AllChem.MMFFOptimizeMolecule(m, maxIters=200)
    return rdMolDescriptors.GetUSRCAT(m)

score = rdMolDescriptors.GetUSRScore(usrcat(mol_a), usrcat(mol_b))  # 0–1
```

**注意：`GetUSRScore` 不是 `DataStructs.Protanimoto`**（后者在 RDKit 2026.09 中不存在）。
USRCAT 需要 **3D 构象**，比 ECFP4 慢一个量级，建议只对「你最依赖的那几个阳性」做。

### 「>0.8 判为形状相似」这个阈值是错的（实测）

在中药库 194 个分子 + 一组设计对照上实测（`usrcat_blindspot_demo.py`）：

| 对照 | ECFP4 | USRCAT |
|---|---|---|
| 同一分子（重新嵌入） | 1.000 | **1.000** |
| quercetin vs kaempferol（差一个 OH） | 0.784 | 0.539 |
| quercetin vs luteolin（B 环不同） | 0.595 | 0.519 |
| 苯甲酸 vs 苯磺酰胺（bioisostere） | 0.304 | **0.247** |
| 苯酚 vs 苯胺（bioisostere） | 0.375 | 0.336 |
| 苯 vs 吡啶 | 0.333 | 0.419 |
| flavone vs isoflavone | 0.405 | 0.622 |

背景分布（全库两两）：USRCAT p50 = 0.134、p95 = 0.256、**p99 = 0.385**。

**真实 bioisostere 只有 0.25–0.62，达不到 0.80。** 0.80 是拍出来的数字，
用了它会把所有真实 bioisostere 判成「形状不同」，反而漏掉最该复核的案例。

**可用的判据**：`> 本库 p99`（中药库 0.385）视为「形状显著相似」。

**0.385 是本库特定值，禁止跨库直接套用。** 实测三个数：

| 库 / 预处理 | 分子数 | p99 |
|---|---|---|
| 中药库，原始分子（leak_audit 默认） | 193 | **0.3547** |
| 中药库，去糖苷配基（usrcat demo） | 194 | **0.3847** |
| ChEMBL EGFR | 96 | **0.2805** |

连“同一库不同预处理”都能差 0.03，因此**必须先运行自动标定，且与审计时的分子形式一致**：

```python
from usrcat_blindspot_demo import calibrate_p99
bg = calibrate_p99("your_library.sdf")   # -> {"usrcat_p99": ..., "n_pairs": ...}
cutoff = bg["usrcat_p99"]
```

但这也只是相对判据——本库实测的盲区对确实存在：
`myrcene vs β-caryophyllene` 的 ECFP4 仅 **0.042**，USRCAT **0.714**（远高于 p99）。

**必须同时声明的边界**：USRCAT 只证明「3D 形状相似」，**不证明模型会把它们当成同一分子**。
要证明后者需要比较模型内部表征（如 CNN 倒数第二层嵌入的余弦距离），本工具不做。

## 0.70 阈值的依据

在 PDBbind v2020 refined（5,314 配体）上，随机分子对的 Tanimoto 分布为：

| 分位 | p50 | p95 | p99 |
|---|---|---|---|
| Tanimoto | 0.088 | 0.180 | 0.297 |

≥0.70 的分子对仅占 **0.088%**（约万分之九）。所以 0.70 位于分布极端右尾，
判为 LEAK 的确实是异常近邻，而不是正常化学相似性。

---

## 引用与 DOI

若要在论文中引用，建议按以下形式（Zenodo 上传后替换 DOI 占位）：

```bibtex
@software{leak_audit_2026,
  title  = {leak\_audit: training-set leakage audit for structure-based scoring functions},
  author = {Si, Yanpo},
  year   = {2026},
  doi    = {10.5281/zenodo.XXXXXXX},
  url    = {https://github.com/<your-account>/leak-audit}
}
```

**发布到 Zenodo 的步骤**（需账号，约 10 分钟）：

1. 建 GitHub 仓库，放入 `leak_audit.py` + 本 README + `LICENSE`（建议 MIT）；
2. 在 Zenodo 的 GitHub 设置里打开该仓库的开关；
3. 打 tag（如 `v1.0.0`）并 Release；
4. Zenodo 自动生成 DOI，把徽章加回 README；
5. 用 DOI 替换上面 bibtex 里的 `XXXXXXX`。

## 许可

建议 MIT（要投稿 JOSS 需 OSI 认可许可证）。
