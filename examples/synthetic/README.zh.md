# 合成数据示例

中文 | [English](README.md)

用**已知地下速度模型和噪声源**合成测试数据，经 `lant` 完整处理后再与真值直接对比，分三步交互式 Notebook 展示：

| 步骤 | Notebook | 检验内容 | 核心结论 |
|---|---|---|---|
| **1** | [01_waveforms_and_dispersion.zh.ipynb](01_waveforms_and_dispersion.zh.ipynb) | **A. 波形与频散测量**：台阵/噪声源/1-D 真实模型 → 模拟原始波形 → 互相关 → F-J 引导点拾取 → 理论频散对比 | 1–14 Hz 相速度偏差 **≤ 1.6 %** |
| **2** | [02_3d_inversion_and_resolution.zh.ipynb](02_3d_inversion_and_resolution.zh.ipynb) | **B. 三维反演与分辨率**：沉积盆地、倾斜断裂带、隐伏体与尖峰模型 → `lant inv` 盲反演切片/剖面对比与 `lant checker` | 盆地、断裂带与隐伏体均恢复在原位；1 km 棋盘格相关 **0.89–0.99** |
| **3** | [03_1d_vs_3d_reference.zh.ipynb](03_1d_vs_3d_reference.zh.ipynb) | **C. 1-D 与 3-D 参考对比**：穿过三维构造的强非均匀介质，对比 1-D F-J 参考与 3-D 模型迭代参考 | 跳周台对占比从 **14.9 %** 降至 **0.2 %** |

## 目录结构

```text
examples/synthetic/
├── 01_waveforms_and_dispersion.zh.ipynb   # 中文分步讲解 Notebook（英文版去掉 .zh）
├── 02_3d_inversion_and_resolution.zh.ipynb
├── 03_1d_vs_3d_reference.zh.ipynb
├── scripts/                               # 底层合成与对比脚本（models.txt, modes_*.csv, make_*.py, compare.py）
└── figures/                               # 全部预生成的对比图
```

合成波形本身（约 1.7 GB/模型）不存入仓库，按 Notebook 中的命令即可在本地完整复现。
