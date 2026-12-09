# local_ANT

**密集台阵背景噪声面波成像：从连续记录到三维横波速度模型。**

[![tests](https://github.com/Shubin-Wei/local_ANT/actions/workflows/tests.yml/badge.svg)](https://github.com/Shubin-Wei/local_ANT/actions/workflows/tests.yml)
[![Python](https://img.shields.io/badge/python-3.11%20%7C%203.12%20%7C%203.13-blue)](pyproject.toml)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

中文 | [English](README.md)

lant（`local_ANT`）是用于密集（节点）台阵（面状或测线）高频背景噪声成像的命令行工具。输入垂直分量连续记录和台站表，输出台对间的 Rayleigh 波相速度、群速度和三维 Vs 模型。各步分开运行；每一步写出所用的设置、推出的值及其规则、日志和图，检查后再做下一步。

## 步骤

| 命令 | 做什么 | 主要依据 | 结果 |
|---|---|---|---|
| `lant clean` | 按台站把记录切成 UTC 日；去中位数，给了响应文件时去仪器响应；低通后降采样 | Bensen et al. (2007) | `1_clean` |
| `lant cc` | 分段（去掉含缺数的段，以及峰值超过台站日稳健标准差 1.4826 MAD 的 `cc.max_over_std` 倍的段）、每个台对的互相干、线性叠加；噪声方向图 | Bensen et al. (2007)；Seats et al. (2012)；Xu et al. (2021)；Stehly et al. (2006) | `2_cc` |
| `lant disp` | 参考曲线（台阵 F-J 谱、一维模型或曲线文件）；对称分量（`disp.branch: stronger` 时为每个台对较强的一支）的两台法相速度和群速度、刀切误差和质量控制 | Wang et al. (2019)；Levshin & Ritzwoller (2001)；Lin et al. (2008) | `3_disp` |
| `lant inv` | 一维起始模型；基于射线追踪的相速度和/或群速度走时三维直接反演 | Fang et al. (2015)（DSurfTomo 的方法） | `4_inv` |
| `lant checker` | 棋盘分辨率检验 | Rawlinson & Spakman (2016) | `5_checker_*` |

## 安装

Linux，需要 conda（或 mamba）和 git：

```bash
git clone https://github.com/Shubin-Wei/local_ANT.git
cd local_ANT
conda env create -f environment.yml
conda activate lant
lant check
```

地图由 GMT 通过 PyGMT 绘制（环境里已包含两者）；没有它们时其余功能照常。

## 快速开始

需要：

- 连续记录，ObsPy 能读的任何格式（miniSEED、SAC 等），任何目录结构；
- 带表头的台站表 `network station longitude latitude elevation`（可以没有 network 列；仪器搬过时可加 `start end` 两列），或 StationXML；台站名须与记录头里的一致；
- 本区 Rayleigh 波相速度大致的最慢和最快值（km/s）。

```bash
lant init -o my.yaml --raw /data/raw --stations stations.txt --out /data/out --velocity 0.3 3.0   # 测线加 --array line
# 先读一遍 my.yaml（lant init 写入了建议值及其规则；examples/example.yaml 是一个示例），然后：
lant clean -c my.yaml     # 检查 1_clean/figures
lant cc    -c my.yaml     # 检查 2_cc/figures，包括 noise_direction.png
lant disp  -c my.yaml     # 尤其检查 3_disp/figures/fj_reference.png
lant inv   -c my.yaml
lant checker -c my.yaml --size 2
```

每一步之后看什么，真实数据的图出现异常一般是什么原因：[教程](docs/tutorial.zh.md)。

## 结果

```
OUT/<步骤>/figures/     要检查的图
OUT/<步骤>/params.yaml  所用设置、推出的值及其规则
OUT/<步骤>/log.txt      打印的全部内容，最后是关键数字
OUT/<步骤>/data/        结果数据：
  1_clean   days/*.h5（清洗后的台站日）, stations_used.csv, availability.csv, record_index.csv
  2_cc      stack.h5, days/*.h5（子叠加）
  3_disp    dispersion.csv, measurements.h5, reference.csv, median_vs_reference.csv, fj.h5, reference_input_*
  4_inv     vs_model.csv, start_model.csv, start_fit.csv, residuals.csv, dsurftomo/
  5_checker recovery.csv, dsurftomo/
```

大数组用 HDF5，其余是 CSV；`lant export-sac` 把叠加后的互相关写成 SAC 文件。`4_inv/data/dsurftomo/` 是 DSurfTomo 格式的工程。

## 合成数据示例

用**已知地下模型和噪声源**合成测试数据，经 `lant` 完整处理后再与真值直接对比，验证测量精度与反演分辨率：

| 部分 | 验证内容 | 关键结果 |
|---|---|---|
| **A. 波形与频散测量** | 100 台站、24 h 连续噪声（含高阶面波、0.5×RMS 本地噪声、50×RMS 突跳与缺数）经 `clean → cc → disp` | 1–14 Hz 实测相速度与理论相差在 **1.6 %** 以内 |
| **B. 三维反演** | 含沉积盆地、倾斜断裂带和隐伏体的三维模型走时经 `lant inv` | 盆地、断裂带与隐伏体均恢复在原位 |
| **C. 横向强变化** | 穿过三维构造的互相关对比 1-D 与 3-D 参考曲线 | 跳周台对从 **14.9 %** 降至 **0.2 %** |

![实验设置：台阵、噪声源与真实一维模型](examples/synthetic/figures/setup.png)

*实验设置：100 个台站与 3 倍台阵半径内的随机点源分布（左），以及两个真实 1-D Vs 模型（右）。*

![实测与理论频散](examples/synthetic/figures/dispersion.png)

*A 部分结果：实测相速度（蓝）、群速度（红）中位数与理论基阶曲线对比。*

![真实与恢复的模型](examples/synthetic/figures/structures_slices.png)

*B 部分结果：真实三维构造（上排）与 `lant inv` 反演恢复结果（下排），黑虚线为真实异常轮廓。*

分步交互式 Notebook 详解（含实验设置、模拟原始波形、互相关、F-J 拾取、三维剖面、尖峰/棋盘检验与 1-D/3-D 参考对比）：[合成数据示例目录](examples/synthetic/README.zh.md)
（[01 波形与频散](examples/synthetic/01_waveforms_and_dispersion.zh.ipynb) · [02 三维反演与分辨率](examples/synthetic/02_3d_inversion_and_resolution.zh.ipynb) · [03 1-D 与 3-D 参考对比](examples/synthetic/03_1d_vs_3d_reference.zh.ipynb)）。

## 文档

- [教程](docs/tutorial.zh.md)：每一步怎样运行、检查什么
- [方法](docs/methods.zh.md)：原理、公式、出处和局限
- [参数](docs/parameters.zh.md)：每个设置、默认值及依据
- [合成数据示例（Notebook）](examples/synthetic/README.zh.md)：分步展示实验设置、原始波形、互相关与三维反演验证
- [版本记录](docs/history.zh.md)

## 引用

请引用所用方法的文献（见[方法](docs/methods.zh.md)），尤其是三维反演的 Fang et al. (2015)，以及本软件（[CITATION.cff](CITATION.cff)）。

## 许可

MIT。反演部分（`lant/inversion/dsurf_*.py`）是 DSurfTomo（Fang et al. 2015；MIT 许可）的 Python 移植。
