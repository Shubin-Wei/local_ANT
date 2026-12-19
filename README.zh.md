# local_ANT

**密集台阵背景噪声面波成像：从连续记录到三维横波速度模型。**

[![tests](https://github.com/Shubin-Wei/local_ANT/actions/workflows/tests.yml/badge.svg)](https://github.com/Shubin-Wei/local_ANT/actions/workflows/tests.yml)
[![Python](https://img.shields.io/badge/python-3.11%20%7C%203.12%20%7C%203.13-blue)](pyproject.toml)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

中文 | [English](README.md)

lant（`local_ANT`）是用于密集（节点）台阵（面状或测线）高频背景噪声成像的命令行工具。输入垂直分量连续记录和台站表，输出台对间的 Rayleigh 波相速度、群速度和三维 Vs 模型。各步分开运行；每一步写出所用的设置、推出的值及其规则、日志和图，检查后再做下一步。

## 步骤

![local_ANT 处理流程](docs/figures/workflow.png)

*每一步对数据做了什么，以合成面阵示例（[examples](examples/README.zh.md)）为例。上排：一个台对从记录到频散曲线（红线为真值）。下排：所有台对到三维模型和 2.5 km 棋盘（1 km 深；模型取示例带构造的部分）。*

| 命令 | 做什么 | 主要依据 | 结果 |
|---|---|---|---|
| `lant clean` | 按台站把记录切成 UTC 日；去中位数，给了响应文件时去仪器响应；低通后降采样 | Bensen et al. (2007) | `1_clean` |
| `lant cc` | 分段（去掉含缺数的段，以及去趋势后峰值超过台站日各段 RMS 中位数 `cc.max_over_std` 倍的段）、谱白化（互相干，弱频点除以 11 个频点的滑动平均）、每个台对的互相关、稳健叠加；噪声方向图 | Bensen et al. (2007)；Seats et al. (2012)；Xu et al. (2021)；Stehly et al. (2006) | `2_cc` |
| `lant disp` | 参考曲线（台阵 F-J 谱、一维模型或曲线文件）；对称分量（`disp.branch: stronger` 时为每个台对较强的一支）的两台法相速度和群速度、刀切误差和质量控制 | Wang et al. (2019)；Levshin & Ritzwoller (2001)；Lin et al. (2008) | `3_disp` |
| `lant inv` | 一维起始模型；基于射线追踪的相速度和/或群速度走时三维直接反演 | Fang et al. (2015)（DSurfTomo 的方法） | `4_inv` |
| `lant checker` | 棋盘分辨率检验 | Rawlinson & Spakman (2016) | `5_checker_<size>km` |

## 安装

Linux，需要 conda（或 mamba）和 git：

```bash
git clone https://github.com/Shubin-Wei/local_ANT.git
cd local_ANT
conda env create -f environment.yml
conda activate lant
lant check
```

地图由 GMT 通过 PyGMT 绘制（环境里已包含两者；用 pip 时装 `.[maps]` 并另装 GMT 库）；没有它们时其余功能照常。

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
lant lcurve -c my.yaml    # 为这个台阵选 inv.weight，再跑一次 lant inv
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
  5_checker_<size>km  model.csv, recovery.csv
```

使用 `--flip-depth` 时，棋盘目录名另加 `_flip<depth>km` 后缀。大数组用 HDF5，其余是 CSV；`lant export-sac` 把叠加后的互相关写成 SAC 文件。`4_inv/data/dsurftomo/` 是 DSurfTomo 格式的工程。

## 示例

两个合成数据示例：面阵和测线，各一条命令，从已知答案的数据跑起（[示例说明](examples/README.zh.md)）：第一部分在层状模型上模拟 48 小时噪声记录，跑 `clean → cc → disp`；第二部分按理论算出穿过盆地、倾斜断裂带和隐伏岩体的互相关，跑 `disp → inv → checker`。在这些及另一套合成数据上逐值对比真值的准确度见[方法第 9 节](docs/methods.zh.md#9-合成数据上的准确度)。

![面阵示例的互相关](examples/areal/figures/3_correlations.png)

*面阵示例第一部分（`lant cc`）：两个频段的互相关随台距排列（叠加真实群速度到时），以及五个代表台距的实测与理论波形逐道对比（Pearson 相关系数 `r`）。*

![实测与真实频散](examples/areal/figures/4_dispersion.png)

*面阵示例：实测相速度、群速度与真值对比（第一部分含台对中位数、F-J 参考及 L1 频段；第二部分含 `±10 %` 参考线）。*

![真实与恢复的模型](examples/areal/figures/5_inversion.png)

*面阵示例第二部分：三个深度上真实与恢复的 Vs 扰动（虚线为真实异常边界，`lant` 图上方为相关系数 `r` 与斜率），以及同样深度上恢复的 2.5 km 棋盘（细线为输入的棋盘格）。*

## 文档

- [教程](docs/tutorial.zh.md)：每一步怎样运行、检查什么
- [方法](docs/methods.zh.md)：原理、公式、出处和局限
- [参数](docs/parameters.zh.md)：每个设置、默认值及依据
- [示例](examples/README.zh.md)：两个合成数据示例及其五张图
- [Releases](https://github.com/Shubin-Wei/local_ANT/releases)：各版本的改动

## 引用

请引用所用方法的文献（见[方法](docs/methods.zh.md)），尤其是三维反演的 Fang et al. (2015)，以及本软件（[CITATION.cff](CITATION.cff)）。

## 许可

MIT。反演部分（`lant/inversion/dsurf_*.py`）是 DSurfTomo（Fang et al. 2015；MIT 许可）的 Python 移植，包括其中来自 FMST（Rawlinson & Sambridge 2005）的快速行进走时和 Computer Programs in Seismology 的 surfdisp96（Herrmann 2013；MIT 许可）；它们的许可声明见 [LICENSE](LICENSE)。
