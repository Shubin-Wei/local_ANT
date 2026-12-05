# 合成数据示例：从已知模型到结果对比

中文 | [English](README.md)

真实野外数据没有“标准答案”。本示例先设定**已知的地下速度模型和噪声源**，合成模拟数据，再让 `lant` 从头处理一遍，最后把每一步的结果直接和真实模型对比，检验程序**准不准、能还原到什么程度、边界在哪里**。

全套示例分为三部分：

| 部分 | 检验目标 | 真实模型 | 合成输入 | 核心对比图 |
|---|---|---|---|---|
| **A. 测量** | `clean → cc → disp` 提频散准不准 | 两个 1-D 模型（`layered`、`lvl`） | 24 h 连续垂直分量噪声波形（50 Hz） | [setup.png](figures/setup.png)、[waveforms.png](figures/waveforms.png)、[dispersion.png](figures/dispersion.png) |
| **B. 反演** | `inv` 三维反演与 `checker` 分辨率 | 含盆地、断裂带、隐伏体的 3-D 模型 + 尖峰模型 | 沿 A 中实际台对和周期计算的带噪走时 | [structures_slices.png](figures/structures_slices.png)、[structures_sections.png](figures/structures_sections.png)、[spikes_slices.png](figures/spikes_slices.png)、[checker_1km.png](figures/checker_1km.png) |
| **C. 横向强变化** | 台对速度差几十个百分点时，1-D 与 3-D 参考的差别 | B 中的 3-D 模型 | 穿过 3-D 结构的合成互相关（已知各台对真值） | [heterogeneous.png](figures/heterogeneous.png) |

原始波形不存放在仓库中，可用本目录脚本完整复现（每个模型约 1.7 GB）。

---

## 1. 实验设计：台阵分布、噪声源与真实模型（A 部分）

![台阵、噪声源与真实一维模型](figures/setup.png)

*(a) 台阵与噪声源几何：100 个台站（97 个完整台站、2 个含缺数台站、1 个无记录台站），以及半径为台阵半径 3 倍（≈10.6 km）圆盘内的噪声源（橙色为单个 100 s 时窗内的 60 个同时点源，灰色为 5 个时窗的叠加）。(b) 两个真实 1-D 横波速度模型（`layered` 蓝实线、`lvl` 红虚线），以及 `lant inv` 对 `layered` 实测数据反演出的 1-D 起始模型（黑点线）。*

### 台阵与真实一维模型

- **台阵分布**：10 × 10 个节点，名义间距 0.55 km，每个台站叠加 ±0.18 km 以内的随机扰动，总范围约 5 × 5 km（参考台阵中心 105°E, 35°N）。其中特意设置 **1 个空台**（`S091` 无记录）和 **2 个含缺数台站**（`S008` 缺 3.0–5.5 h、`S043` 缺 13.0–13.4 h），用来检验 `lant clean` 对异常台站和缺数的处理。
- **两个一维模型**（`models.txt`）：`layered` 为正常随深度递增的风化层–基岩模型；`lvl` 在 0.30–0.50 km 深度插入一层高速层下方的低速夹层（Vs = 1.70 km/s），检验程序对复杂频散曲线的处理能力。

| 模型 | 自地表向下的 Vs（km/s；括号内为层厚 km，最后一层为半空间） |
|---|---|
| `layered` | 0.90 (0.05)、1.40 (0.10)、2.00 (0.15)、2.50 (0.25)、2.85 (0.40)、3.15 (0.60)、3.40 |
| `lvl` | 0.90 (0.05)、1.40 (0.10)、2.20 (0.15)、**1.70 (0.20)**、2.85 (0.40)、3.15 (0.60)、3.40 |

### 原始噪声记录是如何模拟的（`make_waveforms.py`）

合成步骤遵循文献中高频环境噪声波场的标准做法（Herrmann CPS 教程；Tsai 2009；Yao & van der Hilst 2009）：

1. **计算理论频散与激发振幅**：用 Computer Programs in Seismology（Herrmann 2013）计算模型所有 Rayleigh 波模式（基阶 + 高阶）的相速度、群速度和地表激发振幅 `AR`（保存在 `modes_*.csv` 中）。
2. **布置随机点源**：在以台阵中心为圆心、半径为台阵半径 3 倍（3R ≈ 10.6 km）的圆盘内均匀随机撒点（台阵内部也可分布，但距任一台站不少于 25 m）；每 100 s 更换 60 个新源，每个源的震源时间函数为独立高斯白噪声（0.2–22 Hz 带通）。
3. **频率域波场叠加与衰减**：对每个源到每个台站（距离 `r`），把各阶 Rayleigh 波模式按激发振幅 `AR`、二维柱面扩展 Hankel 函数 $H_0^{(2)}(k_m r)$ 和品质因子 $Q = 50$ 的衰减 $\exp(-\pi f r / (Q U_m))$ 相加，反变换回时间域并按 100 s 窗长逐段拼接成 24 h（50 Hz）连续波形。
4. **加入真实野外常见的干扰**：每个台站叠加波场均方根一半（0.5×RMS）的独立局部随机噪声；随机抽取 6 个台站加入 2 s 长、50 倍 RMS 的脉冲突跳；对 `S008`、`S043` 挖掉两段缺数，删掉 `S091` 的记录。

---

## 2. 模拟出的原始记录长什么样

![模拟原始波形示例](figures/waveforms.png)

*(a) `S008` 全天 24 h 原始记录：3.0–5.5 UTC 时段有 2.5 h 缺数，`lant clean` 保留为 `NaN` 而不插值补零。(b) `S007` 含突跳的 10 分钟窗口：约 2 s 长的脉冲突跳超过背景 50×RMS，远高于 `lant cc` 的默认阈值 `±10×RMS`（红虚线），该段会被自动剔除。(c) `S001–S005` 连续 15 s 原始波形片段：肉眼看去完全是杂乱无章的随机噪声。*

---

## 3. 从杂乱噪声中提取互相关与参考频散曲线

经过 `lant clean` 切天降采样和 `lant cc` 分段去突跳、谱白化互相干与线性叠加后，杂乱的噪声中浮现出清晰对称的 Rayleigh 面波同相轴：

![layered 模型的互相关，2–20 Hz](figures/ccf_layered.png)

*`layered` 模型 2–20 Hz（0.05–0.5 s）互相关随台距排列图（`2_cc/figures/`），按 0.5 km 台距分组平均。正负半轴呈现高度对称、沿距离线性展开的面波同相轴。*

进入 `lant disp` 后，默认基于台阵计算 F-J 谱并自动拾取参考相速度：

![layered 模型的 F-J 谱](figures/fj_layered.png)

*`layered` 模型的 F-J 谱（`3_disp/figures/fj_reference.png`）：2–3 Hz 上方存在能量更强的第一高阶模式脊。由于高阶能量更强，纯最大值拾取会在 2–3 Hz 跳到高阶脊上；在图上基阶脊点一个引导点（`disp.fj_points: [[7.0, 1.1]]`，红色十字），`lant` 即沿基阶脊向两端追踪（圆圈），得到参考曲线（黑线），与最终实测相速度中位数（紫色菱形）高度一致。*

---

## 4. 实测频散与理论值对比（A 部分结果）

![实测与理论频散](figures/dispersion.png)

*上图：理论基阶曲线（实线，蓝 = 相速度、红 = 群速度）与 `lant disp` 实测中位数及 16–84 % 误差棒（圆圈），灰虚线为第一高阶模式；下图：实测中位数相对理论值的偏差百分比（统计至少有 10 个台对的频点）。*

| 模型 | 相速度 | 群速度 |
|---|---|---|
| `layered` | 1.4–14 Hz（57,766 个值）：中位偏差 −0.2 %，全部在 **1.3 %** 以内 | 3.2–12 Hz（19,448 个值）：中位 +1.5 %，群速度极小值附近（8 Hz）最多 +6.9 % |
| `lvl` | 1.0–14 Hz（72,235 个值）：中位偏差 −0.2 %，全部在 **1.6 %** 以内 | 1.3–12 Hz（29,613 个值）：中位 +4.0 %；4.8–7 Hz 在 3.0 % 以内，1.3–4.5 Hz 最多 12.1 %（该段理论群速度随频率剧烈反转，高斯滤波器 α = 5 在物理带宽上无法完全分辨） |

---

## 5. 三维模型反演：真实构造 vs `lant` 恢复结果（B 部分）

### 真实三维模型设计（`make_3d_data.py`）

在 `layered` 一维背景模型之上、数据可分辨的上部 0.6 km（约最长波长的一半）内植入三类典型构造：

| 异常体 | 几何与位置 | 速度扰动 |
|---|---|---|
| **沉积盆地** | 碗状，半径 1.5 km，中心深 0.12 km（西南象限） | Vs **−30 %** |
| **倾斜断裂带** | 宽 0.3 km，走向 N30°E，向南东倾 60°，深至 0.6 km | Vs **−15 %** |
| **深部隐伏体** | 椭球体，中心深 0.35 km（1.8 × 1.4 × 0.24 km，东北象限） | Vs **+10 %** |

另设一组**尖峰检验**（`--model spikes`），在 0.06、0.2、0.4 km 深度放置 5 个孤立的 ±10 % 异常。走时按 A 部分实际测到的台对和周期，在双倍加密网格上用 `lant` 正演计算，并按 A 部分每个测量对应的刀切误差加入高斯噪声（Fang et al. 2015；Rawlinson & Spakman 2016）。`lant inv` 不接收任何真实模型先验，自行反演 1-D 起始模型并构建三维网格。

### 深度切片与剖面对比

![构造：真实与恢复](figures/structures_slices.png)

*不同深度的横波速度扰动（相对该深度中位数）：上排（a–d）为真实模型，下排（e–h）为 `lant inv` 恢复结果，黑虚线为真实异常 ±5 % 轮廓，坐标为相对台阵中心的公里数。*

![构造：A–A′ 和 B–B′ 剖面](figures/structures_sections.png)

*沿图中 A–A′ 与 B–B′ 两条剖面的真实模型（上）与反演恢复结果（下）。*

- **结果评估**（`figures/structures_recovery.csv`）：反演节点上恢复扰动与真实扰动的相关系数在 0.08 km 以浅达 **0.88–0.94**，0.1 km 为 **0.83**，0.15–0.2 km 为 **0.65–0.74**，0.3 km 为 **0.60**，0.4 km 为 **0.53**；恢复幅度由近地表的 **73–85 %** 随深度衰减到 0.3 km 的 **34 %** 和 0.4 km 的 **28 %**。盆地与倾斜断裂带位置、形态恢复准确，深部隐伏体位置正确但受正则化和面波深部敏感核变宽影响而偏弱。

### 尖峰检验与棋盘分辨率检验

![尖峰检验](figures/spikes_slices.png)

![棋盘检验，1 km 格子](figures/checker_1km.png)

*`lant checker --size 1`（1 km 棋盘格）：0.1 km 以浅相关系数 **0.97–0.99**，0.3 km 为 **0.93**，0.5 km 为 **0.89**；0.5 km 棋盘格在 0.1 km 以浅为 **0.94–0.96**，0.3 km 为 **0.84**，0.5 km 为 **0.76**。*

---

## 6. 横向强非均匀介质：1-D 参考 vs 3-D 模型参考（C 部分）

当地下横向速度变化很剧烈时（本例 5 Hz 下穿过沉积盆地的台对比全区平均慢最多 **30 %**），所有台对共用一条全区 1-D 参考曲线容易在慢台对上产生**整周计数错误（跳周）**。C 部分直接合成穿过 B 部分三维构造的互相关（路径平均相慢度 + 二维散射场 $J_0(2\pi f T(f))$，每台对含 3 个独立加噪子叠加），对比只用 **1-D F-J 参考** 和用 `lant inv` 反演出的 **3-D 模型作路径参考迭代** 的效果：

![逐台对误差与筛选偏差](figures/heterogeneous.png)

*(a) 每个被接受台对的相速度相对真值误差（线为中位数，阴影为 16–84 % 范围）。(b) 筛选偏差：被质控接受的台对真值中位数相对全台对（路径 ≥ 2 波长）真值中位数的偏差。*

| 指标 | 一维参考（F-J） | 三维参考（第 2 遍） | 三维参考（第 4 遍） |
|---|---:|---:|---:|
| 被接受的相速度值 | 125,027 | 125,463 | 119,911 |
| 逐台对误差（各频率中位数） | ≤ 1.1 % | ≤ 1.1 % | ≤ 0.9 % |
| 偏快 > 5 %（差一周）的台对占比（单频最高） | **14.9 %**（3.8 Hz） | **4.2 %**（3.4 Hz） | **0.2 %** |
| 筛选偏差（最高） | 7.6 % | 7.1 % | 7.3 % |

- **三维参考消除了跳周**：图 (a) 中灰色阴影在 3–4 Hz 向上鼓起的尖峰（偏快近 +4 %）正是 1-D 参考下慢台对跳周所致（最高占 14.9 %）；改用三维模型沿路径平均做参考后，跳周台对在第 4 遍降至 **0.2 %**，尖峰完全消失。
- **高频筛选偏差的原因**：图 (b) 显示 5 Hz 以上被接受的台对整体比全体台对偏快约 7 %，且三维参考并未消除该偏差——这是因为在盆地导致的陡频散段（3.2–3.8 Hz），宽滤波器（α = 5）的包络极大偏离到低频、落在慢台对群到时窗外；慢台对曲线在更高频重开时路径已超过 5 个波长，不再定整周数（`cycle_ambiguous`）。因此保留下来的高信噪比台对天然偏向背景高速区。

---

## 7. 复现本示例与方法边界

### 文件清单

| 文件 | 用途 |
|---|---|
| `models.txt` | 两个一维背景模型（`layered`、`lvl`） |
| `modes.py`、`modes_<模型>.csv` | CPS 计算的 Rayleigh 波各阶相/群速度与激发振幅表 |
| `make_waveforms.py` | 生成 A 部分 24 h 连续噪声记录（miniSEED） |
| `make_3d_data.py` | 生成 B 部分 3-D 构造与尖峰模型及其走时 |
| `pava.py`、`make_ccfs.py` | 生成 C 部分 3-D 模型的逐台对相速度图与合成互相关 |
| `compare.py` | 生成本文全部对比图（`setup`、`waveforms`、`dispersion`、`model`、`pairs`） |

### 复现命令

```bash
cd examples/synthetic

# A. 合成 24 h 连续噪声并运行 lant（16 核生成约 16 分钟，处理约 2 分钟）
python make_waveforms.py layered DATA/layered --cores 8
lant init -o DATA/layered/config.yaml --raw DATA/layered/raw --stations DATA/layered/stations.txt \
          --out DATA/layered/output --velocity 0.8 3.0
# 编辑 DATA/layered/config.yaml：设 plots.relief: null，并加 disp.fj_points: [[7.0, 1.1]]
lant clean -c DATA/layered/config.yaml
lant cc    -c DATA/layered/config.yaml
lant disp  -c DATA/layered/config.yaml
lant inv   -c DATA/layered/config.yaml
python compare.py setup      figures/setup.png DATA/layered/output/4_inv/start_model.csv
python compare.py waveforms  figures/waveforms.png DATA/layered/raw
python compare.py dispersion figures/dispersion.png DATA/layered/config.yaml DATA/lvl/config.yaml

# B. 三维构造、尖峰与棋盘检验
python make_3d_data.py DATA/layered/config.yaml DATA/structures
lant inv -c DATA/structures/config.yaml
python compare.py model figures/structures DATA/structures
python make_3d_data.py DATA/layered/config.yaml DATA/spikes --model spikes
lant inv -c DATA/spikes/config.yaml
python compare.py model figures/spikes DATA/spikes 0.06,0.2,0.4,0.6
lant checker -c DATA/layered/config.yaml --size 1

# C. 强横向非均匀介质（1-D 参考 vs 3-D 参考迭代）
python make_ccfs.py DATA/layered/config.yaml DATA/C
lant disp -c DATA/C/config.yaml
lant inv  -c DATA/C/config.yaml
# 复制配置把 disp.reference 设为 model、disp.reference_file 指向前一轮 4_inv/vs_model.csv 迭代 2–4 遍
python compare.py pairs figures/heterogeneous.png DATA/C "1-D reference (F-J)=DATA/C/output" "3-D reference, pass 4=..."
```

### 这个示例说明了什么、没说明什么

- **A 严格检验了测量模块**：波形由独立的 CPS 各阶模式叠加生成，与 `lant` 处理代码互不相干，理论值精确。
- **B 使用 `lant` 自身正演生成走时**：尽管用了双倍加密网格并加噪以减轻“反演犯罪”（inverse crime），它检验的是**数据覆盖与正则化能恢复什么结构**，而非射线近似本身。
- **C 直接合成路径平均互相关**：不经过噪声波场到互相关的环节，专门用来隔离检验**参考曲线对逐台对跳周与筛选偏差的影响**。
- **面波对层状界面的天然平滑**：如图 1(b) 所示，即使 1-D 反演也会把阶跃分层平滑成渐变曲线，`lvl` 的薄低速夹层在无先验约束下无法被直接反演出尖锐边界。
