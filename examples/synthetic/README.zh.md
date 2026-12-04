# 合成数据示例

中文 | [English](README.md)

用已知模型生成数据，经过 lant 处理，再与真实模型对比。共三部分：

- **A. 测量**：在两个一维模型上合成连续噪声记录，经 `lant clean`、`cc`、`disp`，把测得的相速度和群速度与模型的理论频散比较。
- **B. 反演**：沿 A 中实际测到的台对和周期，计算三维模型中的相速度走时，用 `lant inv` 反演，与真实模型比较；另做尖峰检验和 `lant checker` 看分辨率。
- **C. 台对相差很大时的测量**：同一台阵穿过 B 部分三维结构的互相关，用 `lant disp` 测量，逐台对与真值比较：台对之间相差几十个百分点时，一维参考和三维参考各会怎样。

数据不放在仓库里，用这里的脚本生成（每个模型约 1.7 GB）。

## 文件

| 文件 | 内容 |
|---|---|
| `models.txt` | 两个一维模型（`layered`、`lvl`） |
| `modes.py`、`modes_<模型>.csv` | 模型的 Rayleigh 波各阶模式（相速度、群速度、激发振幅），用 Computer Programs in Seismology（Herrmann 2013）计算；装有 CPS 时 `modes.py` 可重算这些表 |
| `make_waveforms.py` | A：噪声记录 |
| `make_3d_data.py` | B：三维模型及其走时 |
| `pava.py`、`make_ccfs.py` | C：三维模型的相速度图及穿过它的互相关 |
| `compare.py` | 下面的对比图 |

## A. 测量

**数据**：100 个台站，10 × 10 个节点，间距 0.55 km，每个随机移动不超过 0.18 km（约 5 × 5 km；其中一台没有记录）。一天，采样率 50 Hz。点源的震源时间函数是白噪声，均匀分布在半径为台阵半径 3 倍的圆内，台阵内部也有（不在台站 25 m 以内），每 100 s 换 60 个新源，做法同 Herrmann 的 CPS 高频噪声教程。每个源到每个台站的记录是模型各阶 Rayleigh 波模式之和（基阶和高阶，按各自的激发振幅，距离用 Hankel 函数），衰减 Q = 50。另外每个台加上独立噪声（波场均方根的一半）、六个 2 s 长、50 倍均方根的突跳，以及两段缺数。

| 模型 | 自地表向下的 Vs（km/s；括号内为层厚 km） |
|---|---|
| `layered` | 0.90 (0.05)、1.40 (0.10)、2.00 (0.15)、2.50 (0.25)、2.85 (0.40)、3.15 (0.60)、3.40 |
| `lvl` | 0.90 (0.05)、1.40 (0.10)、2.20 (0.15)、**1.70 (0.20)**、2.85 (0.40)、3.15 (0.60)、3.40 |

**运行**（以 `layered` 为例；`DATA` 为任意目录，如 `data/`；16 核上生成记录约 16 分钟，clean、cc、disp 共约 2 分钟）：

```bash
cd examples/synthetic
python make_waveforms.py layered DATA/layered --cores 8
lant init -o DATA/layered/config.yaml --raw DATA/layered/raw --stations DATA/layered/stations.txt \
          --out DATA/layered/output --velocity 0.8 3.0
# config.yaml 里设 plots.relief: null（坐标是虚构的）
lant clean -c DATA/layered/config.yaml
lant cc    -c DATA/layered/config.yaml
lant disp  -c DATA/layered/config.yaml
```

**参考曲线**：`3_disp/figures/fj_reference.png` 上，2–3 Hz（`lvl` 为 2.7–4 Hz）最强的脊是第一高阶模式，在基阶上方。自动拾取（每个频率取最大值）跳到了它上面，自动参考曲线在这一段偏快很多；稳健平滑去不掉连续一段这样的拾取值。按教程的要求，参考曲线必须沿基阶，也就是最慢的那条脊。我们从图上读出基阶上的一个点（7 Hz 处 1.1 km/s），写进配置：

```yaml
disp:
  fj_points: [[7.0, 1.1]]
```

再运行一次 `lant disp`：lant 从这个点出发沿脊拾取到频带两端，与 EGFAnalysisTimeFreq 点击后的做法相同。这样得到的参考曲线在 0.8–14 Hz 与理论相差不超过 4.2 %（`layered`）和 6.9 %（`lvl`）。

![layered 模型的 F-J 谱](figures/fj_layered.png)

*`layered` 的 F-J 谱：从引导点（红色十字）出发拾取的脊（圆圈）、参考曲线（黑线）和实测相速度的中位数（菱形）。2–3 Hz 上方的那条脊是第一高阶模式。*

![layered 模型的互相关，2–20 Hz](figures/ccf_layered.png)

*`layered` 的互相关随台距排列，2–20 Hz（0.05–0.5 s），图像和波形按 0.5 km 台距分组平均（`2_cc/figures`）。*

**结果**：

![实测与理论频散](figures/dispersion.png)

*相速度（蓝）和群速度（红）：线为理论基阶，圆圈和竖线为每个频率被接受值的中位数和 16–84 % 范围；虚线为第一高阶模式。下图为中位数相对理论值的偏差。*

| 模型 | 相速度 | 群速度 |
|---|---|---|
| `layered` | 1.4–14 Hz（57 766 个值）：中位偏差 −0.2 %，全部在 1.3 % 以内 | 3.2–12 Hz（19 448 个值）：中位 +1.5 %，群速度极小值附近（8 Hz）最多 +6.9 % |
| `lvl` | 1.0–14 Hz（72 235 个值）：中位 −0.2 %，全部在 1.6 % 以内 | 1.3–12 Hz（29 613 个值）：中位 +4.0 %；4.8–7 Hz 在 3.0 % 以内，极小值附近（7.5–9 Hz）最多 +6.5 %；1.3–4.5 Hz 最多 12.1 %：这一段理论群速度变化太快，高斯滤波器（α = 5）分辨不了 |

统计至少 10 个台对的频率。

## B. 反演

**真实模型**：`layered` 模型，在数据能分辨的上部 0.6 km（约为最长波长的一半）内加入：

- 沉积盆地：碗状，半径 1.5 km、中心深 0.12 km，Vs 低 30 %；
- 断裂带：宽 0.3 km，走向 N30°E，向南东倾 60°，深至 0.6 km，Vs 低 15 %；
- 隐伏体：中心深 0.35 km（1.8 × 1.4 × 0.24 km），Vs 高 10 %。

尖峰检验（`--model spikes`）在 0.06、0.2、0.4 km 深处放五个孤立的 ±10 % 异常。

**数据**：A 中每个台对、每个周期的真实模型走时：每个柱子用 surfdisp96 算频散，再用快速推进法追踪射线（lant 的正演），网格比反演网格细一倍；再按 A 中该测量的刀切误差加高斯噪声，做法同 Fang et al. (2015) 和 Rawlinson & Spakman (2016) 的合成检验。

```bash
python make_3d_data.py DATA/layered/config.yaml DATA/structures            # 1 分钟
lant inv -c DATA/structures/config.yaml                                     # 12 核 4 分钟
python compare.py model figures/structures DATA/structures
python make_3d_data.py DATA/layered/config.yaml DATA/spikes --model spikes
lant inv -c DATA/spikes/config.yaml
python compare.py model figures/spikes DATA/spikes 0.06,0.2,0.4,0.6
lant checker -c DATA/layered/config.yaml --size 1                           # 用 A 的反演（另做 0.5）
```

lant inv 的起始模型、深度节点、网格都由它自己从数据推出，不给它任何真实模型的信息。

**结果**：相对同一深度中位数的 Vs 扰动，上为真实模型，下为反演结果，坐标为相对台阵中心的公里数；反演结果上的虚线是真实异常（±5 %）的轮廓：

![构造：真实与恢复](figures/structures_slices.png)

![构造：A–A′ 和 B–B′ 剖面](figures/structures_sections.png)

反演节点上恢复扰动与真实扰动的相关系数：0.08 km 以浅为 0.88–0.94，0.1 km 为 0.83，0.15–0.2 km 为 0.65–0.74，0.3 km 为 0.60，0.4 km 为 0.53；恢复幅度从近地表的 73–85 % 降到 0.3 km 的 34 % 和 0.4 km 的 28 %（`figures/structures_recovery.csv`）。盆地和断裂带都恢复在原来的位置；隐伏体位置正确，但恢复得偏弱。

![尖峰检验](figures/spikes_slices.png)

![棋盘检验，1 km 格子](figures/checker_1km.png)

*`lant checker --size 1`：0.1 km 以浅相关系数 0.97–0.99，0.3 km 为 0.93，0.5 km 为 0.89；0.5 km 格子在 0.1 km 以浅为 0.94–0.96，0.3 km 为 0.84，0.5 km 为 0.76。*

## C. 台对相差很大时的测量

**数据**：A 部分（`layered`）的台对、时延和频带，穿过 B 部分的三维结构。只有基阶（高阶由 A 部分检验）：在 50 m 网格的每一列用 surfdisp96 算基阶相速度，按比例改变 A 部分的基阶；台对的相走时为两台连线上相慢度的积分（路径平均近似，Woodhouse & Dziewonski 1984），互相关为二维散射场的 J0(2πfT(f))（Aki 1957），三个子叠加各加独立噪声。所以每个台对的真值都确切已知。5 Hz 时穿过盆地的台对比平均慢最多 30 %。

```bash
python make_ccfs.py DATA/layered/config.yaml DATA/C              # 30 s
lant disp -c DATA/C/config.yaml                                   # 第一遍：F-J 参考（沿用 A 部分的引导点）
lant inv  -c DATA/C/config.yaml
cp DATA/C/output/4_inv/vs_model.csv DATA/C/ref_3d.csv             # 第二遍：复制一份配置，
#   disp.reference: model，disp.reference_file: DATA/C/ref_3d.csv，output_dir 换个目录；再 lant disp、lant inv
#   第三、四遍同样，各用上一遍的 vs_model.csv
python compare.py pairs figures/heterogeneous.png DATA/C "1-D reference (F-J)=DATA/C/output" "3-D reference, pass 4=..."
```

![逐台对误差与筛选偏差](figures/heterogeneous.png)

*(a) 每个被接受台对的 c / c_true − 1：中位数（线）和 16–84 %（阴影）。(b) 被接受的台对比所有长度不少于两个波长的台对快多少（被接受台对真值的中位数 / 全体的中位数 − 1）。*

| | 一维参考（F-J） | 三维参考，第二遍 | 三维参考，第四遍 |
|---|---|---|---|
| 被接受的相速度 | 125 027 | 125 463 | 119 911 |
| 逐台对误差，各频率的中位数 | 1.1 % 以内 | 1.1 % 以内 | 0.9 % 以内 |
| 偏快 5 % 以上（差一周）的被接受台对，单个频率上最多占 | 14.9 %（3.8 Hz） | 4.2 %（3.4 Hz） | 0.2 % |
| 筛选偏差，最大 | 7.6 % | 7.1 % | 7.3 % |

- 一维参考下，被接受的台对偏向平均值：5 Hz 以上，慢台对（穿过盆地的）被剔掉——以参考群速度为中心的群到时窗、随之落进到时的噪声窗、以及整周数，都会剔掉它们。参考群速度比其真值高很多的台对，到时落在群到时窗之外，窗内取到的群到时偏早，其中一部分差了一周。
- 用上一遍的三维模型给每个台对作参考，差一周的被接受台对从 14.9 % 降到 4.2 %（第二遍）和 0.2 %（第四遍）；筛选偏差变化不大（7.1–7.3 %）。
- 剩下的偏差：盆地使频散变陡的频段（3.2–3.8 Hz），宽滤波器（α = 5）的包络极大属于更低的频率，落在慢台对群到时窗之前（无到时）；它们的曲线在这一段之上重新开始，那里路径已超过 5 个波长，不定整周数（`cycle_ambiguous`）。参考越接近真值，这种情况越多，所以第四遍的值比第二遍少，但都在正确的周上。

## 这个示例说明了什么、没说明什么

- A 检验的是测量：记录由 CPS 各阶模式叠加合成，与 lant 的处理互不相干，理论值是精确的。
- B 用 lant 自己的正演生成数据。加细网格和噪声能减轻“反演犯罪”（inverse crime），但不能消除：真实模型仍是通过同样的射线和一维柱子近似看到的。B 说明的是数据覆盖和正则化能分辨什么，不是这些近似本身准不准。
- C 直接合成互相关（路径平均相位、J0），没有噪声源：它用逐台对的精确真值检验测量及其对台对的取舍，不检验从噪声到互相关这一步，也不检验路径平均以外的效应。
- 面波看到的是层状结构的平滑形态：A 的一维反演把层状模型反演成渐变，`lvl` 的低速层没有反演出来。
