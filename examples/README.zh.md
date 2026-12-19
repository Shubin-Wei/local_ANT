# 示例

中文 | [English](README.md)

两个合成数据示例：面阵（`areal/`，100 个台：间距 1.5 km 的 10 × 10 网格，每个节点随机移动）和测线（`line/`，81 个台，间距 0.20 km）。每个示例一条命令，从已知答案的数据跑到其 `figures/` 中的五张图：

```bash
bash areal/run.sh /path/to/work_areal 8     # 一个新文件夹（约 2 GB）和核数
bash line/run.sh  /path/to/work_line  8
```

每次运行还在工作文件夹里写 `score.txt`：测量（第二部分还有反演和棋盘）相对已知答案的精度，由 `scripts/score.py` 计算；[方法第 9 节](../docs/methods.zh.md)的表就是这些数字。

`example.yaml` 是带注释的配置范例，README 和教程引用的就是它。

## 两部分

每个示例分两部分，因为只有速度只随深度变化的模型才能准确算出噪声记录：

- **第一部分，层状模型**（速度只随深度变，`scripts/models.txt`，深至 3.2 km）：点源在台阵半径 3 倍的圆盘内均匀分布，模拟 48 小时垂向噪声记录（`scripts/make_waveforms.py`，另加局部噪声、毛刺、缺数和一个无记录的台），然后 `lant init`、`clean`、`cc`、`disp`。展示从原始记录到频散曲线的各步，并与真实曲线对比。
- **第二部分，带构造的模型**（`scripts/model3d.py`：深至 0.6 km、慢 30 % 的盆地，深至 1.8 km、慢 20 % 的倾斜断裂带，0.6–1.6 km 深、快 15 % 的隐伏岩体）：穿过它的记录需要三维波场模拟，因此按理论直接算出同样台对的互相关（`scripts/make_ccfs.py`，噪声来自各个方向），然后 `lant disp`、`inv`、`checker --size 2.5`。展示反演结果与真实模型的对比。

与 `lant init` 建议值不同的设置在 `settings.yaml`（面阵：`inv.weight: 1.0` 取 `lant lcurve` 的拐角，`disp.fj_points` 保持 `null`；测线：`disp.fj_points: [[0.45, 2.6], [2.0, 1.4]]` 取自 `3_disp/figures/fj_reference.png` 的基阶脊线，`inv.weight: 0.1` 取 `lant lcurve` 的拐角）。

## 五张图（`figures/`，由 `scripts/chain_figures.py` 画）

| 图 | 内容 |
|---|---|
| `1_setup.png` | (a) 第一部分第一小时的噪声源及其所在圆盘；(b) 第二部分的台站与构造 |
| `2_raw_records.png` | 第一部分：48 小时的原始记录、沿台阵 30 s 的记录、振幅谱 |
| `3_correlations.png` | 第一部分（`lant cc`）在两个频段的互相关随台距排列（叠加真实群速度到时），以及五个代表台距的实测与理论波形逐道对比（Pearson 相关系数 `r`） |
| `4_dispersion.png` | 实测与真值：第一部分每个台对的 `c`、`U` 与真实基阶曲线；第二部分每个台对每个频率的实测值对真值 |
| `5_inversion.png` | 第二部分：真实与恢复的 Vs 扰动（叠加真实异常边界与 `r`、斜率）及恢复的 2.5 km 棋盘（细线为输入的棋盘格） |
| `workflow.png` | 仅面阵：每一步做了什么，上排一个台对、下排所有台对（主 README 的流程图） |

工作文件夹里各步骤目录保留 lant 自己的图和日志（见教程）。

8 核运行时间：面阵约 40 分钟，测线约 20 分钟。
