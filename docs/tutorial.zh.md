# 教程：从原始记录到三维模型

中文 | [English](tutorial.md)

按顺序运行每一步，检查结果后再继续。以下命令中，`raw` 是波形目录，`stations.txt` 是台站表，`output` 是结果目录。新项目使用新的结果目录。

每步有自己的文件夹，其中 `figures/` 为质控图，`data/` 为结果和下一步的输入，`log.txt` 为进度和警告，`params.yaml` 记录设置、推导值、版本、依赖和完成状态。

## 0. 准备输入和配置

- 垂直分量连续记录，ObsPy 能读的任意格式（如 miniSEED、SAC），目录结构不限。
- 带表头的台站表（CSV 或空白分隔），或 StationXML。例如：

  ```text
  network station longitude latitude elevation
  XX S001 10.12345 0.12345 0
  ```

  台网和台站代码须与记录头一致，台网列可省略。若仪器在测量期间搬迁，添加 `start`、`end` 两列（UTC 日期或 ISO 日期时间，留空表示开放端），每个位置一行。重复代码按时间顺序命名为 `XX.S001@1`、`@2` 等。
- 根据工区地质或已有测量估计的 Rayleigh 波最慢和最快**相速度**（km/s）。

```bash
lant init -o my.yaml --raw raw --stations stations.txt --out output --velocity 0.8 2.5 --cores 2
```

将速度范围换成适合工区的值。线状测线设置 `data.array: line`（也可用 init 选项 `--array line`），面状台阵使用默认的 `areal`。

继续前打开 `my.yaml`。

- **REQUIRED（必填）：** 核对输入输出路径及速度范围，示例命令已提供这些值。
- **REVIEW（需核对）：** 核对通道、台阵形式、日期和仪器响应。不同仪器混用时提供响应文件。检查清洗数据量估计和目标频带。降低 `clean.fs_hz` 时，须保证所有原始采样率是其整数倍，且 `cc.fmax_hz` 不超过其 0.4 倍。建议的频率上限是采样限制。检查 `cc.maxlag_s`、`cc.segment_s` 和 `cc.substack_hours`：每个台对需至少三个有效子叠加才能估计刀切误差。
- **ADVANCED（高级）：** 首次运行保留处理默认值。检查后续结果时再考虑调整参考曲线、反演频带、Vp/Vs 和模型网格。`--cores 2` 同时将后续步骤使用的 `cores: 2` 写入配置。省略 `--cores` 时配置保持 `cores: auto`。将 `cores` 设为适合本机的值；不需要在线地形时可设 `plots.relief: null`。

init 日志列出选中的布设时间（台站日数最多的连续日期）、每个 UTC 日有记录的台站数、各建议值及其计算规则。每日台站数和子叠加可用性均根据记录头估计，尚未经过质控；仅有部分日记录的台站也计入当天。

若只用连续 N 个 UTC 日，从逐日台站数中选出连续 N 天、缺台较少的一段，在 `my.yaml` 中修改 `data.start_date` 和 `data.end_date`。起止日期均包含在内，结束日为开始日之后 N − 1 天。例如 `2026-01-10` 至 `2026-01-14` 为五天。缩短日期范围后重新核对 `cc.substack_hours`，确保有足够的重叠记录使每个台对至少有三个有效子叠加。清洗后检查 `availability.csv` 中实际有效的记录时长。完整生成的配置见 [example.yaml](../examples/example.yaml)，各字段解释见[参数](parameters.zh.md)。

## 1. 清洗记录

```bash
lant clean -c my.yaml
```

按台站表匹配记录、放在 UTC 日采样网格上、清洗和低通滤波。缺数仍为缺数。如提供响应文件，则去仪器响应到地面速度。

| 检查 `output/1_clean/` 中的文件 | 判断方法及处理 |
|---|---|
| `figures/stations.png` | 台站应在预期位置。台站缺失或错位时检查坐标、代码及通道。 |
| `data/availability.csv`、`log.txt` | 检查有效记录小时数和匹配情况。若一分钟内没有新的台站日读完，日志列出正在读取的 UTC 日期和台站。排查缺天、时钟、无法读取的文件或多个传感器。按需调整日期或排除持续异常的台站。 |

`data/days/` 中的每日 HDF5 数组及 `data/stations_used.csv` 是互相关的输入。

## 2. 互相关和叠加

```bash
lant cc -c my.yaml
```

每段无缺数记录去趋势，用峰值与台站日各段 RMS 中位数之比筛选（默认阈值 20），保留段加窗、谱白化、互相关。子叠加保留时间信息用于误差估计。

| 检查 `output/2_cc/` 中的文件 | 判断方法及处理 |
|---|---|
| `figures/ccf_sections.png` | 各频带相干到时应随台距增大而远离零时延，大体落在两条速度提示线之间。记录能看到面波的最大台距供 F-J 使用。反复出现的竖条纹可能是窄带干扰；检查日志的谱线警告，对确认的谱线设置 `cc.notch_hz`。高频远台距信号弱较常见。 |
| `figures/ccf_time_*.png` | 检查示例台对的叠加、各子叠加和累计 SNR。叠加波形上的灰色阴影为正、负时延两支的信号窗，取预期最快和最慢速度的到时之间；蓝色阴影为图中可见的晚时延噪声窗，从最慢到时之后该频带最低频率的两个周期处开始。SNR 采用对称分量，噪声标准差从该起点（不超过 0.85 × `cc.maxlag_s`）算到完整的最大时延。到时稳定且 SNR 增长表明结果具有重复性。排查异常日期、时钟或仪器故障，再考虑排除台站或缩短日期范围。 |
| `figures/noise_direction.png` | 玫瑰图显示各能量传播方向的分支 SNR 中位数（噪声源在反方向）。明显波瓣提示方向性偏差。没有足够长的台对时某些频带可无图。 |
| `log.txt` | 检查台站和台对数、剔段比例和谱线警告。剔段率高时检查波形及该台站的互相关。 |

叠加结果为 `data/stack.h5`，子叠加在 `data/days/*.h5`。所需日期和台站已清洗的情况下，可在本步调整日期及排除台站，复用已有清洗结果。

若需要将互相关交给其他程序，可导出 SAC；若只需重画互相关图，可另存到新目录：

```bash
lant export-sac -c my.yaml -o sac
python -m lant.plotting.cc_figures -c my.yaml -o cc_redrawn
```

## 3. 测量频散

```bash
lant disp -c my.yaml
```

默认由改进 F-J 谱构建参考曲线，然后测量每个台对的基阶相速度和群速度。若互相关剖面只在有限台距内有相干面波，运行前设置 `disp.fj_max_distance_km`。首次运行保留 `disp.branch: symmetric`。方向性噪声可能使任一分支的结果存在偏差。

按以下顺序检查 `output/3_disp/` 中的结果。

1. **`figures/fj_reference.png`** —— 黑色参考曲线须沿物理上合理的基阶脊。若跳到高阶，在 `disp.fj_points` 中给出基阶脊上的一个或多个 `[frequency_Hz, phase_velocity_km/s]` 点。脊变模糊或参考曲线异常上升时，将 `disp.fj_band_hz` 限在清晰频段。线状测线的 F-J 谱可能空间混叠；必要时用可信的外部一维模型（`disp.reference: model`，两列深度和 Vs，单位 km 和 km/s）或参考曲线（`disp.reference: file`，频率 Hz 和相速度 km/s）。文件填在 `disp.reference_file` 中。
2. **`figures/phase_curves.png`、`figures/group_curves.png`** —— 目标频带内应有连贯曲线、合理的中位数及足够的台对。偏离参考曲线很大或突然跳变可能表示整周数错误。对照 16–84% 范围及 `data/median_vs_reference.csv`；偏离超过假设的 `disp.reference_error` 是警讯。即使吻合也可能隐藏整周数错误。
3. **`figures/rejections.png`** —— 查看剔除比例。每个频率、每种速度的图中，有互相关的台对各计一次，归入通过或按检查顺序（`lant/dispersion.py` 中 `REASONS` 的顺序）遇到的第一个剔除原因，因此各项比例之和为 100%。日志按所有适用原因计数，同一个剔除值可能计入多项。低频常受路径长度限制，高频受 SNR 限制，整周不确定性和跳周（包括相速度推导出的群速度与实测群速度不一致）限制相速度测量。弄清原因前保留质控阈值。刀切误差缺失或偏大时检查子叠加的时长和质量。
4. **`figures/pair_*.png`** —— 相速度拾取应沿连续相位峰，群速度拾取应沿连贯能量脊。结合波形检查到时窗。

修改参考设置后重跑频散。`data/dispersion.csv` 包含通过质控的测量（每个台对、频率一行，被剔除的速度留空）；`measurements.h5` 包含测量值及剔除标记；`reference.csv` 记录参考曲线。

若 F-J 参考只覆盖可测频带的一段清晰部分，先反演这段的测量值。为扩展测量频带，保存该次模型的副本，并设置：

```yaml
disp:
  reference: model
  reference_file: reference_model.csv
```

此处 `reference_model.csv` 为 `output/4_inv/data/vs_model.csv` 的副本，放在配置文件旁。参考曲线正演与反演采用相同材料假设（包括 `inv.vp_vs_ratio`）。以它为参考再测量一次频散，然后重新反演。多次更新模型参考会使接受的测量值偏向模型。

## 4. 反演走时

```bash
lant inv -c my.yaml
```

默认反演相走时。由频散中位数拟合一维起始模型；未指定网格间距或深度节点时自动推导。从频散曲线的可靠部分选择 `inv.band_hz`。若已知浅部地层干燥，可在拟合模型前根据物理依据选择 `inv.vp_vs_ratio`（见[方法第 8 节](methods.zh.md#8-局限)）。

| 检查 `output/4_inv/` 中的文件 | 判断方法及处理 |
|---|---|
| `figures/start_model.png`、`data/start_fit.csv` | 检查中位数拟合及每个周期的台对数。拟合差时检查测量频带、材料属性假设和起始模型。 |
| `figures/residuals.png`、`data/residuals.csv` | 最终模型通常应降低同一批数据的残差 RMS。检查个别周期持续拟合差及覆盖弱的情况。 |
| `figures/paths.png` | 检查路径覆盖范围。线状测线的路径图和深度灵敏度图显示数据能约束的剖面范围。 |
| `figures/slices.png`、`figures/sections.png` | 查看覆盖范围内连贯的结构（线状测线画剖面）。检查 `data/vs_model.csv` 中的偏导数权重和 DWS；DWS 为零的节点无灵敏度。反演日志中的网格节点数（纬度 × 经度）包括固定的外圈边界；`vs_model.csv` 每层只输出内部水平节点，因此日志中的 38 × 38 节点对应 CSV 每层 36 × 36 行。最后一个深度为固定半空间。解释细节前先做下一步分辨率测试。 |

若模型过于粗糙或平滑，可扫描平滑权重：

```bash
lant lcurve -c my.yaml
```

检查 `output/5_lcurve/figures/lcurve.png`。折中曲线拐角处（红圈）的权重为 `inv.weight`（默认 0.15）的候选值；灰色点的残差和粗糙度都大于另一权重，没有收敛，不参与找拐角。检查对应残差，设置权重后重新反演。每个权重需运行一次反演。

## 5. 测试空间分辨率

选择至少为反演日志中水平网格间距两倍的格子尺寸。例如网格间距不大于 0.75 km 时：

```bash
lant checker -c my.yaml --size 1.5
lant checker -c my.yaml --size 3 --flip-depth 0.5
```

测试用起始模型叠加正负交替扰动（默认 ±10%），采用相同的路径和周期，以及真实反演残差估计的噪声。可选的深度反号用于测试垂向分辨率。根据目标结构测试多个尺度。

检查 `output` 下的 `5_checker_*` 文件夹。在 `figures/checker.png` 中逐深度比较输入和恢复图形；`data/recovery.csv` 给出有灵敏度节点上恢复图形的相关系数和振幅恢复斜率。恢复差提示该尺度和深度的特征分辨率弱。棋盘恢复良好表明覆盖和正则化能分辨该图形；方向性噪声、高阶面波干扰及整周数错误仍可能使真实模型存在偏差。

## 重跑和故障排查

完成的步骤在 `params.yaml` 中记录输入和设置。前一步改变后依次重跑依赖它的步骤。清洗和互相关会复用符合条件的已完成日期。运行中断时检查 `log.txt` 后重跑。工作进程内存不足时减少 `cores` 后重试。通过[参数](parameters.zh.md)及[方法](methods.zh.md)了解质控阈值和结果所依据的假设。
