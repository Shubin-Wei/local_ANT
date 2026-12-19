# 参数

中文 | [English](parameters.md)

配置文件里的每个设置、默认值和依据。带同样注释的模板是 `lant/config_template.yaml`（`lant init` 会写出一份填好的）。"约定"表示取值是一种选择，不是理论或文献给出的值，有理由时就改。

## 配置阅读顺序

模板按处理步骤分组，每组先看与自己的数据有关的设置。下表的默认值与模板一致；“init”表示模板为 `null`，由初始化给建议值。

| 模板标记 | 使用时机 | 重点 |
|---|---|---|
| REQUIRED（必填） | 初始化时提供 | 输出目录、原始记录目录、台站表、相速度范围 |
| REVIEW（需核对） | 首次运行前及每步检查结果时 | 台阵、通道、响应、日期、采样率、频带、时延、段长、子叠加；F-J 参考和距离；反演频带、Vp/Vs、网格及平滑；计算资源 |
| ADVANCED（高级） | 有具体质控或模型依据时 | 互相关叠加、频散处理和质控阈值、反演阻尼及速度限制、绘图 |

## 必填输入

| 键 | 含义 |
|---|---|
| `output_dir` | 全部结果的文件夹，每步一个子文件夹 |
| `data.raw_dir` | 连续记录的文件夹（ObsPy 能读的任何格式、任何目录结构） |
| `data.station_file` | 带表头的台站表（`network station longitude latitude [elevation] [start end]`），或 StationXML。`start`、`end`：该行仪器在该位置的时间（仪器搬过）；同一代码多行时命名为 `NET.STA@1`、`@2`……（教程第 0 节） |
| `data.velocity_range_kms` | 本区 Rayleigh 波相速度的最慢和最快值（km/s） |

## data

| 键 | 默认 | 含义与依据 |
|---|---|---|
| `array` | `"areal"` | 台阵布设形式：`areal`（面状台阵：深度切片、两条剖面、二维棋盘）或 `line`（线状测线：沿测线一条剖面、不画深度切片、沿测线的一维棋盘） |
| `channel` | `"*Z"` | 垂直分量的通道代码（通配符） |
| `response` | `null` | 响应文件（StationXML、RESP、dataless SEED；文件或文件夹）：去响应到速度，预滤波在 `cc.fmin_hz`–`cc.fmax_hz` 内平坦（因此这时 `lant clean` 也要用到频带）。仪器不全相同时需要；相同仪器相位响应在互谱中相消，谱白化减弱振幅差异（方法第 2 节） |
| `start_date`、`end_date` | `null` | 使用的第一天和最后一天（UTC）（`lant clean` 和 `lant cc` 都用：去掉某些天不必重新清洗） |
| `exclude_stations` | `[]` | 不用的台站，台站表里名字的列表（全是数字的名字加引号，`["001"]`）；两步都用 |

## clean（第 1 步）

| 键 | 默认 | 含义与依据 |
|---|---|---|
| `fs_hz` | init | 降采样后的采样率，须能由每个原始采样率整数倍抽取。建议值：每个原始采样率都能整数倍抽取到的最高整数采样率；找不到时，若每个原始采样率都是最低原始采样率的整数倍则取后者，否则 init 停止（去掉某一种采样率的记录，或先重采样）；lant clean 在读任何一天之前列出采样率不是 `fs_hz` 整数倍的台站。清洗后的数据占 台站数 × 天数 × 86400 × fs × 4 字节；降低 fs（同时保证 `cc.fmax_hz` ≤ 0.4 fs）可省磁盘和时间 |

## cc（第 2 步）

| 键 | 默认 | 含义与依据 |
|---|---|---|
| `fmin_hz` | init | 频带下限。建议值：最长台对 r_max 为最快速度下的 2 个波长，f = 2 v_fast / r_max（两台法远场，Bensen et al. 2007；Luo et al. 2015），再按高斯滤波器半增益宽度下调，× (1 − √(ln 2/α))（α = 5），再向下取到 1、1.5、2、3、4、5、7.5 × 10^k（与反演频率相同的整齐数） |
| `fmax_hz` | init | 频带上限，不超过 0.4 × `clean.fs_hz`（奈奎斯特采样定理；抗混叠低通在 0.8 倍奈奎斯特频率）。建议值：0.4 × 建议的 `clean.fs_hz`（保留 3 位有效数字，仍须核对上限）。实际能测到多高由数据决定：看 `lant disp` 图里的信噪比和剔除情况，再把它（连同 `clean.fs_hz`）降到有数据的频段 |
| `maxlag_s` | init | 时延窗。建议值：r_max / (0.6 v_slow) + 4 / fmin，向上取到 1、1.5、2、3、4、5、7.5 × 10^k。0.6 为约定：频散层中群速度可远低于相速度；4 个周期留作到时之后的噪声窗 |
| `segment_s` | init | 段长，须大于最大时延的两倍（换算为采样点并取整后也须满足），且至少覆盖频带下限的两个周期（循环相关）。建议值：max(2.5 maxlag, 10 / fmin)，向上取到 1、1.5、2、3、4、5、7.5 × 10^k |
| `substack_hours` | 24 | 子叠加长度，即刀切误差的组（默认刀切质控至少需要 3 个有效组；须为 24 的整数因子）。`lant init` 在中位台对同时记录满 3 天时建议 24 小时，否则按同时有记录的台对的重叠小时数中位数，建议估计能得到 3 组的最长子叠加（最少 1 小时），并列出每种长度预计不足三组的台对数和 `2_cc/data/days` 的大小：短的保住重叠短的台对，长的省磁盘和时间 |
| `max_distance_km` | `null` | 只计算这一距离以内的台对。每天只读取入选台对涉及的台站，没有入选台对的日期跳过 |
| `notch_hz` | `null` | 从叠加互相关中零相位陷波去掉的窄带单频干扰：`[[f_Hz, 半宽_Hz], ...]`；`null`：不陷波（lant cc 在日志中列出它找到的谱线） |
| `overlap` | 0.5 | 段的重叠（Welch 平均；Seats et al. 2012） |
| `max_over_std` | 20 | 去趋势后的最大绝对振幅超过该台站日去趋势段 RMS 中位数这么多倍的段不用（NoisePy，Jiang & Denolle 2020）。0 关闭峰值筛选。始终剔除缺数段和去趋势后残差全零的段。日志按台站给出无缺数段中没用上的比例 |
| `stack_method` | `robust` | 子叠加的叠加方式：`robust`（每个子叠加一个 Huber 权重，Huber 1981；Pavlis & Vernon 2010：受干扰的一天或一小时权重降低，波形不变；无降权时与 `linear` 相同）或 `linear`（全部段的平均，Bensen et al. 2007）。见方法第 3 节 |

白化用 F / max(|F|, A)，A 为 |F| 的滑动平均，窗口为 11 个 FFT 频点（受保留频点数限制）。对应频率宽度约为 11 / `cc.segment_s` Hz（方法第 3 节）。

## disp（第 3 步）

| 键 | 默认 | 含义与依据 |
|---|---|---|
| `fmin_hz`、`fmax_hz` | `null` | 测量频带；`null`：互相关频带向内收，使端点滤波器的半增益点在带内，f_c (1 ∓ √(ln 2/α))，取落入该范围的首尾 1-2-5 网格频点。测量频率取带内的 1-2-5 网格：在 1–2、2–5、5–10 × 10^k Hz 各段内以该段下端的十分之一为步长（1.0、1.1、… 1.9、2.0、2.2、… 4.8、5.0、5.5、… 9.5、10 Hz），相邻相差 4–10 %，接近 AFTAN 和 EGFAnalysisTimeFreq 对数等间隔网格的相对间距，取整齐的数；反演每隔五个取一个（1、1.5、2、3、4、5、7.5 × 10^k Hz），并按方法第 6 节的规则保留远离网格的端点 |
| `reference` | `fj` | `fj`（本台阵 F-J 谱）、`model`（一维 Vs 模型）、`file`（一条曲线），见方法第 4 节 |
| `reference_file` | `null` | `model`：`depth_km Vs_km/s`（一维），或 lant inv 的 `vs_model.csv` 放在 `output_dir` 之外的副本（三维：每个台对取模型沿其直线路径的慢度平均后倒数得到相速度，Levshin & Ritzwoller 2001；模型的相速度按 `inv.vp_vs_ratio` 计算）；`file`：`frequency_Hz c_km/s`。改动该文件，或模型参考时改动 `inv.vp_vs_ratio`，已有测量即过期 |
| `fj_band_hz` | `null` | F-J 拾取的频段（`null`：全部测量频率；有引导点时先在全频带追踪再截取） |
| `fj_max_distance_km` | `null` | 只用台距不超过这个值的台对算 F-J 谱（`null`：全部台对，CC-FJpy 对给它的所有台对积分）；F-J 研究自行选定台对的距离范围：从互相关图上读面波能看到多远 |
| `fj_points` | `null` | 从 `fj_reference.png` 读取基阶脊上的引导点 `[[频率_Hz, 速度_kms], ...]`。所有引导点共同约束一条 F-J 脊。脊连续时可以只给一个点 |
| `fj_smoothness` | 10 | 自动拾取时每个相邻速度差平方的惩罚系数（速度用 km/s）。0 恢复逐频率最大值。`fj_points` 优先 |
| `fj_method` | `mfj` | F-J 变换核函数：`mfj`（改进 F-J，采用第一类零阶汉克尔函数 H₀⁽¹⁾，Xi et al. 2021，抑制交错假脊）或 `fj`（经典 J₀ 变换，Wang et al. 2019） |
| `alpha_mode` | `wavelength` | 高斯滤波器宽度 α：`wavelength`（先按路径波长数的平方根缩放，隔离后按波长数线性缩放，范围 5–50）或 `distance`（EGFAnalysisTimeFreq 台距插值表） |
| `phase_match_isolate` | `true` | 两遍法 AFTAN 相位匹配时域隔离：在测量 U 和 c 前先做一次相位均衡与时域加窗，隔离基阶面波（Levshin & Ritzwoller 2001） |
| `branch` | `symmetric` | 测哪一侧的时延：`symmetric`，正时延与反转后的负时延的平均（Bensen et al. 2007）；`stronger`，每个台对用信噪比较高的一支（Yang & Ritzwoller 2008），只作为噪声极端来自一侧、剩下台对很少时的备选（看 `2_cc/figures/noise_direction.png`）。它消除不了噪声与路径成 θ 角入射造成的 1/cos θ 偏快 |
| `group_window` | 0.3 | 设 w 为该值，主脊搜索范围为 max(0.5, 1−2w) 到 1+w 倍参考群速度（默认 0.5–1.3 倍）；超出 ±w 有罚项，定整周数处须在 ±w 内。刀切群到时用以全叠加到时为中心的对称窗。 |
| `snr_min` | 10 | 到时的最低信噪比（Bensen et al. 2007；Lin et al. 2008；EGFAnalysisTimeFreq（Yao et al. 2006）用 5） |
| `min_wavelengths` | 2 | 相速度 c 的最短路径（波长数）（EGFAnalysisTimeFreq 的默认值，其手册按远场表达式给 2–3；Bensen et al. 2007：3；Luo et al. 2015：1–2） |
| `group_min_wavelengths` | 3 | 群速度 U 的最短路径（波长数）（Bensen et al. 2007 第 5 节） |
| `max_jackknife_rel` | 0.02 | 刀切标准差与 c 之比的上限，群速度为与 U 之比（约定；`null` 为不用） |
| `reference_error` | 0.1 | 参考曲线最大误差的假定值；只在路径不超过 1/(2 × 此值) 个波长处确定整周数（理论：分支间距的一半） |
| `slip_cycles` | 0.3 | 相位跳动超过这么多周时曲线结束（AFTAN） |
| `min_points` | 6 | 接受曲线的最少连续频点数（约定） |

## inv（第 4 步）

| 键 | 默认 | 含义与依据 |
|---|---|---|
| `data` | `phase` | 反演的走时：`phase`、`group` 或 `both`（`3_disp/data/dispersion.csv` 里的 Rayleigh 波相速度和/或群速度） |
| `band_hz` | `null` | `[lo, hi]` Hz：只反演 `3_disp/data/dispersion.csv` 中这个频段的测量值，例如去掉台对很少、会把深度节点拉到数据分辨不了的深度的频率（看 `4_inv/data/start_fit.csv` 中每个周期的台对数和棋盘测试）；`null`：全部 |
| `vp_vs_ratio` | `null` | 正演用的 Vp / Vs（起始模型、反演、棋盘测试、`lant disp` 的模型参考）；`null`：Brocher（2005），Vs 为 0.25–0.4 km/s 时 Vp/Vs 约为 4.2–5.7，相当于含水沉积；浅部是干的时设定（例如 1.8）；该比值至少为 √2（泊松比非负），用于整个模型；密度仍按 Brocher（方法，局限） |
| `grid_km` | `null` | 水平节点间距；`null`：所选速度类型在反演频带内全部实测波长中位数 / 3，向下取到 1、1.5、2、3、4、5、7.5 × 10^k（横向分辨率约一个波长，至少用三个节点采样） |
| `depths_km` | `null` | 深度节点；`null`：从 0 起步长 max(最短波长/4, 深度/4)，到超过最长波长一半为止（Foti et al. 2018 第 4.2.3 节），取整齐的深度（见方法说明）；最后一个节点是固定半空间 |
| `start_model_file` | `null` | `depth_km Vs_km/s`；`null`：对所用数据的中位数曲线做一维反演 |
| `weight` | 0.15 | 平滑权重（无量纲：相对走时均方根拟合差与三分之一中位波长上相对速度变化均方根之比，与网格间距无关，数据项和模型项均为相对量；越大越平滑；可用 `lant lcurve` 查看折中；不是 DSurfTomo.in 里的 weight）。默认 0.15 为起点，按实际数据的 L 曲线及恢复效果选择 |
| `iterations` | 6 | 三维反演迭代次数 |
| `damping` | 0.03 | 相对速度扰动向起始模型的阻尼（与 `weight` 同为无量纲），使没有射线的节点留在起始模型附近。约定 |
| `outlier_mad` | 3 | 各周期相对残差的 Huber IRLS 阈值 k × 1.4826 MAD，相速度和群速度分开（Leys et al. 2013：3 为"非常保守"；不足 20 条时合并同类相邻周期，MAD 为零时权重为 1） |
| `vs_min_kms`、`vs_max_kms` | `null` | Vs 上下限；`null`：起始模型最慢 Vs 的 0.6 倍（向下取整）和最快的 1.4 倍（向上取整）（约定） |

## checker

| 键 | 默认 | 含义与依据 |
|---|---|---|
| `amplitude` | 0.1 | 起始模型的 ±10 % |
| `noise` | `auto` | 按周期和速度类型取三维模型剩余残差的稳健标准差（1.4826 MAD，s）（Rawlinson & Spakman 2016：噪声与数据相当）；或给秒数 |

## plots、cores

| 键 | 默认 | 含义 |
|---|---|---|
| `plots.relief` | `auto` | 地图底下的地形：`auto` 优先使用环境变量 `LANT_RELIEF`，未设置时用 GMT 的 `@earth_relief_03s`（需要联网；取不到时画不带地形的图）、地形网格文件，或 `null` |
| `plots.sections` | `true` | 面状台阵：是否画两条主方向自动剖面（`sections.png`）并在 `slices.png` 上叠画剖面线（`false` 跳过；线状台阵始终沿测线画剖面） |
| `plots.vs_range_kms` | `null` | 剖面的 Vs 色标范围（`null`：台站下方模型的 2–98 % 分位）；每张切片有各自的色标 |
| `plots.slice_depths_km` | `null` | 平面切片的深度（`null`：反演的每个深度节点，最多 12 个） |
| `plots.dpi` | 300 | PNG 图的分辨率 |
| `cores` | `auto` | `auto`：空闲 CPU 的 80 %（共享机器上给别人留余量）；或正整数。`lant init --cores N` 用 N 建索引，并写入配置供后续步骤使用；省略 `--cores` 时保持 `auto` |
