# 教程：从记录到三维模型，一步一步来

中文 | [English](tutorial.md)

按顺序一步一步运行，每一步看完它的图和日志再做下一步。重跑某一步只覆盖它自己的文件夹，它后面的步骤也要跟着重跑。前面某一步中途停了、在用它结果的步骤之后又跑过、或者设置改过之后没有重跑（对 `lant clean` 还包括台站表和响应文件的内容），后面的步骤都不会用它的结果，并提示要重跑哪一步。Ctrl-C、`kill` 或作业调度系统取消作业时，这一步连同它的工作进程一起停下，记为 stopped；重跑即可接着做完（`lant clean`、`lant cc` 会复用已完成的日子）。工作进程被系统杀掉（多半是内存不够）时，这一步报错停下而不是一直等着：减少 `--cores` 再跑。

每一步写到输出目录下自己的文件夹：

| 文件 | 内容 |
|---|---|
| `figures/` | 要检查的图 |
| `params.yaml` | 这一步用的设置、它推出的每个值和推出规则，运行状态（running、finished、stopped）和起止时间、前面各步的完成时间（用的是哪一次的结果），以及 Python 和主要软件包的版本 |
| `log.txt` | 这一步打印的全部内容（带时间），最后是关键数字 |
| `data/` | 结果数据，下一步的输入（一般不用打开） |

## 0. 输入和配置

需要：

- 连续记录的文件夹，ObsPy 能读的任何格式（miniSEED、SAC 等），任何目录结构；
- 带表头的台站表，例如

  ```
  network station longitude latitude elevation
  XX S001 100.12345 30.12345 1520
  ```

  （逗号或空格分隔；可以没有 network 列；也可以是 StationXML）。名字必须与记录头里的代码一致：lant 严格对应，对不上的会列出来。

  仪器在观测期间搬过（同一批节点先后布设几条测线）：加 `start`、`end` 两列（UTC，`2026-09-15` 或 `2026-09-15T08:30:00`；空着表示不限），每个位置一行，相当于 StationXML 台站的 epoch。只用每行时间内的记录，每行算一个台站，按时间先后命名为 `XX.S001@1`、`XX.S001@2`……这样所有测线和同时记录的跨线台对可以放在一个工程里处理；
- 本区 Rayleigh 波相速度大致的最慢和最快值（km/s），例如软沉积 0.2–1.5，硬岩 1.5–3.5。

```bash
lant init -o my.yaml --raw /data/raw --stations stations.txt --out /data/out --velocity 0.3 3.0
```

测线台阵加 `--array line`（或在配置文件里设 `data.array: line`）：`lant inv` 和 `lant checker` 改画沿测线的剖面和沿测线变化的棋盘，不画深度切片。默认的 `areal` 用于面状台阵。

`lant init` 读记录头，列出有记录的日期，写出 `my.yaml`（新文件，已有同名文件时不覆盖），给出起止日期、采样率、互相关频带、时延窗、段长和子叠加长度的建议值。起止日期取台站·天数最多的那段连续日期（布设期间）：时间错的文件（例如 1970-01-01）和布台、收台期间零星的记录不在其中。子叠加是刀切误差的组，至少要 3 组：台对的中位同时记录时间够 3 天时取 24 小时，即 Bensen et al.（2007）的逐日互相关；`lant init` 还列出每种长度会有多少台对不足 3 组、互相关日文件有多大。采样率建议的是原始采样率能整数降到的最高值，能测到多高的频率要由数据决定；日志里写着清洗后数据的大小，降低 `clean.fs_hz`（`cc.fmax_hz` 不超过它的 0.4 倍）可按比例省盘。每个建议值上方写明规则和代入的本台阵数字（例如 `2 x v_fast 3 km/s / longest pair 9.8 km = ...`）。打开文件读一遍，每个设置都有注释；你更清楚的就改（例如台站仪器不全相同时填 `data.response`）。[`examples/example.yaml`](../examples/example.yaml) 是 `lant init` 写出的一份完整配置示例。

## 1. 数据清洗：`lant clean -c my.yaml`

做什么：建立记录索引，与台站对应，把每个台站的每个 UTC 日清洗后写出：缺数保持为缺数，去中位数，去仪器响应（给了 `data.response` 时），低通后降采样到 `clean.fs_hz`（方法第 2 节）。这一步不按振幅丢数据，按段剔除在 `lant cc` 里做。

检查：

- **`log.txt`**：台站对应情况（没有记录的台站、表外台站的记录、有多个传感器的台站）、不是地震记录的文件、复用的天；每清洗完一天写一行，一天较长时至少每分钟写一次已读的台站·天数。
- **`figures/stations.png`**：台站是否齐全、位置是否正确。

结果（在 `data/` 里）：`days/YYYY-MM-DD.h5`（每天一个数组：台站 × 样点，没有有效样点处为 NaN）、`stations_used.csv`、`availability.csv`、`record_index.csv`。只有原始文件、从中读取的台站和通道、响应文件或设置变了的天才会重新清洗。

## 2. 互相关：`lant cc -c my.yaml`

做什么：读清洗后的数据，分段，去掉含缺数或振幅过大的段，谱白化后计算每个台对的互相关，叠加（方法第 3 节）。`data.exclude_stations` 里的台站和 `data.start_date` / `end_date` 以外的天直接不用，不必重新清洗。

检查：

- **`log.txt`**：用到的台站、台对和天数，复用的天；按台站统计无缺数的段中没用上的比例（去趋势后峰值超过台站日去趋势段 RMS 中位数的 `cc.max_over_std` 倍，或残差全零）：中位数、最大值及其台站、超过 50 % 的台站。丢掉大部分段的台站受了干扰或有故障，如果它的互相关也不对，用 `data.exclude_stations` 去掉。
- **`figures/ccf_sections.png`**：互相关随台距排列，互相关频带按周期的 1-2-5 序列（… 0.5、1、2、5、10 s）分成子频段，各画一幅并排，0.5 s 以下的周期合成一段（周期范围更窄时滤波后的波形接近单个周期），例如 0.1–20 Hz 分为 0.1–0.2、0.2–0.5、0.5–1、1–2、2–20 Hz。每幅为按台距分组平均的互相关图像（蓝白红，按 98 % 分位截断），分组宽度为台间距（取到 1-2-5，测线上大致一个台间距一道；超过 250 组时加倍），每个台对先按自身最大值归一化。每个频段的时窗取该频段最低频率的 20 个周期和最慢速度在最长台对处到时的 1.1 倍中较短者（向上取到 1-2-5，不超过 `cc.maxlag_s`），台距画到最慢速度在这段时间内走到的距离：高频段只显示其信号能到达的短台距。日志里写着每个频段的时窗、台距和分组宽度。已有 `2_cc` 时重画这些图：`python -m lant.plotting.cc_figures -c config.yaml`。面波表现为两条虚线（速度范围）之间的时距同相轴。噪声来自各个方向时零时延两侧都有；来自一个方向时主要在一侧。
- **`figures/ccf_time_*.png`**：三个台对：叠加波形及其信号窗（灰）和噪声窗（蓝），按时间排列的子叠加，以及前 n 个子叠加的叠加信噪比和随机噪声的 √n 增长线。到时应稳定，信噪比应随 n 增大，增长不超过 √n。某个子叠加明显不同，说明当天某台有问题（钟差、仪器）或有强的局部源。可用 `data.exclude_stations` 去掉该台，或用 `data.start_date` / `end_date` 去掉这些天，再重跑这一步。
- **`figures/noise_direction.png`**：噪声往哪个方向传播，每个子频段一幅玫瑰图（北向上，顺时针）：每个 10° 扇区为能量往该地理方位角传播的各支信噪比的中位数。噪声来自相反方向。玫瑰图接近圆形说明噪声来自各个方向；有凸瓣说明噪声主要来自一侧，实测速度可能有偏差（方法第 1、5 节）。没有足够长的台对使窗口避开零时延的频段不画，日志中写明。

结果（在 `data/` 里）：`stack.h5`（叠加）、`days/*.h5`（每天的子叠加）。`lant export-sac -c my.yaml -o 目录` 把叠加写成 SAC 文件，供其他软件使用；目录要是新的（或其中没有 SAC 文件）。

## 3. 相速度和群速度：`lant disp -c my.yaml`

做什么：参考曲线，然后每个台对的相速度、群速度及其刀切误差，质量控制（方法第 4–5 节）。

第一次运行前，从 `lant cc` 的互相关图上读面波能看到多远，写成 `disp.fj_max_distance_km`（F-J 谱只用这个距离以内的台对；`null`：全部台对）。

速度在对称分量上测量（`disp.branch: symmetric`，默认）。`disp.branch: stronger` 对每个台对用信噪比较高的一支测量，只作为噪声极端来自一侧、剩下台对很少时的备选。它消除不了噪声与路径成 θ 角入射造成的 1/cos θ 偏快；80 % 噪声来自一个扇区的合成检验中，对称分量的误差仍然更小（参数 `disp.branch`）。

按顺序检查：

1. **`figures/fj_reference.png`**：全流程最重要的检查。图像是 F-J 谱的正值部分，逐频率归一化（负旁瓣为 0）。黑线（参考曲线）必须在**基阶**脊上，即每个频率最慢的那条脊。如果某处跳到了高阶：
   - 从图上读基阶脊上的一个或几个点，写成 `disp.fj_points: [[频率_Hz, 速度_kms], ...]`：lant 从这些点出发沿脊拾取，与 EGFAnalysisTimeFreq 点击后的做法相同（脊连续时一个点就够）；
   - 或把拾取限制在基阶清楚的频段：`disp.fj_band_hz: [下限, 上限]`；
   - 或给一维模型（`disp.reference: model`，`disp.reference_file: model.txt`，两列 `depth_km Vs_km/s`），或一条曲线（`disp.reference: file`，两列 `frequency_Hz c_km/s`），

   然后重跑 `lant disp`（红色十字为给的点）。紫色菱形是实测相速度的中位数，应落在参考曲线上或其附近。[示例](../examples/README.zh.md)第一部分中有一段频率上第一高阶模式比基阶强，示例从一个点出发沿基阶拾取。

   脊变模糊的频段（常在高频端）拾取值散乱，平滑后的参考曲线可能随频率上升；群到时是在参考群速度附近找的，这时参考群速度错了，测出的速度也跟着错。lant 会在日志里提示（“WARNING: the reference phase velocity rises with frequency at ...”）。把 `disp.fj_band_hz` 限制在脊清楚的频段。要测到这个频段以外，按 Bensen et al. (2007)、Lin et al. (2008) 的做法：用清楚频段的测量跑一次 `lant inv`，把它的模型作为第二次 `lant disp` 的参考：

   ```yaml
   disp:
     reference: model
     reference_file: OUTPUT/4_inv/data/vs_model.csv
   ```

   用三维模型（`vs_model.csv`）时，每个台对有自己的参考，即模型沿两台连线平均的相速度（Levshin & Ritzwoller 2001）；用一维起始模型（`start_model.csv`）时所有台对共用一条。

   F-J 参考覆盖了测量频段时，不需要这样做。整周数只在每段曲线的起始频率上按参考选，多数台对在那里约为 2 个波长长，相邻整周数的速度差约 50 %，台对之间十几个百分点以内的差别不会选错；更高的频率沿相位连续追踪。参考还决定群到时的搜索窗（参考群速度 ±`disp.group_window`），换参考会改变哪些频率被接受，接受的值偏向参考：参考偏慢，多接受的就是慢的台对。三维模型作参考只用一遍：每得到一个新模型就再跑 `lant inv` 和 `lant disp`，会把测量值拉向模型（日志会提醒；方法第 4 节）。

   测线台阵的 F-J 谱常常不清楚（台对少、台距分布不均）。这时用附近面阵或文献给出的一维模型或曲线（`disp.reference: model` 或 `file`）。
2. **`data/median_vs_reference.csv`**：偏离达 20 % 以上，或在相邻频率间跳动，说明整周数有错（参考曲线有错）；稳定的几个百分点偏离是与参考的真实差别。
3. **`figures/phase_curves.png`**、**`figures/group_curves.png`**：所有接受的曲线（重叠越多颜色越深）、中位数、16–84 % 范围和参考，下方是每个频率的台对数。相速度的 16–84 % 范围偏离参考超过 `disp.reference_error` 的频率上，整周数的前提不成立：用第一遍反演的三维模型作一次参考，或用 `inv.band_hz` 去掉这些频率。范围贴近参考并不能说明整周数都对（方法第 5 节第 6 步）；**`figures/rejections.png`**：每个频率被接受和被拒的台对所占比例，堆叠显示，被拒的值按其第一个原因归类（原因名称见方法第 5 节）。
4. **`figures/pair_*.png`**：三个示例台对：互相关及两个速度之间的窗口，左边群速度图像、右边相速度图像（波峰对应各种可能的整周数），虚线为参考。接受的相速度应落在同一条波峰上，群速度应在能量极大上。

不要为了多出点而放宽质控：`disp` 里的数字及其依据见 [parameters.zh.md](parameters.zh.md)。

结果（在 `data/` 里）：`dispersion.csv`（接受的值，每行一个台对和频率，`c_kms`、`u_kms` 两列及其刀切误差 `sigma_kms`、`u_sigma_kms`，被拒的一项留空；是 `lant inv` 的输入）、`measurements.h5`（全部值及每个被拒值的原因）、`reference.csv`、`fj.h5`、`median_vs_reference.csv`。

## 4. 三维反演：`lant inv -c my.yaml`

做什么：平均曲线、深度节点和一维起始模型、网格，以及相速度走时、群速度走时或两者的三维直接反演（`inv.data`；方法第 6 节）。推出的数字（深度节点、网格间距、Vs 上下限）会打印出来并记在 `params.yaml` 里；要改哪个，就写进 `inv` 再重跑。

检查：

- **`figures/start_model.png`**：起始模型是否拟合平均曲线。
- **`figures/residuals.png`** 和 `data/residuals.csv`：最终模型的残差应比起始模型小；按周期的均方根说明哪里拟合较差。
- **`figures/paths.png`**：数据覆盖在哪里。测线的路径在地图上会叠在一起，因此改画沿测线的两幅：(a) 每条路径按其周期画成从台到台的横线；(b) 反演的导数权重和（各节点上所有走时导数之和，把路径密度和深度敏感性合在一起）沿测线随深度的剖面。
- **`figures/slices.png`**、**`figures/sections.png`**：模型在反演的每个深度节点（最多 12 个）的切片，以及沿切片上所画两条剖面线的剖面。只在分辨率检验能恢复异常的地方解释。

结果（在 `data/` 里）：`vs_model.csv`（经度、纬度、深度、Vs、相对起始模型的 dVs（%）、DWS：0 表示该节点没有数据；最后一个深度是反演节点下方固定的半空间）、`start_model.csv`、`start_fit.csv`、`residuals.csv`，以及 `dsurftomo/`（DSurfTomo 格式的工程，原版 DSurfTomo 也能直接运行；其中 `DSurfTomo.in` 写的是 lant 的平滑权重、阻尼和异常值倍数，标度与原版不同，用原版运行前要重新设置这三项）。

**平滑权重：`lant lcurve -c my.yaml`。** `inv.weight` 是相对走时残差与模型相对粗糙度之间的折中；两者都是相对量，数值不随台阵尺度变化，但取决于数据的噪声，默认值 0.2 只是起点。`lant lcurve` 用 0.02 到 2 的权重各反演一次（`--weights` 可另给），画出 `5_lcurve/figures/lcurve.png`：各最终模型的均方根粗糙度对均方根残差（在各权重都保留的走时上计算；Hansen 1992）。取 L 拐角附近的权重（日志给出曲率最大的点），写进 `inv.weight` 后再跑一次 `lant inv`。每个权重要花一次反演的时间。

## 5. 分辨率检验：`lant checker -c my.yaml --size 公里数`

格子边长 `--size` 公里、幅度 ±10 %（`checker.amplitude`）的棋盘，噪声与数据相当；`--flip-depth 公里数` 使图样在该深度以下反号。做几个尺寸，例如网格间距的 2、3、4 倍（至少 2 倍：格子等于网格间距时图样在每个节点上都是 0）：

```bash
lant checker -c my.yaml --size 1.5
lant checker -c my.yaml --size 3
lant checker -c my.yaml --size 3 --flip-depth 0.5
```

看 `figures/checker.png`（各深度的输入与输出）和 `data/recovery.csv`（按深度的相关系数和斜率；斜率即恢复的比例）。`data/model.csv` 给出每个节点的真实扰动和恢复扰动，可用来自己出图。

## 真实数据的图出现异常：原因和处理

野外数据的日志和图中常见的现象、通常的原因，以及对应的设置。

| 步骤 / 图 | 看到的现象 | 物理或数据原因 | 怎么处理 |
|---|---|---|---|
| `lant init` 日志 | 建议的 `clean.fs_hz`、`cc.fmax_hz` 很高，清洗后数据要几百 GB | `cc.fmax_hz` 按原始采样率的奈奎斯特频率推出，不看台阵能测到多高 | 按要测的最高频率降低 `clean.fs_hz`，`cc.fmax_hz` ≤ 0.4 × `clean.fs_hz`；拿不准时先取低一些，看 `2_cc` 的图再定 |
| `lant init` 日志 | 列出明显错误的日期（例如某年 1 月 1 日），或台站很少的零散日期 | 采集器时钟未锁定；布台、收台期间 | `lant init` 自动取台站·天数最多的连续日期；必要时手改 `data.start_date` / `end_date` |
| `lant clean` 进度 | 台站·天数几分钟不变 | 几天并行读大文件 | 正常，等待；不要中断重跑 |
| `ccf_sections.png` | 等间隔的竖条纹，各台距都一样 | 窄带谱线（采集器时钟、机械），`lant cc` 日志的 WARNING 列出其频率 | 把这些频率写进 `cc.notch_hz`，重跑 `lant cc` |
| `ccf_sections.png` | 远台距只有一侧分支强 | 噪声源分布不均匀 | 看 `noise_direction.png`；保持 `disp.branch: symmetric`（`stronger` 只提高信噪比，消除不了斜向入射的 1/cos θ 偏快） |
| `ccf_sections.png` 低频段 | 零时延附近或快于最快速度线处有能量 | 台距与波长相当（近场）、体波、斜向源 | 不用改：`lant disp` 剔除短于 `disp.min_wavelengths` 个波长的路径；不要为此放宽 `data.velocity_range_kms` |
| `ccf_sections.png` 高频段 | 同相轴只到几公里，更远处是噪声 | 衰减、散射 | 不用改：`lant disp` 按信噪比剔除；不要降低 `disp.snr_min` |
| `noise_direction.png` | 最低频段没有子图 | 没有足够长的台对使信号窗避开零时延（日志写明该频段） | 正常 |
| `ccf_time_*.png` | 最强到时比最快速度还快，且只在一侧 | 与路径成角度的噪声源，或体波 | 只说明该台对的方向性；`lant disp` 按窗口和质控处理 |
| `fj_reference.png` | 高频端没有连续的脊，F-J 最大值上下乱跳 | 该频段没有相干的基阶 | 用 `disp.fj_band_hz` 限定在脊清楚的频段，或跑完 `lant inv` 后改用模型参考（见下一行） |
| `fj_reference.png` | 基阶脊上方另有一块强能量 | 高阶模式或体波 | 拾取仍在基阶脊上就不用管；跳过去了就给 `disp.fj_points` |
| `lant disp` 日志 WARNING、`group_curves.png` | 参考相速度随频率上升；红色的参考群速度上下起伏，连续的群速度脊被拒 | F-J 拾取经平滑后再求导，误差被放大 | 先跑 `lant inv`，再设 `disp.reference: model`、`disp.reference_file: OUTPUT/4_inv/data/vs_model.csv` 重跑 `lant disp`（沿每条路径的参考，见第 3 节）；日志给出变化超过半周的相速度比例 |
| `phase_curves.png` | 一段频率上 16–84 % 范围偏离参考超过 `disp.reference_error` | 参考在许多台对定整周数处偏离太大（横向变化强，或参考有误） | 先跑 `lant inv`，再用三维模型作参考重跑一次 `lant disp`（见上一行，只用一遍），或用 `inv.band_hz` 去掉这些频率；范围贴近参考并不能说明整周数都对 |
| `rejections.png` | 低频以 `path short` 为主，高频以 `no arrival`、`snr` 为主，中高频 `cycle ambiguous` 增多 | 孔径限制最长周期，信噪比限制最高频率，参考误差限制整周数的确定 | 正常；质控保持不变 |
| `pair_*.png` | 相速度图像在某一频率有竖直断痕 | 窄带谱线 | 同上，用 `cc.notch_hz` |
| `paths.png`、`lant inv` 日志 note | 某个周期只有几十条路径、集中在少数台站，最终残差均方根比起始还大 | 该周期只有少数最长的台对达到波长要求 | 用 `inv.band_hz` 去掉该周期，或保留但解释时不依赖它 |

## 出错时

每一步出错时会停下，并说明缺什么或哪里不一致、该改什么。完整经过在该步的 `log.txt` 里。数据问题（读不了的文件、对不上的台站）都会列出来，不会悄悄跳过。
