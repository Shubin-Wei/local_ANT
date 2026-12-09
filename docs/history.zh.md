# 版本记录

中文 | [English](history.md)

更早的版本：见 git 标签（`v1.5.0`、`v2.0.0`–`v2.0.2`）及其文档。

## 3.3.1（2026-12-09）

维护版本：测量值和模型与 3.3.0 相同。

- 修正：两个示例的 `1_setup.png` 标题互相重叠，`5_inversion.png` 的图例压在曲线上、色标标签与纵轴标签挤在一起（用同一套结果重画）；`ccf_sections.png` 和 `noise_direction.png` 的子频段编号只到 (h)。
- 修正：`examples/*/run.sh` 不给工作目录时打印用法，不再报 `mkdir` 错误；源码包含示例的 `run.sh`、`scripts/maps_3d.npz` 和图。
- 文档：结果路径补上 `data/`（`1_clean/data/days`、`1_clean/data/record_index.csv`、`3_disp/data/dispersion.csv`，`2_cc/params.yaml` 中的说明也是）；注明 `disp.branch` 的对比试验用的是 `disp.snr_min` 5；面阵示例的台站是间距 0.55 km、随机移动过的网格。
- 代码检查覆盖整个仓库（`ruff check .`、`ruff format --check .`），包括示例脚本。

## 3.3.0（2026-12-09）

- `disp.snr_min` 由 5 改为 10（Bensen et al. 2007；Lin et al. 2008）：合成数据检验中，取 5 时被接受的相速度约有 7 % 差半个周期以上，取 10 时不到 1 %；被接受的台对会变少。
- 文档：三维模型作参考只再用一次 `lant disp`，不反复迭代（读入时日志有 NOTE 提醒）；整周数的前提、如何从 `phase_curves.png` 看出它在哪些频率不成立，以及这种检查只能发现一部分（方法、教程）。
- 图：所有子频段的互相关并排画成一张 `ccf_sections.png`（蓝白红图像，按 98 % 分位截断，分图标 (a)、(b)……），取代每个频段一张、带波形的 `ccf_<频段>Hz.png`；`ccf_time_*.png` 用同样的配色，并画随机噪声的 √n 增长线；`noise_direction.png` 改为每 10° 扇区中位数的玫瑰图，不再画散点；`rejections.png` 改为堆叠比例，被拒的值按第一个原因归类；`fj_reference.png` 图例移到左下；测线的 `paths.png` 改画按周期排列的路径和沿测线的导数权重和。
- 示例：`examples/areal` 和 `examples/line`，各一条命令从合成数据跑到五张图（第一部分：层状模型上的噪声记录，`clean → cc → disp`；第二部分：穿过带构造模型的互相关，`disp → inv → checker`）；去掉 `examples/synthetic` 的 Notebook。
- 方法：第 9 节，五套合成数据上的准确度（前提内、高阶不弱于基阶处、参考偏差超过 `disp.reference_error` 处），局限一节写入这些数字。

## 3.2.0（2026-12-08）

**每步文件夹只露图和参数**：`figures/`、`params.yaml`、`log.txt` 在步骤文件夹顶层，其余结果都在 `data/` 里（例如 `3_disp/data/dispersion.csv`、`4_inv/data/vs_model.csv`）；关键数字写在 `log.txt` 末尾，不再有 `summary.txt`。3.1 的工程目录要把结果移进 `data/` 才能接着用。

- `lant init` 建议起止日期：台站·天数最多的那段连续日期（布设期间），时钟错误和布台、收台期间零星的记录不用；子叠加长度在台对中位同时记录时间够 3 天时取 24 小时（Bensen et al. 2007 的逐日互相关），不再为了不丢任何一个台对取到 1 小时；去掉与采样率建议矛盾的“短台对可达频率”提示。
- `lant clean` 一天较长时至少每分钟报告一次已读的台站·天数。
- 去掉没有成熟依据的规则：群速度脊的动态规划追踪（恢复为窗内包络极大）、空间一致性剔除、`disp.max_wavelengths`、`disp.slope_range`、`disp.outlier_mad`、`cc.notch_hz: auto`、水平 Laplacian 的波长标度；信噪比噪声窗恢复为信号窗后两个周期到时延窗末尾；`disp.reference_error` 恢复为 0.1。保留群速度至少 3 个波长（`disp.group_min_wavelengths`，Bensen et al. 2007）和手动陷波 `cc.notch_hz: [[f, 半宽], ...]`（`lant cc` 在日志中列出它找到的谱线）。
- 不再画数据可用性图（`availability.csv` 仍在 `1_clean/data`）；台站图改为灰色晕渲地形、红色台站，地形放大时先平滑再重采样，不再有方块；频散曲线图画全部曲线（重叠越多越深）、中位数、16–84 % 和参考，下方加每个频率的台对数；深度切片和棋盘图画反演的每个深度节点（最多 12 个）。
- `lant cc` 改用台站日的稳健标准差 1.4826 MAD（Rousseeuw & Croux 1993；Leys et al. 2013）代替标准差：峰值超过它的 `cc.max_over_std` 倍的段不用。原来有爆破的一天标准差被抬高，会放过比噪声大许多倍的段。日志按台站给出无缺数的段中没用上的比例。
- `2_cc/figures/noise_direction.png`：每个台对每一支的信噪比画在其能量传播去的地理方位角上，并画每 10° 扇区的中位数，每个子频段一幅极坐标图（Stehly et al. 2006；Yang & Ritzwoller 2008）；与台站顺序无关。没有足够长台对的频段在日志中写明。
- `disp.branch`：`symmetric`（默认，对称分量）或 `stronger`（每个台对用信噪比较高的一支，在叠加上选定，刀切子叠加沿用；`measurements.h5` 记为 `side`）。`stronger` 消除不了噪声与路径成 θ 角入射造成的 1/cos θ 偏快；80 % 噪声源集中在一个扇区的合成检验中对称分量误差更小（参数 `disp.branch`），所以默认仍为 `symmetric`，`stronger` 只作为噪声极端来自一侧时的备选。
- F-J 谱取 max(I, 0)，即正的主瓣（Wang et al. 2019；CC-FJpy），不再取 |I|：|I| 会把 J₀ 的负旁瓣翻成假脊。`fj.h5` 带 `fj_format = 2`，旧版本的文件会重新计算。
- 修正：3 × 10^k Hz 被漏出反演周期（周期按六位小数写出，与网格之差超过容差 10⁻⁶；改为 10⁻⁴）；切片、剖面和棋盘图没有画出反演的最深一个深度节点。
- 教程：加入真实数据的图出现异常时的原因和处理对照表。`examples/example.yaml` 加 `disp.branch`，路径改为 `4_inv/data/`。合成数据示例没有为本版上述改动（剔段、F-J 谱、`disp.branch`）重跑。
- 教程：F-J 参考覆盖测量频段时只跑一遍；参考也决定群到时的搜索窗，换参考会使接受的值偏向参考，反复用上一遍的模型作参考会放大这种偏向。

## 3.1.0（2026-11-27）

**新增 `lant clean` 一步**，在 `lant cc` 之前：每个台站的每个 UTC 日清洗后（保留缺数、去中位数、给了响应时去响应、低通降采样）写到 `1_clean/days/YYYY-MM-DD.h5`，并写出 `availability.csv` 和 `figures/availability.png`（每台每天的数据小时数）。`lant cc` 读这些天的数据；改设置、台站或天数后重跑 `lant cc` 不必再读原始记录。

**群速度**：`lant disp` 测每个台对的 Rayleigh 波群速度（瞬时频率处的包络极大），有各自的刀切误差和质量控制；`dispersion.csv` 有 `c_kms`、`sigma_kms`、`u_kms`、`u_sigma_kms` 四列。`lant inv` 可反演相速度走时、群速度走时或两者（`inv.data`，默认 `phase`）。

**合成数据示例**（`examples/synthetic`）：两个一维模型上的噪声记录（实测与理论频散对比），以及含盆地、断裂带和隐伏体的三维模型中的走时（真实与恢复模型对比），另有尖峰检验和棋盘检验。

- `cc.fs_hz` 改为 `clean.fs_hz`；`record_index.csv`、`stations_used.csv` 和台站图在 `1_clean`。
- 结果文件夹：`1_clean`、`2_cc`、`3_disp`、`4_inv`、`5_checker_*`。
- 建议的采样率和频带上限（`lant init`）：`clean.fs_hz` 取每个原始采样率都能整数倍抽取到的最高整数采样率，`cc.fmax_hz` = 0.4 × `clean.fs_hz`（奈奎斯特采样定理）。3.0.0 的规则（台对距离的平均间隔）在台对很多时会给出几百赫兹。
- `lant cc` 对清洗后的数据使用 `data.exclude_stations` 和 `data.start_date` / `end_date`；清洗时的采样率不同，或去响应的预滤波窄于互相关频带时，会停下并说明。
- 图按期刊图的样式重画：互相关按子频段出图，时延轴随台阵定（`ccf_<频段>Hz.png`）；每个台对画叠加、子叠加和信噪比随叠加的变化（`ccf_time_*.png`）；频散曲线画中位数和标准差（`phase_curves.png`、`group_curves.png`）；相速度和群速度的剔除统计合为一张 `rejections.png`；示例台对画互相关、相速度和群速度图像；射线、切片、剖面（`sections.png`，取代 `profiles.png`）和棋盘用 GMT 画。`lant inv` 的 `average_curve.csv`、`start_fit.csv`、`residuals.csv` 增加 `velocity` 列（phase 或 group）。
- `examples/example.yaml`：`lant init` 写出的一份完整配置。
- F-J 拾取得到的参考曲线：改为对周期做 rloess 平滑（窗宽 0.3），与 GSpecDisp 求平均曲线的做法相同（Sadeghisorkhani et al. 2018）；原来在整个频段用一条 ln f 的三次曲线，在拾取正确的频段也会偏 10–20 %。
- `disp.fj_points`：基阶脊上的引导点；给了就沿通过这些点的脊求参考曲线，做法同 EGFAnalysisTimeFreq 对点击点的拾取（Yao et al. 2006）。用于高阶模式在一段频率上是最强脊的情况。
- 反演中柱子的频散：DSurfTomo 的步长在某个周期找不到根时，改用小 10 倍、100 倍的步长重算（速度随深度陡增时求根会跨过基阶，反演因此停下）。
- `examples/example.yaml`（原 `example.yaml`）。
- `lant disp` 在 F-J 参考相速度随频率上升超过 F-J 图一个速度步长的频段给出警告（这时它的群速度高于相速度，而群到时是在参考群速度附近找的）：F-J 脊变模糊时，平滑跟着散乱的拾取值走。模型参考的 `disp.reference_file` 可以直接用 lant inv 的 `start_model.csv`（第二次 `lant disp` 用第一次的一维模型作参考，Bensen et al. 2007）。
- `disp.reference: model` 也接受 lant inv 的 `vs_model.csv`：每个台对有自己的参考，即三维模型沿其路径平均的相速度（Levshin & Ritzwoller 2001）。在有横向变化的合成台阵（示例 C 部分）上，它保留了更多与平均值相差大的台对。
- 相位匹配滤波和整周数递推改用瞬时频率处的群到时（与 AFTAN 相同），不再用滤波器中心频率上的包络极大；后者在频散陡变处最多偏一个周期，一部分台对因此在那里滑了一周。
- `lant disp` 把它的相速度与它要替换的 `dispersion.csv` 比较：多少变了半周以上，多少是新增或不再被接受的（日志和 `summary.txt`）。用三维参考时，反复迭代到变化的很少为止。
- 取整齐的数：水平网格（波长中位数 / 3）向下取到 1、1.5、2、3、4、5、7.5 × 10^k；深度节点取整齐的深度（第一步 1、2 或 5 × 10^k km，之后为 1、1.5、2、3、4、5、7.5 × 10^k km：0.1、0.15、0.2、0.3、0.4、0.5、0.75 …）；建议的 `cc.fmin_hz` 向下取到同一组数。
- 互相关分频图（`ccf_<频段>Hz.png`）：子频段边界取周期的 1-2-5 序列，0.5 s 以下的周期合成一段（0.1–20 Hz 分为 0.1–0.2、0.2–0.5、0.5–1、1–2、2–20 Hz），标注频率和周期；图像和波形按台间距（取到 1-2-5，最多 250 组）分组平均，有台对的组都画，上下两图等高；每个频段的时窗取其最低频率的 20 个周期和最长台对最慢到时中较短者，台距画到最慢速度在这段时间内走到的距离（原来子频段按对数频率等分、每段最多 4 倍宽，图像 100–250 组，波形只有 30–50 道、每道至少 3–10 个台对：测线上道数太少，看不出时距规律）。`python -m lant.plotting.cc_figures -c CONFIG` 可从已有的 `2_cc` 重画这些图。
- 测线台阵（`data.array: line`）：`lant inv` 只画沿测线的剖面，不画深度切片；`lant checker` 画沿测线的输入和恢复棋盘。
- 台对图（`3_disp/figures/pair_*.png`）：左边群速度图像、右边相速度图像，两者用同一套能量配色，与 EGFAnalysisTimeFreq 的显示方式相同。
- `lant inv`：台对数不够平均曲线要求（max(5, min(50, 台对数/4))）的周期也不进三维反演；`summary.txt` 记每次迭代的中位用时和 LSMR 迭代次数。
- 某列模型中有 Vs 随深度减小时，频散求根的步长从 0.005 km/s 改为 0.0005 km/s。原步长下可能跳到高阶模式或找不到根（三维反演因此停下）。
- 台对的数据全部来自一个子叠加时，`lant disp` 不再出错停下。
- 瞬时频率改由两个单样点相位差求（原来用跨两个样点的一个差，超过采样率四分之一时会折叠）。
- `disp.fj_max_distance_km`：只用这个距离以内的台对算 F-J 谱（CC-FJpy 对给它的台对积分）。
- 测量频率改为 1-2-5 网格：在 1–2、2–5、5–10 × 10^k Hz 各段内以该段下端的十分之一为步长（1.0、1.1、… 1.9、2.0、2.2、… 4.8、5.0、5.5、… 9.5、10 Hz；相邻相差 4–10 %，接近 AFTAN 和 EGFAnalysisTimeFreq 对数等间隔网格的相对间距，取整齐的数）；`lant inv` 每隔五个取一个（1、1.5、2、3、4、5、7.5 × 10^k Hz）。取代 `disp.per_octave` 和 `inv.per_octave`。
- 高斯滤波器宽度按台距取值，与 EGFAnalysisTimeFreq 相同（α：0 km 为 5，100 km 为 8，250 km 为 12，500 km 为 20）；取代 `disp.alpha`（所有台对都是 5），密集台阵的路径上不变。
- 地图、剖面、棋盘和射线图改由 PyGMT 绘制（取代拼接 GMT 命令的 shell 脚本；环境安装 PyGMT ≥ 0.19、GMT ≥ 6.4），字体与其他图一样用 Times；比例尺取图宽的约五分之一，任何尺度都合适；剖面按固定点数采样（任何长度）；端点字母放在台站符号上方；测线台阵不再需要凸包。
- 修正：`lant clean` 按记录起始时间查响应（白天才布设的台站第一天会出错）；`lant disp` 读上次的 `dispersion.csv` 时台站名按文本读（`001` 这类节点名）；窄带滤波的尾部余弦窗最多占分支的一半（`maxlag` 小于 1 s 时出错）；`lant cc` 估算每天内存时计入台对累加数组，并只保留一份；`lant disp` 的子进程只打开一次逐日文件。删除用不到的 DSurfTomo 移植代码（单精度 LSMR、四分位剔除、平滑行，以及一直为零的 Vp、密度核）。
- 终端与日志：原来没有输出的阶段（读记录头、F-J 谱、三维参考、每轮反演的各阶段）显示进度；标准错误输出，以及出错停止时的完整报错堆栈都写进该步的 `log.txt`，终端提示其位置；子叠加不足 3 个时 `lant cc` 当即提示。`lant init` 打印清洗后数据的磁盘量。`4_inv/params.yaml` 列出反演的固定常数及依据。`lant inv` 和 `lant checker` 的设置在入口检查；台站在一条直线上却设 `data.array: areal`、F-J 距离上限使台对少于两个时，给出原因和改法。地图和棋盘去掉 `data.exclude_stations` 的台站。子进程通过 `threadpoolctl`（新依赖）限制 BLAS 线程数。
- 仪器在观测期间搬过（滚动布设）：台站表可加 `start`、`end` 两列（UTC），每个位置一行，相当于 StationXML 台站的 epoch（StationXML 的 epoch 也照此读）；只用每行时间内的记录，同一代码多行时按时间先后命名为 `NET.STA@1`、`NET.STA@2`……，所有测线和同时记录的跨线台对可以在一个工程里处理。日志给出时间外的记录小时数。
- `lant init` 按每个台对两台同时记录的小时数建议 `cc.substack_hours`（让每个同时记录满 3 小时的台对都有 3 个子叠加的最长长度），不再按第一条到最后一条记录的时间跨度：一个时间错的文件（1970-01-01）会把跨度拉到几十年，台对重叠不到一天的测线也会得到 24 h。它还列出每种长度丢的台对数和 `2_cc/days` 的大小，以及有记录的日期和台站数。
- `inv.band_hz`：只反演这个频段的测量值（例如去掉台对很少的频率）。
- `lant disp` 保留一份 `disp.reference_file` 的副本（`3_disp/reference_input_<名字>`），三维参考可以直接指向 `4_inv/vs_model.csv`，反复迭代不必复制。
- 修正：手工拼成、台站不按字母顺序的清洗日文件，`lant cc` 会无提示地丢掉顺序反了的台对；现在读入时排序。曲线有两段等长、都没有 SNR 时 `lant disp` 报 “Mean of empty slice”。每步每次运行在 `log.txt` 里以分隔线开始，并写日期。
- 实用性与输出精简：`record_index.csv` 统一存绝对路径（修复 `lant init` 后跑 `lant clean` 缓存 0 命中的问题）并缓存非地震文件；时间窗外记录与跳过文件改为一行汇总；`lant disp` 在数据与参数未变时复用 `3_disp/fj.h5`；推导的 `cc.maxlag_s`、`cc.segment_s`、`disp.fmin_hz` / `fmax_hz`、`inv.vs_min_kms` / `vs_max_kms`、色标端点与 `paths.png` 周期取整齐数；新增 `plots.sections` 开关控制面阵是否画自动剖面；`plots.relief: auto` 支持环境变量 `LANT_RELIEF`；命令行支持 `--cores`；`dsurftomo/` 不再输出各轮 `iterNNN` 模型副本。

## 3.0.0（2026-11-27）

**怎样运行**：各步依次运行，每步检查后再做下一步：`lant cc`、`lant disp`、`lant inv`，另有分辨率检验 `lant checker`。`lant init` 写出带建议值和规则的配置。每一步写 `params.yaml`（所用设置和推出的值及规则）、`log.txt`、`summary.txt` 和图。不读 2.x 的工程目录。

**方法不变的部分**：读记录与降采样、去响应、分段振幅剔除与互相干、线性叠加；F-J 谱（Wang et al. 2019）；FTAN 群到时、相位匹配滤波、π/4 相位、用群延迟递推整周数；三维反演（DSurfTomo 的正演、射线和深度核，配 lant 的正则化、剔除和求解）。

**改动**

- 恢复向起始模型的阻尼（`inv.damping`，默认 0.1），平滑权重 0.5，两者都按参数个数取均值。
- 参考曲线：来自 F-J 谱（`disp.fj_band_hz` 内每个频率取最大值，三次拟合，不外推）、来自一维模型（`disp.reference: model`，新增）或来自曲线文件。
- 整周数：在路径不超过 1/(2 × `disp.reference_error`) 个波长的最低可用频率处确定（理论：分支间距的一半），代替经验的 1–3.5 个波长锚定频段。
- 刀切：每个子叠加（`cc.substack_hours`，默认每天一个）为一组。
- 质控精简为信噪比、波长、刀切、每个台对一段；去掉了群速度拾取偏离、旁瓣、群速度/相速度一致性和第一道信噪比门限。
- 建议的频带上限按 Wang et al.（2019 式 14）的 F-J 假频条件。
- 直接读原始记录，不再写清洗归档；处理日为 UTC 日。
- 地图用 GMT（通过 PyGMT；能取到时加 GMT 远程地形），其他图用 matplotlib。
- 叠加结果可写成 SAC（`lant export-sac`）。

**删除**：1 秒采集器脉冲的检测与扣除；叠加后的台站诊断（改为子叠加图）；测线专用的 F-J 脊线跟踪和分区 F-J；按序列号和时间分配记录、模糊台站名匹配；工程目录里的确认关卡、清单、溯源文件和步骤报告；起始模型和正则化对照（改设置重跑即可）；合成算例。
