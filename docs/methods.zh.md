# 方法：原理、公式与依据

中文 | [English](methods.md)

本文逐步说明每一步计算什么、为什么这样算、依据是什么。配置里每个数的默认值和依据见 [parameters.zh.md](parameters.zh.md)；怎样运行见 [tutorial.zh.md](tutorial.zh.md)。

凡是约定取值而不是理论推出的，文中都标为“约定”。

## 1. 为什么噪声互相关能得到面波

噪声场为扩散场时（噪声源均匀分布在台站周围，或散射足够强），两台 A、B 记录的互相关对时间的导数正比于两台之间的格林函数及其时间反转（Snieder 2004；Wapenaar 2004；Wapenaar et al. 2010）：

  dC_AB(τ)/dτ ∝ −G(x_B, x_A, τ) + G(x_B, x_A, −τ)。

位于两台连线延长线上的源（稳相区）在叠加中同相相加，其他方向的源相互抵消。地表的源主要激发面波；面波沿地表扩散（振幅 ∝ 1/√r），在垂直分量的互相关中占主导，即 lant 测量的基阶 Rayleigh 波。

横向均匀介质中相速度为 c(ω) 时，相距 r 的两台的互相关谱为（Aki 1957；Tsai & Moschetti 2010）

  C(r, ω) ∝ J₀(ω r / c(ω))。

lant 两处用到这一关系：台阵 F-J 谱（第 4 节）和两台法相位（第 5 节，远场形式 J₀(x) ≈ √(2/πx) cos(x − π/4)）。

**适用条件**：噪声源分布不均匀会使走时有偏差（Tsai 2009），lant 不做改正，结果在噪声接近各向同性时成立。台阵噪声的方向性看 `2_cc/figures/noise_direction.png`（第 3 节）。软层覆盖硬岩时高阶模式可能强于基阶，必须检查参考曲线（第 4 节）。

## 2. 数据清洗（`lant clean`）

- **索引**：`data.raw_dir` 下每个文件用 ObsPy 读一次头段，`1_clean/data/record_index.csv` 列出全部记录。
- **台站对应**：记录头的台网、台站代码与台站表一致（台站表没有台网列时只比台站代码）才归到该台站。不猜名字，对不上的列在日志里。
- **分量**：`data.channel`（默认 `*Z`），即垂直分量。传感器朝下时逐个文件乘以 −1：`data.response` 给了倾角时以倾角 +90 为准，否则看 SAC 头段 `cmpinc` 是否为 180。
- **按天**：每台每个 UTC 日放到精确的采样网格上（记录偏离网格超过 5 % 个采样点时才用 Lanczos 重采样，在合并文件之前逐个文件做）；缺数保持为缺数，不插值、不补零；每个无缺数段各去自己的中位数（记录器的偏置可能在缺数前后变化）。
- **去仪器响应**（只在给了 `data.response` 时）：用 ObsPy 去响应到速度，预滤波在互相关频带 `cc.fmin_hz`–`cc.fmax_hz` 内平坦（Bensen et al. 2007 第 2.1 节），逐段进行：连续记录在响应文件中该通道 epoch 的起止处切开，每段用自己的响应和倾角；每段两端余弦渐变（`cc.fmin_hz` 一半的两个周期）内的样点不算有效。不给响应文件时按原样使用，这只在全部台站为同一型号时成立：互相干（下一节）消去振幅响应，同型号仪器的相位响应在台对之间相消。
- **降采样**到 `clean.fs_hz`：零相位 8 阶 Butterworth 低通（截止于新奈奎斯特频率的 0.8 倍），再整数倍抽取。降采样后的样点只有在其前后 max(1 s, 50 个样点)（去响应时至少为上述渐变长度）内原始数据都完整时才算有效。
- **合并文件**：NaN 或无穷大的样点在合并同一台站的记录之前就当作缺数，同一时段另有文件时由它补上；重叠文件的有限值不一致时为缺数。
- **输出**：每天一个 HDF5 文件 `1_clean/data/days/YYYY-MM-DD.h5`，数组为台站 × 样点，没有有效样点处为 NaN；每台每天的有效小时数写在 `availability.csv`。这一步不按振幅去掉数据：一段记录用不用与段长有关，所以在 `lant cc` 里决定（第 3 节）。

## 3. 互相关与叠加（`lant cc`）

1. **分段**：段长 `cc.segment_s`，重叠 `cc.overlap`（Welch 平均，Seats et al. 2012）。每个无缺数的段先去最小二乘线性趋势。按台站日取去趋势后非零残差段的均方根（RMS）中位数，估计背景噪声标准差。这样可抵抗慢漂移、段间偏置变化以及只占少数段的突发干扰。含缺数的段、去趋势后残差全零的段、残差最大绝对振幅超过背景尺度 `cc.max_over_std` 倍的段不用（峰值筛选参照 NoisePy，Jiang & Denolle 2020）。默认阈值为该尺度的 20 倍：NoisePy 默认的 10 倍针对的是整段记录的普通标准差，会被突发干扰抬高，而 RMS 中位数停留在背景噪声的水平。取 0 可关闭峰值筛选。保留段的残差加 5 % 余弦窗。日志按台站给出无缺数的段中没用上的比例（中位数、最大值、超过 50 % 的台站）。
2. **谱白化**：两台频谱先白化（Bensen et al. 2007），再算 C_ij(f) = W_i*(f) W_j(f)：

   W(f) = F(f) / max(|F(f)|, A(f))，

   A 为 |F| 在居中窗口内的滑动平均，宽度取 10 个 FFT 频点后上调为奇数 11（频带较窄时取不超过保留频点数的最大奇数）。频率分辨率随段长 T（秒）变化，平滑宽度约 11/T Hz。NoisePy 以频点数指定频域滑动平均（Jiang & Denolle 2020），Seats et al.（2012）也检验了以频点计的平滑宽度。|F| 高于滑动平均的频点就是互相干 F / |F|（Xu et al. 2021 比较高频密集台阵的各种归一化后推荐）。比邻近频点弱的频点改除以滑动平均，即 Bensen et al.（2007）的平滑谱白化，降低这些频点随机相位的权重。窄谱线高于滑动平均，权重至多为 1。宽谱洞内滑动平均本身也可能很小，使谱泄漏或舍入噪声获得较高的相对权重。保留 `cc.fmin_hz`–`cc.fmax_hz`，两端各四分之一倍频程余弦过渡。
3. **子叠加**：每 `cc.substack_hours` 小时的段在频域平均，变回时延 −`maxlag`…+`maxlag`。正时延表示能量从台对的第 1 台传到第 2 台（台名排序）。FFT 算的互相关是循环相关，所以换算成采样点并取整后，段长 N 必须满足 N ≥ 2L + 1，L 为最大时延的采样点数。否则正负时延会共用采样点。
4. **叠加**（`cc.stack_method`）：每个台对只统计两台同时通过筛选的段。`linear`：各子叠加按共同有效段数加权，等价于对这些段直接求平均（线性叠加，Bensen et al. 2007）。`robust`（默认）：同样的加权平均，但每个子叠加的段数再乘一个 Huber 权重（Huber 1981），从逐时延中位数出发迭代 5 次；对子叠加做稳健叠加参照 Pavlis & Vernon（2010），Yang et al.（2023）对噪声互相关比较过这类叠加。子叠加的偏离量为 √段数 × 它与叠加结果的 L2 距离；偏离量超过该台对全部偏离量的中位数 + 2 × max(1.4826 MAD, 0.25 × 中位数) 时，权重为 (阈值 / 偏离量)²。每个子叠加只乘一个数，波形不变；平稳噪声下与线性叠加相同，被路过的强源主导的那一天或那一小时则权重降低。权重（段数 × Huber 权重）存在 `stack.h5`，`lant disp` 的刀切按这个权重去掉每个子叠加。共同有效段数为零的台对保留零值，`count` 为 0。

**噪声方向**（`2_cc/figures/noise_direction.png`；Stehly et al. 2006；Yang & Ritzwoller 2008）：每个子频段一幅图，把每个台对每一支的信噪比（最快与最慢速度到时之间的最大绝对振幅除以该窗之后的均方根，窗口同第 5 节）画在能量传播去的地理方位角上：正时延在第 1 台到第 2 台的方位角，负时延在该方位角 + 180°，与台站顺序无关；玫瑰图为每 10° 扇区的中位数。噪声来自相反方向。只用长度至少为最快速度下 `disp.min_wavelengths` 个波长（信号窗避开零时延）、且信号窗在时延窗以内的台对；没有这种台对的频段不画，日志中写明。

不用 tf-PWS（Schimmel et al. 2011）：相位加权按数据改变波形，而这里要测的正是相位。

## 4. 参考曲线（`lant disp` 前半）

参考曲线有三个用途：限定群到时的搜索范围；确定相位的 2π 模糊（整周数）；它有定义的频率就是测量的频率。它的数值不是测量结果里的一项，但参考群速度错了，搜索窗口就会偏离到时，测量结果随之改变（参考曲线随频率上升时 lant 会警告，这是常见的征兆）。来源有三种，都是文献常用的（`disp.reference`）：

| 来源 | 内容 | 文献用法 |
|---|---|---|
| `fj` | 本台阵的 F-J 谱 | 密集台阵研究（Wang et al. 2019；Li et al. 2021） |
| `model` | 一维 Vs 模型（`depth_km Vs_km/s`）的理论相速度；或 lant inv 的三维模型（`vs_model.csv`）沿每个台对直线路径按慢度平均，每个台对一条参考 | Bensen et al.（2007）、Lin et al.（2008）用模型预测值；Levshin & Ritzwoller（2001）用三维模型沿路径的预测 |
| `file` | 一条曲线 `frequency_Hz c_km/s`，例如在 F-J 图上人工拾取 | EGFAnalysisTimeFreq 自动模式（Yao et al. 2006）要求的参考文件 |

**F-J 谱**（`disp.fj_method`：默认 `mfj`，传统 `fj`；Wang, Wu & Chen 2019；Xi et al. 2021）：

  I(ω, c) = ∫ C(r, ω) J₀(ωr/c) r dr  （`fj`），  或  Re[∫ conj(C₊(r, ω)) H₀⁽¹⁾(ωr/c) r dr]  （`mfj`），

c 等于某个模式的相速度时最大。默认采用改进 F-J 法（`mfj`，Xi et al. 2021；`CC-FJpy`），对因果对称互相关计算余弦 + i 正弦谱并用第一类零阶汉克尔函数 H₀⁽¹⁾ = J₀ + i Y₀ 积分，抑制反向波交错产生的假脊。两种模式均取 max(I, 0)，即正的主瓣，与 Wang et al.（2019）和 CC-FJpy 显示谱的方式相同：J₀ 有负旁瓣，取 |I| 会把负旁瓣翻成真脊旁边的假脊。积分用按台距排序的梯形公式（双精度），台距相同的台对先取平均（梯形公式要求台距互不相同，规则台阵有许多相同的台距）。所用台对为 `disp.fj_max_distance_km` 以内的台对（默认 `null`：全部）：CC-FJpy 对给它的台对积分，F-J 研究自己选台对的距离范围。面波能看到多远，从 `lant cc` 的互相关图上读。k ≤ π/Δr 时谱没有空间假频，Δr 为台对距离的采样间隔（Wang et al. 2019 式 14）。不规则面阵的台对距离密集地布满整个范围；台站间距为 Δx 的测线，台对距离都是 Δx 的整数倍，频谱在 f = c/(2Δx) 以上有空间假频，`lant disp` 会提示从哪个频率起（把 `disp.fj_band_hz` 限制在它以下）。

**自动拾取。** 在 `disp.fj_band_hz` 内，逐频率找出 `data.velocity_range_kms` 内部的正局部峰。每个候选峰的振幅 A 除以该频率最高候选峰的振幅。借鉴 [pysismo 的曲线评分](https://github.com/bgoutorbe/seismic-noise-tomography/blob/master/pysismo/pscrosscorr.py#L2824)，用动态规划选择使 ΣA − w Σ(Δc)² 最大的路径。Δc 是相邻频率的速度差（km/s），w 为 `disp.fj_smoothness`，默认 10。速度跳变 0.1 km/s 会扣 0.1 分。某频率无候选峰时，拾取值留空，下一段重新选脊。设为 0 可恢复逐频率取最大值的方式，此时速度范围边界上的最大值会被丢弃。

**引导点与参考曲线。** 设置 `disp.fj_points` 后，每个点先在对数频率轴上找到最近的有峰频率，再固定速度最接近的正内峰。动态规划同时使用所有引导点，沿峰选取使归一化峰高的平方根之和减去对数频率与对数速度间斜率平方积分的 10 倍后得分最高的路径。这让路径可以沿引导点之间较弱的脊前进。无峰的频率行没有拾取值。拾取值均经抛物线亚网格精化，再按周期做稳健局部线性回归（rlowess，窗宽 0.3，至少 7 个邻点，Cleveland 1979）。参考曲线在拾取点之间按 ln f 插值，首尾不外推。连续的强高阶模式或空间假频仍会误导自动拾取。请在 `3_disp/figures/fj_reference.png` 核对基阶脊，必要时指定引导点或限制频段。

参考群速度：U = c / (1 − d ln c / d ln f)（Bensen et al. 2007 式 7）。

**三维模型作参考：只用一遍。** 参考决定群到时的搜索窗和整周数，接受的值偏向参考。第一遍反演的模型最多再作一次 `lant disp` 的参考。每得到一个新模型就再跑一遍 `lant inv` 和 `lant disp`，会把测量值拉向模型：残差下降，数据却没有变好。lant 读入三维模型作参考时在日志里提醒这一点。

## 5. 两台法相速度和群速度（`lant disp` 后半）

对每个台对、每个测量频率 f（1-2-5 网格：在 1–2、2–5、5–10 × 10^k Hz 各段内以该段下端的十分之一为步长，即 1.0、1.1、… 1.9、2.0、2.2、… 4.8、5.0、5.5、… 9.5、10 Hz；相邻频率相差 4–10 %，接近 AFTAN 和 EGFAnalysisTimeFreq 对数等间隔网格的相对间距，取整齐的数）：

1. **单边信号**（`disp.branch`）：默认为对称分量，即正时延与反转后的负时延的平均（Bensen et al. 2007）。取 `stronger` 时，每个台对用信噪比较高的一支（正时延或负时延），在叠加上选一次，刀切子叠加沿用同一支（第 7 步），用于噪声主要来自一侧的情况（Bensen et al. 2007；Yang & Ritzwoller 2008）；`measurements.h5` 记下每个台对用的一支（`side`：0、1、−1）。较强的一支提高信噪比和保留的台对数，但消除不了噪声与路径成 θ 角入射造成的偏差，即视速度偏快 1/cos θ。合成检验（合成数据示例的 100 台面阵、24 h，80 % 的噪声源集中在一个 45° 扇区，台名随机排序，`disp.snr_min` 取 5）中，即使这样对称分量也更好：c 绝对误差的中位数 / 95 分位 / 偏离半周及以上的比例，对称分量为 1.13 / 6.75 / 8.23 %、2981 个台对，`stronger` 为 1.38 / 8.46 / 10.14 %、2847 个台对；噪声来自各个方向时为 0.64 / 4.40 / 6.96 %（2999 个台对）对 0.70 / 5.08 / 7.20 %（2575 个台对）。
2. **窄带滤波**：高斯滤波器 G(f′) = exp[−α ((f′ − f)/f)²]（相对带宽不变，FTAN；Levshin & Ritzwoller 2001）。取 `disp.alpha_mode: distance` 时，α 按台距取值，与 EGFAnalysisTimeFreq 相同（Yao et al. 2006）：0 km 为 5，100 km 为 8，250 km 为 12，500 km 为 20，其间线性插值。默认取 `disp.alpha_mode: wavelength`，令 α = clip(max(α_dist, 5 √(max(N_λ, 3)/3)), 5, 50)，其中 N_λ = r f / c_ref，使短路径保持足够宽的滤波器以免零时延能量渗漏，同时多波长路径自动采用更窄滤波器以压制频散陡变处的 L2 群速度偏差。
3. **群到时** t_g：每个频率在 r/((1+w)U_ref) 到 r/(max(0.5, 1−2w)U_ref) 之间取包络的内部极大值（最多 6 个，取最大的），w = `disp.group_window`（慢速一侧放宽，盆地里的到时在这一侧）；再用动态规划在各频率间追踪一条连续的到时脊，像 AFTAN 和 pysismo 那样跟脊而不是逐个频率取最大值：最大化归一化包络高度之和减 10 Σ(Δln U)²、向快速跳变再减 4 Σ(Δln U)²、超出参考 ±w 的部分减 2 (|U/U_ref − 1| − w)²。最大值落在窗边上时不算到时。**信噪比**：t_g 处的包络除以 max(r/((1−w)U_ref), t_g) 后两个周期起到时延窗末尾（至少是时延窗最后 15 %）的滤波信号均方根，不含最后 1 s（滤波前在这里做了尖灭）。
   **群速度** U = r / t_g。到时归属于滤波信号在 t_g 处的瞬时频率（t_g 两侧两个单样点相位差的亚采样线性插值，与 AFTAN 的 `fmax` 算法相同，直到奈奎斯特频率都不会卷绕，并限制在滤波器通带范围内），而不是滤波器的中心频率（Levshin et al. 1972；Bensen et al. 2007）；在每一段连续有到时的频率内，把群到时从瞬时频率按 ln f 插值回这一段的测量频率，不跨越缺口；某频率自己的到时不合格（信噪比不够或没有到时）时拒掉。
   当 `disp.phase_match_isolate: true`（默认；两遍法 AFTAN，Levshin & Ritzwoller 2001）时，对每段可用频率用第一遍群到时曲线做相位匹配均衡（平顶频域窗完整覆盖该频段及滤波器半宽），在压扁的脉冲主峰附近用尺度无关的 `tgauss` 时域窗隔离基阶面波、压制高阶与尾波干扰，再在隔离后的波形上重测 U 与 c。 在 `wavelength` 模式下，隔离后改用 α = clip(max(α_dist, 5 max(N_λ, 3)/3), 5, 50)，用于第二遍群到时、相位匹配及留一法误差估计。第二遍未找到有效峰时沿用第一遍到时和瞬时频率。信噪比仍按第一遍计算。
4. **相位匹配滤波**（Herrin & Goforth 1977；FTAN）：频谱（启用 `phase_match_isolate` 时为隔离后的波形）乘以 exp(iΨ)，Ψ(ω) = ∫ t_g dω，消去到时的频散，再在 f 附近按高斯权求和得到相位 Φ(f)。直接在 t_g 读窄带信号的相位，在滤波带内群延迟随频率变化时会有偏差。这里和第 6 步的 t_g 是第 3 步的群到时曲线（瞬时频率处的），与 AFTAN 用实测群速度曲线构造滤波器相同：频散陡变处，滤波器中心频率上的包络极大最多偏一个周期，用它构造的 Ψ 会使相位偏转最多半周，足以让整周数滑到相邻一周。
5. **相位走时**：

   t_p = −(Φ − π/4) / (2πf) + N / f，  c = r / t_p，

   π/4 是 J₀ 的远场相位（Lin et al. 2008），N 为整周数，随后用精确汉克尔函数 H₀⁽²⁾(kr) 做有限距离相位改正（消除 2 个波长处约 0.08 % 的远场近似偏差，随 (kr)⁻² 衰减）。r 为 WGS84 椭球上的距离（Vincenty 1975）。
6. **整周数**：每段可用频率先截到第 3 步有群到时的频率（两端各多留一个）：再往外，相位匹配滤波的群延迟只能取常数。在该段最低频率处，取使 c 最接近参考的 N。相邻 N 的相对速度差为 λ/r，参考误差 e 小于其一半时选择唯一，即**路径不超过 1/(2e) 个波长**（`disp.reference_error`，默认 0.1，即 5 个波长）。这是对 e 的一阶近似：路径上有 n 个参考波长、真实速度比参考慢 e 时，周数偏 n e / (1 − e)，在 (1 − e)/(2e) 个波长（4.5 个）处已到半周。lant 仍取 1/(2e)：合成检验中，起点落在两个界限之间的段测得与其余的一样准，去掉它们会丢掉约束最浅层的大量高频数据。起点处路径更长的段不测（原因 `cycle_ambiguous`）；该频率的群速度超出参考 ±`disp.group_window` 的段也不测：参考偏得太远，定不了周数（群速度保留）。然后用实测群延迟把 N 递推到更高频率（AFTAN）：

   ω_k t_k = ω_(k−1) t_(k−1) + ½ (t_g,k + t_g,k−1)(ω_k − ω_(k−1))，

   在比测量网格密 4 倍的频率上递推；相位跳动超过 `disp.slip_cycles` 周时该段结束。漏掉的跳周会让曲线弯折：从 c 推出的群速度 c / (1 − d ln c / d ln f)（Bensen et al. 2007，式 7）与实测 U 相差超过 30 % 的第一个频率起，该段其余部分不要（原因 `phase_slip`；与 ftan-ambient-noise-picking 的一致性检查相同）。
   **整周数的前提**：在定 N 的频率上，参考与该台对真实速度之差不超过 `disp.reference_error`；lant 无法逐个台对检验。`3_disp/figures/phase_curves.png` 中接受值的 16–84 % 带偏离参考超过 `disp.reference_error` 的频率上，许多台对不满足这一前提：用第一遍反演的三维模型作一次参考（第 4 节），或用 `inv.band_hz` 把这些频率排除在反演之外。看图只能发现一部分。N 选错时，大的偏差会被折回参考附近，路径为 n 个波长时折到 ±1/(2n) 以内：路径 5 个波长、比参考快 25 % 的台对，测出来就是参考速度。面阵里穿过强异常的台对又只是少数，16–84 % 带几乎不动。在含一个比围岩慢 30 % 的盆地的合成检验中，按这种办法标出的频率，在横跨盆地的 61 台测线上只含前提不成立的值的约三分之一，在 100 台面阵上一个也不含。
7. **误差**：对 `lant cc` 的子叠加做逐个删除的刀切法（每次去掉一个子叠加；Efron & Stein 1981），子叠加权重相等时 σ² = (g−1)/g Σ (c_i − c̄)²，U 同样。权重不等时（各天时长不同、稳健叠加权重）用 Busing 等（1999）的不等组形式：p_i 为被删子叠加在叠加中的权重占比，h_i = 1/p_i，伪值 q_i = h_i c − (h_i − 1) c_i，其均值 c_J = Σ p_i q_i，σ² = (1/g) Σ (q_i − c_J)² / (h_i − 1)；报告的速度仍是全叠加的测量值。它只反映随时间的可重复性，不包括参考曲线、整周数和噪声方向性的误差。
8. **质量控制**（门限都在 `disp` 里），c 和 U 分别做（整周数和相位递推只涉及 c）：

| 判据 | 默认 | 依据 |
|---|---|---|
| 信噪比 ≥ `snr_min` | 10 | Bensen et al.（2007）和 Lin et al.（2008）用 10，EGFAnalysisTimeFreq 用 5。一维合成数据检验中，取 5 时被接受的相速度约有 7 % 差半个周期以上，取 10 时不到 1 %（三维检验见第 9 节） |
| 路径 ≥ `min_wavelengths`（c）/ `group_min_wavelengths`（U）个波长（c：测量前按 λ = c_ref/f 筛一次，测出后再按实测 c 筛一次；U：λ = c_ref/f） | 2 / 3 | 远场近似：Bensen et al.（2007）对群速度要求 3；Luo et al.（2015）表明相速度 1–2 个波长即可；精确 J₀ 互相关的单元测试：3 个波长以上误差在 1.5 % 以内，5 个以上在 0.4 % 以内 |
| σ ≤ `max_jackknife_rel` × c（或 × U） | 2 % | 约定取值；设为 `null` 即不用 |
| 只留一段连续、至少 `min_points` 个频点 | 6 | 每个台对一段（EGFAnalysisTimeFreq 手册，Yao 等）；长度为约定取值 |

每个被拒的值都记下原因（`measurements.h5` 中 c 的位掩码 `reason`、U 的位掩码 `reason_u`，名称见 `lant.dispersion.REASONS`）。`median_vs_reference.csv` 逐频率比较接受值的中位数与参考。整周数错一周会使 c 改变一个分支间距，在确定 N 的路径上至少是 2 × `disp.reference_error`（默认 20 %）；中位数偏离参考达到这个量级，或在相邻频率间跳动，说明整周数和参考曲线有错。不随频率变的几个百分点的偏离是本区与参考的真实差别，测量允许这样的差别。

**在精确互相关上的精度**（频散介质的 J₀ 谱，`tests/test_measurement.py`）：c 在 5 个波长以上 95 % 误差在 0.4 % 以内，3–5 个波长在 1.5 % 以内；U 的 95 % 误差在 1 % 以内，α = 5 时中位偏差约 +0.5 %（宽滤波器在频散波上的包络极大位置；α 越大偏差越小）。

## 6. 三维反演（`lant inv`）

**数据**：相速度、群速度或两者（`inv.data`：`phase`、`group`、`both`）在 1-2-5 测量网格每隔五个取一个的频率上的接受值，即 1、1.5、2、3、4、5、7.5 × 10^k Hz（每十倍频程 7 个，相邻相差 25–50 %，约为高斯滤波器的半增益半宽，α = 5 时 37 %：相邻测量频率的滤波器重叠 90 % 以上，少用一些周期信息不减，而计算时间与周期数成正比）。DSurfTomo 只按坐标区分台站：同一位置的两个台站与第三个台站组成的台对算作同一条走时，取速度的平均值；日志给出平均了多少个。所有走时等权，与 DSurfTomo 相同，`inv.data: both` 时相速度和群速度走时也等权：测量的刀切误差来自子叠加，常常只有三组，三组算出的标准差本身的相对不确定度约为一半（1/√(2(n−1))），不宜用作权重。

**起始模型**：所用的每类速度，每个周期取各台对的中位数（该周期至少要有 max(5, min(50, 台对数/4)) 个台对；不够的周期也不进三维反演）。波长（速度 × 周期）用相速度算，只用群速度时用群速度算。深度节点从 0 开始，步长 max(最短波长/4, 深度/4)，到超过最长波长一半的第一个节点为止（常用的探测深度估计，Foti et al. 2018 第 4.2.3 节），最后一个节点是固定的半空间。深度取整齐的数：第一步为最短波长的 1/4 取到 1、2 或 5 × 10^k km，五步以下每个节点比上一个深四分之一，取到 1、1.5、2、3、4、5、7.5 × 10^k km（与反演频率相同的整齐数，相邻相差 25–50 %），例如 0、0.02、0.04、0.06、0.08、0.1、0.15、0.2、0.3、0.4、0.5、0.75 km。一维模型用对 ln Vs 的阻尼、平滑高斯—牛顿反演拟合所用的平均曲线。数据项为各观测的相对速度残差平方的均值。起始值取每个平均速度 v 在深度 v T / 3 处 Vs = 1.1 v（构建初始模型常用的波长—深度近似，Foti et al. 2018；只拟合群速度时，从均匀模型出发可能落到高速盖层压在慢半空间上的解）。平滑作用于模型本身 ln Vs 的深度梯度（Shaw & Orcutt 1985；Constable et al. 1987），结果不随迭代次数漂移；罚项为伪 Huber 形式（Charbonnier et al. 1997）：梯度小时按平方、陡时按线性，速度台阶留在两个节点之间，不被摊成斜坡（在层状合成模型上，平方曲率罚项使起始模型地表慢约 13 %）。罚项转为线性的梯度取平均曲线 ln v 的跨度除以模型深度。也可以给模型文件（`inv.start_model_file`）。

**正演**：Vp 和密度由 Vs 按 Brocher（2005）换算，或 Vp = `inv.vp_vs_ratio` × Vs（密度仍按 Brocher，见局限）；相速度和群速度来自 DSurfTomo 的 surfdisp96（Herrmann 2013；Fang et al. 2015），求根步长相同时数值与原版 Fortran 相同（`lant/inversion/dsurf_disp96.py`），深度核采用解析 Rayleigh 特征函数核（`sregn96` / Rodi 1975，位于 `lant/inversion/dsurf_sregn.py`，求根失败时自动回退有限差分）。求根按 0.0005 km/s 的步长扫描（DSurfTomo 为 0.005）。低速层下方或 Vs 随深度急剧增大时，两个模式可能靠得比步长更近，扫描会跳到高阶模式，而且只是有时在后面的周期找不到根；仍有周期找不到根的列改用 0.00005 km/s 重算。由模型给参考曲线时用的也是这一套。

**三维直接反演**（Fang et al. 2015，DSurfTomo 的方法；`lant/inversion/dsurf_*.py`）：未知量是三维网格上的 Vs（水平间距 `inv.grid_km`，默认为全部实测值（所有测量频率，不只是所用周期）的波长中位数的三分之一，向下取到 1、1.5、2、3、4、5、7.5 × 10^k：面波的横向分辨率约为一个波长）。每轮迭代在当前相速度图或群速度图里用快速行进法（Rawlinson & Sambridge 2005；DSurfTomo 的 CalSurfG，来自 FMST）追踪每个周期的射线，计算深度核，求 Vs 的更新量：

  min (1/W²) ‖W((G Δm − r) / t_obs)‖² + (w²/n) (‖D_h(u + Δu)‖² + 0.5² ‖D_z(u + Δu)‖²) + (d²/n) ‖B(u + Δu)‖²

r 为走时残差，t_obs 为观测走时，G 为走时导数，W 为 Huber IRLS 权重，W² = Σ W²，n 为参数个数。相对起始模型 m₀ 的速度扰动为 u = (m − m₀) / m₀，更新为 Δu = Δm / m₀。正则化权重为 w = `inv.weight` 和 d = `inv.damping`。水平一阶差分 D_h 和阻尼对角矩阵 B 使用同一权重，即各节点深度支撑宽度与反演区间间距中位数之比的平方根，最大为 1。垂向算子 D_z 惩罚内点相对于两邻点连线的偏离，乘以间距中位数与两侧较短间距之比的平方根。反演深度区间两端使用镜像邻点计算垂向差分，平方权重为整格的一半。与 DSurfTomo 的主要差异如下。

- 平滑和阻尼作用于模型本身而不是每轮更新量（Occam 的 "jumping" 形式；Constable et al. 1987），约束的是最终模型，不随迭代累加；但结果仍随迭代次数变化，因为每轮都重新追踪射线、重新更新 Huber 权重、更新量限制在 0.5 km/s 以内、Vs 限制在上下限之间；
- 数据项和模型项均为无量纲均值，权重不随台阵尺度、数据量和节点数变化（即相对走时均方根拟合差与相邻节点相对速度差均方根之比）；仍可用 `lant lcurve`（L 曲线，Hansen 1992；拐角取曲率最大处，Hansen & O'Leary 1993）检查残差与粗糙度的折中；
- 台站位置、台站间距离（观测走时）和网格、快速行进和射线都用双精度：DSurfTomo 的 REAL 里以弧度表示的经度只能分辨约 1.5 m，均匀介质中 REAL 的走时在 20 m 节点上误差最大 0.9 %、50 m 节点上 0.5 %，双精度为 0.3 %（多花 3–12 % 的时间）；
- 每轮最小二乘问题用双精度 LSMR 解到收敛（Fong & Saunders 2011，列归一化见 Paige & Saunders 1982）；
- 群速度走时的射线和导数 −ds/U² 与走时本身一样在群速度图里计算，使 G 正是所算走时的导数；DSurfTomo 在相速度图里取射线和导数。
- 导数沿整条射线积分：DSurfTomo 的射线走到离震源两步（一个粗网格间距）以内就停，最后这一段不计；接收点离震源这么近时整行为零；一步跨过 B 样条单元边界时，把起点在旧单元里算的权重加到新单元的顶点上。台对很短的测线上，缺的这一段占路径的很大一部分。

由于前两点，`inv.weight` 和 `inv.damping` 的数值与 DSurfTomo.in 里的不可比。

**稳健加权**：相对残差偏离本周期中位数超过 `inv.outlier_mad` × 1.4826 MAD 的走时按 Huber IRLS 赋权 √(k × scale / |r − med|) 而非置 0（Rousseeuw & Croux 1993；k = 3 为"非常保守"，Leys et al. 2013），在压制离群值的同时允许真实局部异常随迭代收敛。按周期（相速度和群速度分开）分别算。

`4_inv/data/dsurftomo/` 里的工程是 DSurfTomo 的文件格式，原版程序可以直接运行（用原版自己的正则化）。

## 7. 分辨率检验（`lant checker`）

棋盘检验（Lévêque et al. 1993）：反演更新的节点上起始模型乘以 1 + a sin(πx/s) sin(πy/s)（外边界和半空间保持不变），s 至少为网格间距的 2 倍；给 `--flip-depth` 时该深度以下符号反转。用同样的台对和周期正演走时，加高斯噪声（`checker.noise` 为 auto 时按周期取实际反演剩余残差的稳健标准差，使检验与数据的噪声水平相当；Rawlinson & Spakman 2016），用与实际数据相同的设置反演。`recovery.csv` 按深度给出有数据的节点上恢复扰动对真实扰动的相关系数和回归斜率；斜率即该尺寸的异常能恢复的比例。一个尺寸的结果不能说明其他尺寸，请做多个尺寸。棋盘检验用和反演相同的正演、相同的路径算走时，所以它说明的是路径和正则化能把这么大的图样恢复到什么程度，而不是走时测得对不对：整周数错一周、测到的速度里混有高阶模式、射线近似的误差，都不会反映在棋盘里；棋盘恢复得好，真实构造可能恢复得差。线状台阵（`data.array: line`）：图案为 1 + a sin(πu/s)，u 是沿线距离，测线无论落在网格何处都看到完整幅度；图为沿线剖面。

## 8. 局限

- 假定噪声各向同性；方向性噪声使相速度有偏差（Tsai 2009），不做改正，`disp.branch: stronger` 也改正不了。
- 只测基阶 Rayleigh 波；互相关中第一高阶不弱于基阶的频率（L1）上，两台法测到的是混合相位：合成数据检验中这些频率的相速度误差中位为 2.47–4.29 %，其余为 0.34–1.30 %，但很少错半周（不超过 0.82 %）（第 9 节）。这些频率须检查参考曲线。
- 不考虑地形，距离按椭球面计算。地形陡峭时沿地表的路径比这个距离长，测得的速度按同一比例低于地下的真实速度，路径穿过陡坡时可达百分之几。
- 不设 `inv.vp_vs_ratio` 时，Vp、密度按 Brocher（2005）随 Vs 变化；真实 Vp/Vs 不同时 Vs 有系统偏差。Brocher 关系在 Vs 0.25–0.4 km/s 处给出的 Vp/Vs 为 3–6，相当于含水沉积。浅部是干的（Vp/Vs 1.7–2.1）时，同样的 Vs 下相速度比 Brocher 模型算的低，反演出的 Vs 偏低：Vs 在上部 0.5 km 内从 0.35 升到 1.4 km/s 时，Vp/Vs 取 1.8 的相速度在 1–20 Hz 比 Brocher 关系低 3–13 %。已知浅部是干的时设 `inv.vp_vs_ratio`（例如 1.8）；它用于起始模型、三维反演、棋盘测试和 `lant disp` 的模型参考，密度仍按 Brocher 关系。
- 群速度走时沿群速度图中的射线计算。理论上群走时是群慢度沿相位射线（相速度图中的射线）的积分；两张图使射线弯曲不同的地方两者有差别，只影响 `inv.data: group` 和 `both`。
- 整周数依赖于参考在定 N 处与各台对相差不超过 `disp.reference_error`；lant 不逐个台对检验，看 `phase_curves.png` 也只能发现一部分（第 5 节第 6 步）。参考偏差更大时（L4：合成数据中穿过盆地的台对），被接受的相速度有 28–62 % 错半周以上（第 9 节），lant 不会把它们拒掉。
- 刀切误差不是完整的误差。
- 群速度仍受滤波带宽影响。在频散变化陡峭的位置，宽频带会混合相邻频率的到时。收窄频带会降低时间分辨率，可能使多个波包更难分开。
- 模型只能在棋盘检验能恢复的尺寸和深度上解释。

## 9. 合成数据上的准确度

使用现行代码运行两个[示例](../examples/README.zh.md)（面阵与测线，各自包含两部分），并由 `examples/scripts/score.py` 逐值对比已知真值：

- **互相关（`lant cc`，第一部分）**：按台距分箱的经验互相关与层状模型精确漫射场格林函数对比，1–3 Hz 的波形相关系数中位数为 `r = 0.70`（四分位距 `0.65–0.75`，129 箱，面阵）与 `0.68`（`0.63–0.75`，60 箱，测线；受圆盘内部近场噪声源影响），在 4–12 Hz（`r <= 3 km`）升至 `0.98`（`0.95–0.99`，55 箱）与 `0.95`（`0.90–0.99`，29 箱）。
- **频散提取（`lant disp`）**：只统计被接受的值。误差：`|实测 / 真值 − 1|`；错半周以上：`|r / c − r / c_真| f >= 1/2`。按方法是否成立把值分成三类：
  - **前提内**：其余的值；
  - **L1**：互相关中第一高阶不弱于基阶的频率（第 8 节）；
  - **L4**：在定整周数的频率上真实相速度与参考相差超过 `disp.reference_error` 的台对，或真实群速度与参考相差超过 `disp.group_window` 的台对（第 5 节第 6 步）。

| 数据 | 前提内的 c：个数，误差中位 / 95 %，错半周以上 | 前提内的 U：个数，误差中位 / 95 % | L1：c 个数，误差中位，错半周以上 | L4：c 个数，误差中位，错半周以上 |
|---|---|---|---|---|
| 面阵，层状（示例第一部分） | 35 332，0.32 % / 1.57 %，0.00 % | 27 568，1.50 % / 5.17 % | 1 660，2.42 %，0.00 % | 0 |
| 测线，层状（示例第一部分） | 17 004，0.46 % / 1.42 %，0.00 % | 12 570，1.91 % / 6.23 % | 485，2.43 %，0.00 % | 0 |
| 面阵，带构造（示例第二部分） | 77 503，0.24 % / 2.47 %，1.25 % | 75 830，0.71 % / 4.76 % | 22 109，1.65 %，0.94 % | 1 183，1.21 %，22.32 % |
| 测线，带构造（示例第二部分） | 8 581，0.48 % / 2.95 %，0.41 % | 5 016，1.87 % / 7.26 % | 2 859，1.94 %，0.35 % | 803，0.46 %，5.35 % |

- **第二部分的反演（`lant inv`）与棋盘（`lant checker`）**（`inv.weight: 0.5`，在有数据的节点上）：面阵恢复的 Vs 扰动与真值的相关在 0–0.04 km 为 0.92–0.95，0.06 km 为 0.83，0.08–0.5 km 为 0.50–0.73；测线在 0–0.04 km 为 0.88–0.91，0.06 km 为 0.78，0.08–0.2 km 为 0.39–0.64，0.3–0.5 km 为 0.31–0.37。1 km 棋盘的恢复相关为 0.72–0.98（面阵）和 0.69–0.95（测线），振幅恢复 23–87 % 和 30–79 %。

## 参考文献


- Aki, K. (1957). Space and time spectra of stationary stochastic waves, with special reference to microtremors. *Bull. Earthq. Res. Inst.*, 35, 415–456.
- Aster, R. C., Borchers, B., & Thurber, C. H. (2013). *Parameter Estimation and Inverse Problems* (2nd ed.). Academic Press.
- Bensen, G. D., et al. (2007). Processing seismic ambient noise data to obtain reliable broad-band surface wave dispersion measurements. *GJI*, 169, 1239–1260. doi:10.1111/j.1365-246X.2007.03374.x
- Busing, F. M. T. A., Meijer, E., & van der Leeden, R. (1999). Delete-m jackknife for unequal m. *Stat. Comput.*, 9, 3–8. doi:10.1023/A:1008800423698
- Brocher, T. M. (2005). Empirical relations between elastic wavespeeds and density in the Earth's crust. *BSSA*, 95, 2081–2092. doi:10.1785/0120050077
- Charbonnier, P., Blanc-Féraud, L., Aubert, G., & Barlaud, M. (1997). Deterministic edge-preserving regularization in computed imaging. *IEEE Transactions on Image Processing*, 6, 298–311. doi:10.1109/83.551699
- Constable, S. C., Parker, R. L., & Constable, C. G. (1987). Occam's inversion. *Geophysics*, 52, 289–300. doi:10.1190/1.1442303
- Efron, B., & Stein, C. (1981). The jackknife estimate of variance. *Ann. Stat.*, 9, 586–596. doi:10.1214/aos/1176345462
- Cleveland, W. S. (1979). Robust locally weighted regression and smoothing scatterplots. *J. Am. Stat. Assoc.*, 74, 829–836. doi:10.1080/01621459.1979.10481038
- Fang, H., Yao, H., Zhang, H., Huang, Y.-C., & van der Hilst, R. D. (2015). Direct inversion of surface wave dispersion for three-dimensional shallow crustal structure based on ray tracing. *GJI*, 201, 1251–1263. doi:10.1093/gji/ggv080
- Fong, D. C.-L., & Saunders, M. (2011). LSMR: an iterative algorithm for sparse least-squares problems. *SIAM J. Sci. Comput.*, 33, 2950–2971. doi:10.1137/10079687X
- Foti, S., et al. (2018). Guidelines for the good practice of surface wave analysis. *Bull. Earthq. Eng.*, 16, 2367–2420. doi:10.1007/s10518-017-0206-7
- Herrin, E., & Goforth, T. (1977). Phase-matched filters: application to the study of Rayleigh waves. *BSSA*, 67, 1259–1275.
- Hansen, P. C. (1992). Analysis of discrete ill-posed problems by means of the L-curve. *SIAM Review*, 34, 561–580. doi:10.1137/1034115
- Hansen, P. C., & O'Leary, D. P. (1993). The use of the L-curve in the regularization of discrete ill-posed problems. *SIAM J. Sci. Comput.*, 14, 1487–1503. doi:10.1137/0914086
- Herrmann, R. B. (2013). Computer programs in seismology: an evolving tool for instruction and research. *SRL*, 84, 1081–1088. doi:10.1785/0220110096
- Huber, P. J. (1981). *Robust Statistics*. Wiley, New York.
- Jiang, C., & Denolle, M. A. (2020). NoisePy: a new high-performance Python tool for ambient-noise seismology. *SRL*, 91, 1853–1866. doi:10.1785/0220190364
- Lévêque, J.-J., Rivera, L., & Wittlinger, G. (1993). On the use of the checker-board test to assess the resolution of tomographic inversions. *GJI*, 115, 313–318.
- Levshin, A. L., Pisarenko, V. F., & Pogrebinsky, G. A. (1972). On a frequency-time analysis of oscillations. *Annales de Géophysique*, 28, 211–218.
- Levshin, A. L., & Ritzwoller, M. H. (2001). Automated detection, extraction, and measurement of regional surface waves. *PAGEOPH*, 158, 1531–1545.
- Leys, C., et al. (2013). Detecting outliers: do not use standard deviation around the mean, use absolute deviation around the median. *J. Exp. Soc. Psychol.*, 49, 764–766. doi:10.1016/j.jesp.2013.03.013
- Li, Z., Zhou, J., Wu, G., Wang, J., et al. (2021). CC-FJpy: a Python package for extracting overtone surface-wave dispersion from seismic ambient-noise cross correlation. *SRL*, 92, 3179–3186. doi:10.1785/0220210042
- Lin, F.-C., Moschetti, M. P., & Ritzwoller, M. H. (2008). Surface wave tomography of the western United States from ambient seismic noise: Rayleigh and Love wave phase velocity maps. *GJI*, 173, 281–298. doi:10.1111/j.1365-246X.2008.03720.x
- Luo, Y., Yang, Y., Xu, Y., Xu, H., Zhao, K., & Wang, K. (2015). On the limitations of interstation distances in ambient noise tomography. *GJI*, 201, 652–661. doi:10.1093/gji/ggv043
- Paige, C. C., & Saunders, M. A. (1982). LSQR: an algorithm for sparse linear equations and sparse least squares. *ACM TOMS*, 8, 43–71. doi:10.1145/355984.355989
- Pavlis, G. L., & Vernon, F. L. (2010). Array processing of teleseismic body waves with the USArray. *Computers & Geosciences*, 36, 910–920. doi:10.1016/j.cageo.2009.10.008
- Rawlinson, N., & Sambridge, M. (2005). The fast marching method: an effective tool for tomographic imaging and tracking multiple phases in complex layered media. *Exploration Geophysics*, 36, 341–350. doi:10.1071/EG05341
- Rawlinson, N., & Spakman, W. (2016). On the use of sensitivity tests in seismic tomography. *GJI*, 205, 1221–1243. doi:10.1093/gji/ggw084
- Rodi, W. L., Glover, P., Li, T. M. C., & Alexander, S. S. (1975). A fast, accurate method for computing group-velocity partial derivatives for Rayleigh and Love modes. *BSSA*, 65, 1105–1114.
- Rousseeuw, P. J., & Croux, C. (1993). Alternatives to the median absolute deviation. *JASA*, 88, 1273–1283. doi:10.1080/01621459.1993.10476408
- Schimmel, M., Stutzmann, E., & Gallart, J. (2011). Using instantaneous phase coherence for signal extraction from ambient noise data at a local to a global scale. *GJI*, 184, 494–506. doi:10.1111/j.1365-246X.2010.04861.x
- Seats, K. J., Lawrence, J. F., & Prieto, G. A. (2012). Improved ambient noise correlation functions using Welch's method. *GJI*, 188, 513–523. doi:10.1111/j.1365-246X.2011.05263.x
- Shaw, P. R., & Orcutt, J. A. (1985). Waveform inversion of seismic refraction data and applications to young Pacific crust. *Geophys. J. R. astr. Soc.*, 82, 375–414.
- Sadeghisorkhani, H., Gudmundsson, Ó., & Tryggvason, A. (2018). GSpecDisp: a Matlab GUI package for phase-velocity dispersion measurements from ambient-noise correlations. *Computers & Geosciences*, 110, 41–53. doi:10.1016/j.cageo.2017.09.006
- Snieder, R. (2004). Extracting the Green's function from the correlation of coda waves: a derivation based on stationary phase. *Phys. Rev. E*, 69, 046610. doi:10.1103/PhysRevE.69.046610
- Stehly, L., Campillo, M., & Shapiro, N. M. (2006). A study of the seismic noise from its long-range correlation properties. *JGR*, 111, B10306. doi:10.1029/2005JB004237
- Tsai, V. C. (2009). On establishing the accuracy of noise tomography travel-time measurements in a realistic medium. *GJI*, 178, 1555–1564. doi:10.1111/j.1365-246X.2009.04239.x
- Tsai, V. C., & Moschetti, M. P. (2010). An explicit relationship between time-domain noise correlation and spatial autocorrelation (SPAC) results. *GJI*, 182, 454–460. doi:10.1111/j.1365-246X.2010.04633.x
- Vincenty, T. (1975). Direct and inverse solutions of geodesics on the ellipsoid with application of nested equations. *Survey Review*, 23, 88–93. doi:10.1179/sre.1975.23.176.88
- Vantassel, J. P., & Cox, B. R. (2022). SWprocess: a workflow for developing robust estimates of surface wave dispersion uncertainty. *J. Seismol.*, 26, 731–756. doi:10.1007/s10950-021-10035-y
- Wang, J., Wu, G., & Chen, X. (2019). Frequency-Bessel transform method for effective imaging of higher-mode Rayleigh dispersion curves from ambient seismic noise data. *JGR Solid Earth*, 124, 3708–3723. doi:10.1029/2018JB016595
- Wapenaar, K. (2004). Retrieving the elastodynamic Green's function of an arbitrary inhomogeneous medium by cross correlation. *Phys. Rev. Lett.*, 93, 254301. doi:10.1103/PhysRevLett.93.254301
- Wapenaar, K., Draganov, D., Snieder, R., Campman, X., & Verdel, A. (2010). Tutorial on seismic interferometry: Part 1 — Basic principles and applications. *Geophysics*, 75, 75A195–75A209. doi:10.1190/1.3457445
- Xi, C., Xia, J., Mi, B., Dai, T., Liu, Y., & Ning, L. (2021). Modified frequency–Bessel transform method for dispersion imaging of Rayleigh waves from ambient seismic noise. *GJI*, 225, 1271–1280. doi:10.1093/gji/ggab008
- Xu, Y., Lebedev, S., Meier, T., Bonadio, R., & Bean, C. J. (2021). Optimized workflows for high-frequency seismic interferometry using dense arrays. *GJI*, 227, 875–897. doi:10.1093/gji/ggab260
- Yang, X., Bryan, J., Okubo, K., Jiang, C., Clements, T., & Denolle, M. A. (2023). Optimal stacking of noise cross-correlation functions. *GJI*, 232, 1600–1618. doi:10.1093/gji/ggac410
- Yang, Y., & Ritzwoller, M. H. (2008). Characteristics of ambient seismic noise as a source for surface wave tomography. *Geochem. Geophys. Geosyst.*, 9, Q02008. doi:10.1029/2007GC001814
- Yao, H., van der Hilst, R. D., & de Hoop, M. V. (2006). Surface-wave array tomography in SE Tibet from ambient seismic noise and two-station analysis — I. Phase velocity maps. *GJI*, 166, 732–744. doi:10.1111/j.1365-246X.2006.03028.x
