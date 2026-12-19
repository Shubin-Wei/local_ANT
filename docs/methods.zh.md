# 方法：原理、公式与依据

中文 | [English](methods.md)

本文逐步说明每一步计算什么、为什么这样算、依据是什么。配置里每个数的默认值和依据见 [parameters.zh.md](parameters.zh.md)；怎样运行见 [tutorial.zh.md](tutorial.zh.md)。

凡是约定取值而不是理论推出的，文中都标为“约定”。

## 1. 为什么噪声互相关能得到面波

噪声场为扩散场时（噪声源均匀分布在台站周围，或散射足够强），两台 A、B 记录的互相关对时间的导数正比于两台之间的格林函数及其时间反转（Snieder 2004；Wapenaar 2004；Wapenaar et al. 2010）：

  dC_AB(τ)/dτ ∝ −G(x_B, x_A, τ) + G(x_B, x_A, −τ)。

位于两台连线延长线上的源（稳相区）在叠加中同相相加，其他方向的源相互抵消。地表的源主要激发面波；面波沿地表扩散（振幅 ∝ 1/√r），在垂直分量的互相关中占主导，lant 旨在测量其中的基阶 Rayleigh 波，高阶模式也可能有贡献。

横向均匀介质中相速度为 c(ω) 时，相距 r 的两台的互相关谱为（Aki 1957；Tsai & Moschetti 2010）

  C(r, ω) ∝ J₀(ω r / c(ω))。

lant 两处用到这一关系：台阵 F-J 谱（第 4 节）和两台法相位（第 5 节，远场形式 J₀(x) ≈ √(2/πx) cos(x − π/4)）。

**适用条件**：噪声源分布不均匀会使走时有偏差（Tsai 2009），lant 不做改正，结果在噪声接近各向同性时成立。台阵噪声的方向性看 `2_cc/figures/noise_direction.png`（第 3 节）。软层覆盖硬岩时高阶模式可能强于基阶，必须检查参考曲线（第 4 节）。

## 2. 数据清洗（`lant clean`）

- **索引**：`data.raw_dir` 下用 ObsPy 索引记录头（未改变的文件可复用索引），`1_clean/data/record_index.csv` 列出全部记录。
- **台站对应**：记录头的台网、台站代码与台站表一致（台站表没有台网列时只比台站代码）才归到该台站。不猜名字，对不上的列在日志里。
- **分量**：`data.channel`（默认 `*Z`），即垂直分量。传感器朝下时逐个文件乘以 −1：`data.response` 给了倾角时以正倾角为准，否则看 SAC 头段 `cmpinc` 是否距 ±180° 不到 1°。
- **按天**：每台每个 UTC 日放到精确的采样网格上（记录偏离网格超过 5 % 个采样点时才用 Lanczos 重采样，在合并文件之前逐个文件做）；缺数保持为缺数，不插值、不补零；每个无缺数段各去自己的中位数（长段以抽样估计）（记录器的偏置可能在缺数前后变化）。
- **去仪器响应**（只在给了 `data.response` 时）：用 ObsPy 去响应到速度，预滤波在互相关频带 `cc.fmin_hz`–`cc.fmax_hz` 内平坦（Bensen et al. 2007 第 2.1 节），逐段进行：连续记录在响应文件中该通道 epoch 的起止处切开，每段用自己的响应和倾角；每段两端余弦渐变（保护长度为 `cc.fmin_hz` 一半的两个周期；实际去响应渐变窗最多为段长的 5 %）内的样点不算有效。不给响应文件时按原样使用，相同仪器的相位响应在互谱中相消，白化减弱振幅差异。不同仪器混用时需提供响应文件。
- **降采样**到 `clean.fs_hz`：零相位 8 阶 Butterworth 低通（截止于新奈奎斯特频率的 0.8 倍），再整数倍抽取。降采样后的样点只有在其前后 max(1 s, 50 个输出样点)（去响应时至少为上述渐变长度）内原始数据都完整时才算有效。
- **合并文件**：NaN 或无穷大的样点在合并同一台站的记录之前就当作缺数，同一时段另有文件时由它补上；重叠文件的有限值不一致时为缺数。
- **输出**：每天一个 HDF5 文件 `1_clean/data/days/YYYY-MM-DD.h5`，数组为台站 × 样点，没有有效样点处为 NaN；每台每天的有效小时数写在 `availability.csv`。这一步不按振幅去掉数据：一段记录用不用与段长有关，所以在 `lant cc` 里决定（第 3 节）。

## 3. 互相关与叠加（`lant cc`）

1. **分段**：段长 `cc.segment_s`，重叠 `cc.overlap`（Welch 平均，Seats et al. 2012）。每个无缺数的段先去最小二乘线性趋势。按台站日取去趋势后非零残差段的均方根（RMS）中位数，估计背景噪声标准差。这样可抵抗慢漂移、段间偏置变化以及只占少数段的突发干扰。含缺数的段、去趋势后残差全零的段、残差最大绝对振幅超过背景尺度 `cc.max_over_std` 倍的段不用（峰值筛选参照 NoisePy，Jiang & Denolle 2020）。默认阈值为该尺度的 20 倍（约定）。突发干扰会抬高整段记录的标准差，而当大多数段未受干扰时 RMS 中位数较稳健。取 0 可关闭峰值筛选。保留段的残差两端各加 5 % 余弦窗。日志按台站给出无缺数的段中没用上的比例（中位数、最大值、超过 50 % 的台站）。
2. **谱白化**：两台频谱先白化（Bensen et al. 2007），再算 C_ij(f) = W_i*(f) W_j(f)：

   W(f) = F(f) / [max(|F(f)|, A(f)) + 10⁻³⁰]，

   A 为 |F| 在居中窗口内的滑动平均，宽度为 11 个 FFT 频点（频带较窄时取不超过保留频点数的最大奇数），两端用边缘值延拓。频率分辨率随段长 T（秒）变化，平滑宽度约 11/T Hz。NoisePy 以频点数指定频域滑动平均（Jiang & Denolle 2020），Seats et al.（2012）也检验了以频点计的平滑宽度。|F| 高于滑动平均的频点就是互相干 F / |F|（Xu et al. 2021 比较高频密集台阵的各种归一化后推荐）。比邻近频点弱的频点改除以滑动平均，即 Bensen et al.（2007）的平滑谱白化，降低这些频点随机相位的权重。窄谱线高于滑动平均，权重至多为 1。宽谱洞内滑动平均本身也可能很小，使谱泄漏或舍入噪声获得较高的相对权重。保留 `cc.fmin_hz`–`cc.fmax_hz`，两端各四分之一倍频程余弦过渡。
3. **子叠加**：按 UTC 日内每 `cc.substack_hours` 小时分组，各段按其中点归组在频域平均，变回时延 −`maxlag`…+`maxlag`。正时延表示能量从台对的第 1 台传到第 2 台（台名排序）。FFT 算的互相关是循环相关，所以换算成采样点并取整后，段长 N 必须满足 N ≥ 2L + 1，L 为最大时延的采样点数。否则正负时延会共用采样点。
4. **叠加**（`cc.stack_method`）：每个台对只统计两台同时通过筛选的段。`linear`：各子叠加按共同有效段数加权，等价于对这些段直接求平均（线性叠加，Bensen et al. 2007）。`robust`（默认）：同样的加权平均，但每个子叠加的段数再乘一个 Huber 权重（Huber 1981），从逐时延中位数出发迭代 5 次；对子叠加做稳健叠加参照 Pavlis & Vernon（2010），Yang et al.（2023）对噪声互相关比较过这类叠加。子叠加的偏离量为 √段数 × 它与叠加结果的 L2 距离；偏离量超过该台对全部偏离量的中位数 + 2 × max(1.4826 MAD, 0.25 × 中位数) 时，权重为 (阈值 / 偏离量)²。每个子叠加只乘一个数，波形不变；没有子叠加降权时与线性叠加相同；有效子叠加不足三组时采用线性叠加，被路过的强源主导的那一天或那一小时则权重降低。权重（段数 × Huber 权重）存在 `stack.h5`，`lant disp` 的刀切按这个权重去掉每个子叠加。共同有效段数为零的台对保留零值，`count` 为 0。

**噪声方向**（`2_cc/figures/noise_direction.png`；Stehly et al. 2006；Yang & Ritzwoller 2008）：每个子频段一幅图，把每个台对每一支的信噪比（最快与最慢速度到时之间的最大绝对振幅除以该窗之后的均方根，窗口为第 5 节的分支 SNR 窗）画在能量传播去的地理方位角上：正时延在第 1 台到第 2 台的方位角，负时延在该方位角 + 180°，与台站顺序无关；玫瑰图为每 10° 扇区的中位数。噪声来自相反方向。只用长度至少为频带几何平均频率处最快速度下 `disp.min_wavelengths` 个波长（信号窗避开零时延）、且信号窗在时延窗以内的台对；没有这种台对的频段不画，日志中写明。

不用 tf-PWS（Schimmel et al. 2011）：相位加权按数据改变波形，而这里要测的正是相位。

## 4. 参考曲线（`lant disp` 前半）

参考曲线限定可测量的频率、群到时搜索范围和相位整周数的起点。它的数值不是测量结果里的一项，但参考群速度错了，搜索窗口就会偏离到时，测量结果随之改变（参考曲线随频率上升时 lant 会警告，这是常见的征兆）。来源有三种，都是文献常用的（`disp.reference`）：

| 来源 | 内容 | 文献用法 |
|---|---|---|
| `fj` | 本台阵的 F-J 谱 | 密集台阵研究（Wang et al. 2019；Li et al. 2021） |
| `model` | 一维 Vs 模型（`depth_km Vs_km/s`）的理论相速度；或 lant inv 的三维模型（`vs_model.csv`）沿每个台对直线路径按慢度平均，每个台对一条参考 | Bensen et al.（2007）、Lin et al.（2008）用模型预测值；Levshin & Ritzwoller（2001）用三维模型沿路径的预测 |
| `file` | 一条曲线 `frequency_Hz c_km/s`，例如在 F-J 图上人工拾取 | EGFAnalysisTimeFreq 自动模式（Yao et al. 2006）要求的参考文件 |

**F-J 谱**（`disp.fj_method`：默认 `mfj`，传统 `fj`；Wang, Wu & Chen 2019；Xi et al. 2021）：

  I(ω, c) = ∫ C(r, ω) J₀(ωr/c) r dr  （`fj`），  或  Re[∫ conj(C₊(r, ω)) H₀⁽¹⁾(ωr/c) r dr]  （`mfj`），

c 等于某个模式的相速度时最大。默认采用改进 F-J 法（`mfj`，Xi et al. 2021；`CC-FJpy`），对因果对称互相关计算余弦 + i 正弦谱并用第一类零阶汉克尔函数 H₀⁽¹⁾ = J₀ + i Y₀ 积分，抑制反向波交错产生的假脊。两种模式均取 max(I, 0)，即正的主瓣，与 Wang et al.（2019）和 CC-FJpy 显示谱的方式相同：J₀ 有负旁瓣，取 |I| 会把负旁瓣翻成真脊旁边的假脊。积分用按台距排序的梯形公式（双精度），台距取整到 1 mm，相同台距的台对先取平均；mfj 排除零台距（梯形公式要求台距互不相同，规则台阵有许多相同的台距）。所用台对为 `disp.fj_max_distance_km` 以内的台对（默认 `null`：全部）：CC-FJpy 对给它的台对积分，F-J 研究自己选台对的距离范围。面波能看到多远，从 `lant cc` 的互相关图上读。k ≤ π/Δr 时谱没有空间假频，Δr 为台对距离的采样间隔（Wang et al. 2019 式 14）。不规则面阵的台对距离密集地布满整个范围；台站间距为 Δx 的测线，台对距离都是 Δx 的整数倍，频谱在 f = c/(2Δx) 以上有空间假频，`lant disp` 会提示从哪个频率起（把 `disp.fj_band_hz` 限制在它以下）。

**自动拾取。** 在 `disp.fj_band_hz` 内，逐频率找出 `data.velocity_range_kms` 内部的正局部峰。每个候选峰的振幅 A 除以该频率最高候选峰的振幅。借鉴 [pysismo 的曲线评分](https://github.com/bgoutorbe/seismic-noise-tomography/blob/master/pysismo/pscrosscorr.py#L2824)，用动态规划选择使 ΣA − w Σ(Δc)² 最大的路径。Δc 是相邻频率的速度差（km/s），w 为 `disp.fj_smoothness`，默认 10。速度跳变 0.1 km/s 会扣 0.1 分。某频率无候选峰时，拾取值留空，下一段重新选脊。设为 0 可恢复逐频率取最大值的方式，此时速度范围边界上的最大值会被丢弃。

**引导点与参考曲线。** 设置 `disp.fj_points` 后，每个点先在对数频率轴上找到最近的有峰频率，再固定速度最接近的正内峰。动态规划同时使用引导点（多个引导点对应同一频率行时最后一个优先），沿峰选取使归一化峰高的平方根之和减去对数频率与对数速度间斜率平方积分的 10 倍后得分最高的路径。这让路径可以沿引导点之间较弱的脊前进。无峰的频率行没有拾取值。引导脊先在全部测量频率上追踪，再截取 `disp.fj_band_hz`。拾取值均经抛物线亚网格精化，再按周期做稳健局部线性回归（rlowess，窗宽 0.3，至少 7 个邻点（若有），Cleveland 1979；与其参考实现即 R 的 lowess 相同：稳健重拟合中邻点权重全为零的拾取保留自身值，残差降到舍入误差时停止重拟合）。参考曲线在拾取点之间按 ln f 对速度做线性插值，首尾不外推。连续的强高阶模式或空间假频仍会误导自动拾取。请在 `3_disp/figures/fj_reference.png` 核对基阶脊，必要时指定引导点或限制频段。

F-J 参考至少需三个拾取点。文件参考在端点之间按 ln f 对 ln c 插值。

参考群速度：U = c / (1 − d ln c / d ln f)，在每段连续频率上按对数频率差分（Bensen et al. 2007 式 7）。

**三维模型作参考：只用一遍。** 参考决定群到时的搜索窗和整周数，接受的值偏向参考。第一遍反演的模型最多再作一次 `lant disp` 的参考。每得到一个新模型就再跑一遍 `lant inv` 和 `lant disp`，会把测量值拉向模型：残差下降，数据却没有变好。lant 读入三维模型作参考时在日志里提醒这一点。

## 5. 两台法相速度和群速度（`lant disp` 后半）

默认测量频带从 cc.fmin_hz / (1 − √(ln 2/5)) 至 cc.fmax_hz / (1 + √(ln 2/5))，向内取到测量网格频率。对每个台对、每个测量频率 f（1-2-5 网格：在 1–2、2–5、5–10 × 10^k Hz 各段内以该段下端的十分之一为步长，即 1.0、1.1、… 1.9、2.0、2.2、… 4.8、5.0、5.5、… 9.5、10 Hz；相邻频率相差 4–10 %，接近 AFTAN 和 EGFAnalysisTimeFreq 对数等间隔网格的相对间距，取整齐的数）：

1. **单侧信号**（`disp.branch`）：默认对称分量，即正时延与反转后负时延的平均（Bensen et al. 2007）。`stronger` 在全叠加上为每个台对选择 SNR 较高的一支，留一组的波形沿用此支。分支 SNR 为预期速度到时窗内峰值绝对振幅除以窗后 RMS（见 `branch_snr`）。`measurements.h5` 记录分支 0、1 或 −1。与路径成 θ 角入射的噪声可能使视速度偏快 1/cos θ（Tsai 2009）。
2. **窄带滤波**：高斯滤波器 G(f′) = exp[−α ((f′ − f)/f)²]（相对带宽不变，FTAN；Levshin & Ritzwoller 2001）。取 `disp.alpha_mode: distance` 时，α 按台距取值，与 EGFAnalysisTimeFreq 相同（Yao et al. 2006）：0 km 为 5，100 km 为 8，250 km 为 12，500 km 为 20，1000 km 为 25，2000 km 为 35，4000 km 为 50，20000 km 为 75，其间线性插值，超出端点取端点值。默认取 `disp.alpha_mode: wavelength`，令 α = clip(max(α_dist, 5 √(max(N_λ, 3)/3)), 5, 50)，其中 N_λ = r f / c_ref，使短路径保持足够宽的滤波器以免零时延能量渗漏，同时多波长路径自动采用更窄滤波器以压制频散陡变处的群速度偏差。
3. **群到时** t_g：每个频率在 r/((1+w)U_ref) 到 r/(max(0.5, 1−2w)U_ref) 之间取包络的内部极大值（最多 6 个，取最大的），w = `disp.group_window`（默认 0.3，慢速一侧放宽，盆地里的到时在这一侧）；再用动态规划在各频率间追踪一条连续的到时脊，像 AFTAN 和 pysismo 那样跟脊而不是逐个频率取最大值：最大化归一化包络高度之和减 10 Σ(Δln U)²、向快速跳变再减 4 Σ(Δln U)²、超出参考 ±w 的部分减 2 max(|U/U_ref − 1| − w, 0)²。偏离 ±w 的候选峰至少达到最强候选峰的 25 %。在有效时延范围内搜索内部峰；默认速度搜索范围为 U_ref 的 0.5–1.3 倍。**信噪比**：峰值采样点的包络除以 max(r/((1−w)U_ref), t_g) 后两个周期起到未渐变时延窗末尾（至少是未渐变部分最后 15 %）的滤波信号实部均方根，不含末端渐变窗（1 s 与半个分支长度中较小值）（滤波前在这里做了尖灭）。
   **群速度** U = r / t_g。到时归属于滤波信号在 t_g 处的瞬时频率（t_g 两侧两个单样点相位差的亚采样线性插值，与 AFTAN 的 `fmax` 算法相同，直到奈奎斯特频率都不会卷绕，并要求 |f_inst/f − 1| ≤ min(0.5, √(2/α))），而不是滤波器的中心频率（Levshin et al. 1972；Bensen et al. 2007）；在每一段连续有到时的频率内，把群到时从瞬时频率按 ln f 插值回这一段的测量频率，不跨越缺口；某频率自己的到时不合格（信噪比不够或没有到时）时拒掉。
   当 `disp.phase_match_isolate: true`（默认；两遍法 AFTAN，Levshin & Ritzwoller 2001）时，对每段可用频率用第一遍群到时曲线做相位匹配均衡（平顶频域窗在频段两端分别延伸 f_edge √(0.5/α_edge)），在压扁的脉冲主峰附近用尺度无关的 `tgauss` 时域窗隔离基阶面波、压制高阶与尾波干扰，再在隔离后的波形上重测 U 与 c。 在 `wavelength` 模式下，隔离后改用 α = clip(max(α_dist, 5 max(N_λ, 3)/3), 5, 50)，用于第二遍群到时、相位匹配及留一法误差估计。第二遍未找到有效峰时沿用第一遍到时和瞬时频率。信噪比仍按第一遍计算。
4. **相位匹配滤波**（Herrin & Goforth 1977；FTAN）：频谱（启用 `phase_match_isolate` 时为隔离后的波形）乘以 exp(iΨ)，Ψ(ω) = ∫ t_g dω，消去到时的频散，相位 Φ(f) 为 F(f′) exp(i[Ψ(2πf′) − Ψ(2πf)]) 在 f 附近按高斯权求和所得复数的辐角。直接在 t_g 读窄带信号的相位，在滤波带内群延迟随频率变化时会有偏差。这里和第 6 步的 t_g 是第 3 步的群到时曲线（瞬时频率处的），与 AFTAN 用实测群速度曲线构造滤波器相同：频散陡变处，滤波器中心频率上的包络极大最多偏一个周期，用它构造的 Ψ 会使相位偏转最多半周，足以让整周数滑到相邻一周。
5. **相位走时**：

   t_p = −(Φ − π/4) / (2πf) + N / f，  c = r / t_p，

   π/4 是 J₀ 的远场相位（Lin et al. 2008），N 为整周数，随后用精确汉克尔函数 H₀⁽²⁾(kr) 做有限距离相位改正（消除 2 个波长处约 0.08 % 的远场近似偏差，随 (kr)⁻² 衰减）。r 为 WGS84 椭球上的距离（Vincenty 1975）。
6. **整周数**：若一段可用频率内至少有两个插值回测量网格的群到时，将该段截到有群到时的范围（两端各多留一个）：再往外，相位匹配滤波的群延迟只能取常数。在该段最低频率处，取使 t_p 最接近 r/c_ref 的 N。相邻 N 的走时差为一个周期，一阶近似下对应相对速度差 λ/r。参考误差 e 须满足半周期条件，其一阶近似为**路径不超过 1/(2e) 个波长**（`disp.reference_error`，默认 0.1，即 5 个波长）。这是对 e 的一阶近似：路径上有 n 个参考波长、真实速度比参考慢 e 时，周数偏 n e / (1 − e)，在 (1 − e)/(2e) 个波长（4.5 个）处已到半周。lant 采用一阶近似的界限 1/(2e)。起点处路径更长的段不测（原因 `cycle_ambiguous`）；该频率的群速度超出参考 ±`disp.group_window` 的段也不测：参考偏得太远，定不了周数（群速度按自身质控判定）。然后用实测群延迟预测更高频率的相走时（AFTAN），并取最接近预测值的整周数：

   ω_k t_pred,k = ω_(k−1) t_(k−1) + ½ (t_g,k + t_g,k−1)(ω_k − ω_(k−1))，

   在比测量网格密 4 倍的频率上递推；与预测值相差超过 `disp.slip_cycles` 周（默认 0.3）时该段结束。漏掉的跳周会让曲线弯折：在至少三个连续通过质控的相速度频点段内计算 U_implied = c / (1 − d ln c / d ln f)（Bensen et al. 2007，式 7）。从第一个 |U_implied/U − 1| > 0.3 的频率起拒掉该段余下的相速度；U 自身即使未通过质控也参与比较，U 缺失时跳过检查（原因 `phase_slip`；与 ftan-ambient-noise-picking 的一致性检查相同）。
   **整周数的前提**：在确定 N 的频率处参考应接近该台对真实速度。lant 无法直接检验这一点。若 `phase_curves.png` 中 16–84 % 相速度带远离参考，这是警讯；错误的整周数可能把真实差异折回到参考附近，局部强异常也可能只影响少数台对。可换更好的参考或限制反演频带。
7. **误差**：对 `lant cc` 的子叠加做逐个删除的刀切法（每次去掉一个子叠加；Efron & Stein 1981），子叠加权重相等时 σ² = (g−1)/g Σ (c_i − c̄)²，U 同样。权重不等时（各天时长不同、稳健叠加权重）用 Busing 等（1999）的不等组形式：p_i 为被删子叠加在叠加中的权重占比，h_i = 1/p_i，伪值 q_i = h_i c − (h_i − 1) c_i，其均值 c_J = Σ p_i q_i，σ² = (1/g) Σ (q_i − c_J)² / (h_i − 1)；报告的速度仍是全叠加的测量值。只统计非零权重且删去后仍有剩余数据的组，至少需三组。相速度刀切值对齐到全叠加的整周数；群速度刀切在以全叠加到时速度（无到时时用参考 U）为中心的 ±w 对称窗内搜索。它只反映随时间的可重复性，不包括参考曲线、整周数和噪声方向性的误差。
8. **质量控制**（门限都在 `disp` 里），c 和 U 分别做（整周数和相位递推只涉及 c）：

| 判据 | 默认 | 依据 |
|---|---|---|
| 信噪比 ≥ `snr_min` | 10 | Bensen et al.（2007）和 Lin et al.（2008）用 10，EGFAnalysisTimeFreq 用 5。合成结果见第 9 节 |
| 路径 ≥ `min_wavelengths`（c）/ `group_min_wavelengths`（U）个波长（c：测量前按 λ = c_ref/f 筛一次，测出后再按实测 c 筛一次；U：λ = c_ref/f） | 2 / 3 | 远场近似：Bensen et al.（2007）对群速度要求 3；Luo et al.（2015）表明相速度 1–2 个波长即可 |
| σ ≤ `max_jackknife_rel` × c（或 × U） | 2 % | 约定取值；设为 `null` 即不用 |
| 只留一段连续、至少 `min_points` 个频点 | 6 | 每个台对和速度类型保留最长合格段，等长时选平均 SNR 较高者；长度为约定取值 |

每个被拒的值都记下原因（`measurements.h5` 中的位掩码 `reason` 和 `reason_u`，名称见 `lant.dispersion.REASONS`）。`median_vs_reference.csv` 逐频率比较接受值中位数与参考。偏离很大或突然跳变时应检查参考和整周递推；偏差小也不能单独证明测量准确。

**在精确互相关上的精度**（频散介质的 J₀ 谱，`tests/test_measurement.py`，SNR 门限 5，关闭刀切质控，采用默认自适应滤波）：c 在 5 个波长以上 95 % 误差在 0.4 % 以内，3–5 个波长在 1.5 % 以内；U 的 95 % 误差在 1 % 以内，测试中中位偏差绝对值小于 0.7 %（滤波器带宽会影响包络峰的位置）。

## 6. 三维反演（`lant inv`）

**数据**：相速度、群速度或两者（`inv.data`：默认 `phase`、`group`、`both`）在 1-2-5 测量网格中每隔五个取一个频率，即 1、1.5、2、3、4、5、7.5 × 10^k Hz（每十倍频程 7 个，相邻相差 25–50 %）。可用频带端点与最近选中频率之比（大数除小数）至少为 1.15 时也保留；没有可用网格频率时保留两端。这减少高斯滤波器重叠带来的冗余（α = 5 时相对半增益半宽 √(ln 2/5) ≈ 37 %）。相同两位置间的台对取速度平均。数据项采用相对走时残差，离群值稳健加权；相、群走时同样处理，测量刀切误差用于频散质控。

**起始模型**：所用的每类速度，每个周期取各台对的中位数（该周期至少要有 max(5, min(50, floor(台对数/4))) 个台对；不够的周期也不进三维反演）。波长（速度 × 周期）用相速度算，只用群速度时用群速度算。深度节点从 0 开始，步长 max(最短波长/4, 深度/4)，到超过最长波长一半的第一个节点为止（常用的探测深度估计，Foti et al. 2018 第 4.2.3 节），最后一个节点是固定的半空间。深度取整齐的数：第一步为最短波长的 1/4 取到 1、2 或 5 × 10^k km，从四步深度起先令下一节点比上一节点深四分之一，取到 1、1.5、2、3、4、5、7.5 × 10^k km（与反演频率相同的整齐数，相邻相差 25–50 %），例如 0、0.02、0.04、0.06、0.08、0.1、0.15、0.2、0.3、0.4、0.5、0.75 km。一维模型用对 ln Vs 的阻尼、平滑高斯—牛顿反演拟合所用的平均曲线。数据项为各观测的相对速度残差平方的均值。起始值取每个平均速度 v 在深度 v T / 3 处 Vs = 1.1 v（构建初始模型常用的波长—深度近似，Foti et al. 2018；只拟合群速度时，从均匀模型出发可能落到高速盖层压在慢半空间上的解）。平滑作用于模型本身 ln Vs 的深度梯度（Shaw & Orcutt 1985；Constable et al. 1987），使各轮优化同一模型罚项；罚项为伪 Huber 形式（Charbonnier et al. 1997）：梯度小时按平方、陡时按线性，速度台阶留在两个节点之间，不被摊成斜坡。在模型深度归一化坐标中，罚项过渡梯度为平均曲线 ln v 的跨度。一维求解器平滑系数 0.003，更新量阻尼 0.015，采用 Vs 的 1 % 前向差分，最多 14 轮，每步 ln Vs 限于 ±0.15（小于 10⁻⁵ 时提前停止）。也可以给模型文件（`inv.start_model_file`）。

**正演**：Vp 和密度由 Vs 按 Brocher（2005）换算，或 Vp = `inv.vp_vs_ratio` × Vs（密度仍按 Brocher，见局限）；相速度和群速度来自 DSurfTomo 的 surfdisp96（Herrmann 2013；Fang et al. 2015），求根步长相同时数值与原版 Fortran 通过与原版 Fortran 对照的测试（`lant/inversion/dsurf_disp96.py`），深度核采用解析 Rayleigh 特征函数核（`sregn96` / Rodi 1975，位于 `lant/inversion/dsurf_sregn.py`，求根失败、核非有限或存在强低速通道时回退有限差分）。求根按 0.0005 km/s 的步长扫描（DSurfTomo 为 0.005）。低速层下方或 Vs 随深度急剧增大时，两个模式可能靠得比步长更近，扫描会跳到高阶模式，而且只是有时在后面的周期找不到根；仍有周期找不到根的列改用 0.00005 km/s 重算。模型参考曲线采用同样的相速度正演。解析核判据：在低于相速度 c 的最深层之上，对各高速层（展平后）求衰减 D = Σ k h √(1 − (c/Vs)²)，k = 2π/(T c)。任一周期（群速度取两相速度根中较大衰减）的 D > 7.5，或解析偏导失效时，整列深度核用 Vs 的 ±0.5 % 中心差分重算，包含 Vp 和密度对 Vs 的依赖。

**三维直接反演**（Fang et al. 2015，DSurfTomo 的方法；`lant/inversion/dsurf_*.py`）：未知量是三维网格上的 Vs（水平间距 `inv.grid_km`，默认为全部实测值（`inv.band_hz` 内对应速度类型的全部测量频率）的波长中位数的三分之一，向下取到 1、1.5、2、3、4、5、7.5 × 10^k：面波的横向分辨率约为一个波长）。每轮迭代在当前相速度图或群速度图里用快速行进法（Rawlinson & Sambridge 2005；DSurfTomo 的 CalSurfG，来自 FMST）追踪每个周期的射线，计算深度核，求 Vs 的更新量：

  min (1/S_W) ‖W((G Δm − r) / t_obs)‖² + (w²/n) (‖D_h(u + Δu)‖² + 0.5² ‖D_z(u + Δu)‖²) + (d²/n) ‖B(u + Δu)‖²

r = t_obs − t_pred 为走时残差，t_obs 为观测走时，G 为走时导数，W = diag(w_i) 为 Huber IRLS 权重，S_W = Σ w_i²，n 为参数个数。相对起始模型 m₀ 的速度扰动为 u = (m − m₀) / m₀，更新为 Δu = Δm / m₀。正则化权重为 w = `inv.weight` 和 d = `inv.damping`。水平一阶差分 D_h 乘以 (λ/3)/h，λ 为走时数据的中位波长、h 为网格间距：度量 u 在三分之一波长上的变化，即其梯度的离散形式，因此同一权重在任意网格上的平滑程度相同（相邻节点的普通差分随 h 变小，网格越细平滑越弱）。D_h 和阻尼对角矩阵 B 使用同一权重，即各节点深度支撑宽度与反演区间间距中位数之比的平方根，最大为 1。垂向算子 D_z 惩罚内点相对于两邻点连线的偏离的两倍，乘以间距中位数与两侧较短间距之比的平方根。反演深度区间两端使用镜像邻点计算垂向差分，平方权重为整格的一半。与 DSurfTomo 的主要差异如下。

- 平滑和阻尼作用于模型本身（Occam 的 "jumping" 形式；Constable et al. 1987），约束的是最终模型，不随迭代累加；但结果仍随迭代次数变化，因为每轮都重新追踪射线、重新更新 Huber 权重、更新量限制在 0.5 km/s 以内、Vs 限制在上下限之间；
- 数据项和模型项均为无量纲均值，默认 w = 0.15、d = 0.03（即相对走时均方根拟合差与相邻节点相对速度差均方根之比）；仍可用 `lant lcurve`（L 曲线，Hansen 1992；拐角取对数坐标下曲率最大处，Hansen & O'Leary 1993）检查残差与粗糙度的折中；残差和粗糙度都大于另一权重的点不参与找拐角（正则化解此消彼长，这样的反演多在小权重时出现，没有收敛到正则化解）；
- 台站几何、快速行进和射线采用双精度，减小密集网格上的舍入误差；
- 每轮最小二乘采用双精度 LSMR 及列归一化（Fong & Saunders 2011；Paige & Saunders 1982），容差 10⁻⁶，条件数上限 10⁸，迭代上限 min(m,n)，提前停止时写入日志；
- 群速度走时的射线和导数 −ds/U² 与走时本身一样在群速度图里计算，使 G 正是所算走时的导数；DSurfTomo 在相速度图里取射线和导数。
- 导数沿整条射线积分：DSurfTomo 的射线走到离震源两步（一个粗网格间距）以内就停，最后这一段不计；接收点离震源这么近时整行为零；一步跨过 B 样条单元边界时，把起点在旧单元里算的权重加到新单元的顶点上。台对很短的测线上，缺的这一段占路径的很大一部分。

由于前两点，`inv.weight` 和 `inv.damping` 的数值与 DSurfTomo.in 里的不可比。

**稳健加权**：相对残差偏离本周期中位数超过 `inv.outlier_mad` × 1.4826 MAD 的走时按 Huber IRLS 赋权 √(k × scale / |r − med|) 而非置 0（Rousseeuw & Croux 1993；k = 3 为"非常保守"，Leys et al. 2013），在压制离群值的同时允许真实局部异常随迭代收敛。按周期和速度类型分别计算；不足 20 条残差的周期与同类相邻周期合并，直到有足够残差，MAD 为零时权重保持 1。

`4_inv/data/dsurftomo/` 里的工程是 DSurfTomo 的文件格式，原版程序可以直接运行（需重新设置原版自己的正则化权重；常 Vp/Vs 设置也需在原版正演中另行实现）。

## 7. 分辨率检验（`lant checker`）

棋盘检验（Lévêque et al. 1993）：反演更新的节点上起始模型乘以 1 + a sin(πx/s) sin(πy/s)（外边界和半空间保持不变），a 为 `checker.amplitude`（默认 0.1），s 至少为网格间距的 2 倍；给 `--flip-depth` 时该深度以下符号反转。用同样的台对和周期正演走时，加高斯噪声（`checker.noise` 为 auto 时按周期和速度类型取实际反演剩余走时残差的 1.4826 MAD，使检验与数据的噪声水平相当；Rawlinson & Spakman 2016），用与实际数据相同的设置反演。`recovery.csv` 按深度给出有数据的节点上恢复扰动对真实扰动的相关系数和过原点的回归斜率（Σ 真实 × 恢复 / Σ 真实²）；斜率即该尺寸的异常能恢复的比例。一个尺寸的结果不能说明其他尺寸，请做多个尺寸。棋盘检验用和反演相同的正演、相同的路径算走时，所以它说明的是路径和正则化能把这么大的图样恢复到什么程度，而不是走时测得对不对：整周数错一周、测到的速度里混有高阶模式、射线近似的误差，都不会反映在棋盘里；棋盘恢复得好，真实构造可能恢复得差。线状台阵（`data.array: line`）：图案为 1 + a sin(πu/s)，u 是沿线距离，测线无论落在网格何处都看到完整幅度；图为沿线剖面。

## 8. 局限

- 假定噪声各向同性；方向性噪声使相速度有偏差（Tsai 2009），不做改正，`disp.branch: stronger` 也改正不了。
- 方法旨在测量基阶 Rayleigh 波；振幅相当的高阶会混入其相位。检查参考曲线，合成结果见第 9 节。
- 不考虑地形，距离按椭球面计算。地形陡峭时沿地表的路径比这个距离长，测得的速度按同一比例低于地下的真实速度，路径穿过陡坡时可达百分之几。
- 默认 Vp 和密度按 Brocher（2005）计算。当 Vs 很低（0.25–0.4 km/s）时，Brocher 的 Vp/Vs 约为 4.2–5.7。真实 Vp/Vs 更低时正演相速度和反演 Vs 可能有偏差。已知浅部干燥时，可按物理依据设置常比值（如 1.8）`inv.vp_vs_ratio`，在所有深度上用于起始模型、三维反演、棋盘和模型参考。密度仍由原 Brocher Vp(Vs) 计算。
- 群速度走时沿群速度图中的射线计算。理论上群走时是群慢度沿相位射线（相速度图中的射线）的积分；两张图使射线弯曲不同的地方两者有差别，只影响 `inv.data: group` 和 `both`。
- 整周数依赖起点频率处假设的参考准确性，相速度曲线诊断只能发现部分失效情况（第 5 节）；合成结果见第 9 节。
- 刀切误差不是完整的误差。
- 群速度仍受滤波带宽影响。在频散变化陡峭的位置，宽频带会混合相邻频率的到时。收窄频带会降低时间分辨率，可能使多个波包更难分开。
- 解释模型时须结合路径覆盖及棋盘恢复尺度和深度。

## 9. 合成数据上的准确度

使用现行代码运行两个[示例](../examples/README.zh.md)（面阵与测线，各自包含两部分），并由 `examples/scripts/score.py` 逐值对比已知真值：

- **互相关（`lant cc`，第一部分）**：按台距分箱的经验互相关与层状模型精确漫射场格林函数对比，0.4–1.2 Hz 的波形相关系数中位数为 `r = 0.66`（四分位距 `0.61–0.72`，116 箱，面阵）与 `0.65`（`0.59–0.72`，80 箱，测线；受圆盘内部近场噪声源影响），在 1.5–4.5 Hz（`r <= 8 km`）升至 `0.995`（`0.99–1.00`，49 箱）与 `0.98`（`0.95–0.99`，39 箱）。
- **频散提取（`lant disp`）**：只统计被接受的值。误差：`|实测 / 真值 − 1|`；错半周以上：`|r / c − r / c_真| f >= 1/2`。按方法是否成立把值分成三类：
  - **前提内**：其余的值；
  - **L1**：互相关中第一高阶不弱于基阶的频率（第 8 节）；
  - **L4**：在定整周数的频率上真实相速度与参考相差超过 `disp.reference_error` 的台对，或真实群速度与参考相差超过 `disp.group_window` 的台对（第 5 节第 6 步）。

| 数据 | 前提内的 c：个数，误差中位 / 95 %，错半周以上 | 前提内的 U：个数，误差中位 / 95 % | L1：c 个数，误差中位，错半周以上 | L4：c 个数，误差中位，错半周以上 |
|---|---|---|---|---|
| 面阵，层状（示例第一部分） | 42 897，0.21 % / 1.18 %，0.00 % | 41 293，1.03 % / 2.98 % | 970，2.07 %，0.00 % | 0 |
| 测线，层状（示例第一部分） | 36 742，0.34 % / 0.95 %，0.00 % | 31 635，1.36 % / 3.78 % | 364，1.92 %，0.00 % | 0 |
| 面阵，带构造（示例第二部分） | 97 098，0.20 % / 1.71 %，0.92 % | 104 748，0.57 % / 2.56 % | 15 986，1.50 %，1.06 % | 3 589，0.25 %，14.99 % |
| 测线，带构造（示例第二部分） | 5 638，1.15 % / 4.40 %，0.30 % | 370，1.49 % / 9.23 % | 3 888，2.66 %，0.05 % | 1 003，0.29 %，1.50 % |

- **第二部分的反演（`lant inv`）与棋盘（`lant checker`）**（面阵 `inv.weight: 1.0`、测线 `inv.weight: 0.1`，均取各自 `lant lcurve` 的拐角；在有数据的节点上）：面阵恢复的 Vs 扰动与真值的相关在 0–0.2 km 为 0.87–0.92，0.3–0.5 km 为 0.70–0.83，0.75–1.0 km 为 0.72–0.74，1.5 km 为 0.63；测线在 0–0.4 km 为 0.65–0.71，0.6–1.5 km 为 -0.04–0.08。2.5 km 棋盘的恢复相关为 0.63–0.98（面阵）和 0.61–0.88（测线），振幅恢复 11–82 % 和 17–68 %。

## 参考文献

- Aki, K. (1957). Space and time spectra of stationary stochastic waves, with special reference to microtremors. *Bull. Earthq. Res. Inst.*, 35, 415–456.
- Aster, R. C., Borchers, B., & Thurber, C. H. (2013). *Parameter Estimation and Inverse Problems* (2nd ed.). Academic Press.
- Bensen, G. D., et al. (2007). Processing seismic ambient noise data to obtain reliable broad-band surface wave dispersion measurements. *GJI*, 169, 1239–1260. [doi:10.1111/j.1365-246X.2007.03374.x](https://doi.org/10.1111/j.1365-246X.2007.03374.x)
- Brocher, T. M. (2005). Empirical relations between elastic wavespeeds and density in the Earth's crust. *BSSA*, 95, 2081–2092. [doi:10.1785/0120050077](https://doi.org/10.1785/0120050077)
- Busing, F. M. T. A., Meijer, E., & van der Leeden, R. (1999). Delete-m jackknife for unequal m. *Stat. Comput.*, 9, 3–8. [doi:10.1023/A:1008800423698](https://doi.org/10.1023/A:1008800423698)
- Charbonnier, P., Blanc-Féraud, L., Aubert, G., & Barlaud, M. (1997). Deterministic edge-preserving regularization in computed imaging. *IEEE Transactions on Image Processing*, 6, 298–311. [doi:10.1109/83.551699](https://doi.org/10.1109/83.551699)
- Cleveland, W. S. (1979). Robust locally weighted regression and smoothing scatterplots. *J. Am. Stat. Assoc.*, 74, 829–836. [doi:10.1080/01621459.1979.10481038](https://doi.org/10.1080/01621459.1979.10481038)
- Constable, S. C., Parker, R. L., & Constable, C. G. (1987). Occam's inversion. *Geophysics*, 52, 289–300. [doi:10.1190/1.1442303](https://doi.org/10.1190/1.1442303)
- Efron, B., & Stein, C. (1981). The jackknife estimate of variance. *Ann. Stat.*, 9, 586–596. [doi:10.1214/aos/1176345462](https://doi.org/10.1214/aos/1176345462)
- Fang, H., Yao, H., Zhang, H., Huang, Y.-C., & van der Hilst, R. D. (2015). Direct inversion of surface wave dispersion for three-dimensional shallow crustal structure based on ray tracing. *GJI*, 201, 1251–1263. [doi:10.1093/gji/ggv080](https://doi.org/10.1093/gji/ggv080)
- Fong, D. C.-L., & Saunders, M. (2011). LSMR: an iterative algorithm for sparse least-squares problems. *SIAM J. Sci. Comput.*, 33, 2950–2971. [doi:10.1137/10079687X](https://doi.org/10.1137/10079687X)
- Foti, S., et al. (2018). Guidelines for the good practice of surface wave analysis. *Bull. Earthq. Eng.*, 16, 2367–2420. [doi:10.1007/s10518-017-0206-7](https://doi.org/10.1007/s10518-017-0206-7)
- Hansen, P. C. (1992). Analysis of discrete ill-posed problems by means of the L-curve. *SIAM Review*, 34, 561–580. [doi:10.1137/1034115](https://doi.org/10.1137/1034115)
- Hansen, P. C., & O'Leary, D. P. (1993). The use of the L-curve in the regularization of discrete ill-posed problems. *SIAM J. Sci. Comput.*, 14, 1487–1503. [doi:10.1137/0914086](https://doi.org/10.1137/0914086)
- Herrin, E., & Goforth, T. (1977). Phase-matched filters: application to the study of Rayleigh waves. *BSSA*, 67, 1259–1275.
- Herrmann, R. B. (2013). Computer programs in seismology: an evolving tool for instruction and research. *SRL*, 84, 1081–1088. [doi:10.1785/0220110096](https://doi.org/10.1785/0220110096)
- Huber, P. J. (1981). *Robust Statistics*. Wiley, New York.
- Jiang, C., & Denolle, M. A. (2020). NoisePy: a new high-performance Python tool for ambient-noise seismology. *SRL*, 91, 1853–1866. [doi:10.1785/0220190364](https://doi.org/10.1785/0220190364)
- Levshin, A. L., & Ritzwoller, M. H. (2001). Automated detection, extraction, and measurement of regional surface waves. *PAGEOPH*, 158, 1531–1545.
- Levshin, A. L., Pisarenko, V. F., & Pogrebinsky, G. A. (1972). On a frequency-time analysis of oscillations. *Annales de Géophysique*, 28, 211–218.
- Leys, C., et al. (2013). Detecting outliers: do not use standard deviation around the mean, use absolute deviation around the median. *J. Exp. Soc. Psychol.*, 49, 764–766. [doi:10.1016/j.jesp.2013.03.013](https://doi.org/10.1016/j.jesp.2013.03.013)
- Li, Z., Zhou, J., Wu, G., Wang, J., et al. (2021). CC-FJpy: a Python package for extracting overtone surface-wave dispersion from seismic ambient-noise cross correlation. *SRL*, 92, 3179–3186. [doi:10.1785/0220210042](https://doi.org/10.1785/0220210042)
- Lin, F.-C., Moschetti, M. P., & Ritzwoller, M. H. (2008). Surface wave tomography of the western United States from ambient seismic noise: Rayleigh and Love wave phase velocity maps. *GJI*, 173, 281–298. [doi:10.1111/j.1365-246X.2008.03720.x](https://doi.org/10.1111/j.1365-246X.2008.03720.x)
- Luo, Y., Yang, Y., Xu, Y., Xu, H., Zhao, K., & Wang, K. (2015). On the limitations of interstation distances in ambient noise tomography. *GJI*, 201, 652–661. [doi:10.1093/gji/ggv043](https://doi.org/10.1093/gji/ggv043)
- Lévêque, J.-J., Rivera, L., & Wittlinger, G. (1993). On the use of the checker-board test to assess the resolution of tomographic inversions. *GJI*, 115, 313–318.
- Paige, C. C., & Saunders, M. A. (1982). LSQR: an algorithm for sparse linear equations and sparse least squares. *ACM TOMS*, 8, 43–71. [doi:10.1145/355984.355989](https://doi.org/10.1145/355984.355989)
- Pavlis, G. L., & Vernon, F. L. (2010). Array processing of teleseismic body waves with the USArray. *Computers & Geosciences*, 36, 910–920. [doi:10.1016/j.cageo.2009.10.008](https://doi.org/10.1016/j.cageo.2009.10.008)
- Rawlinson, N., & Sambridge, M. (2005). The fast marching method: an effective tool for tomographic imaging and tracking multiple phases in complex layered media. *Exploration Geophysics*, 36, 341–350. [doi:10.1071/EG05341](https://doi.org/10.1071/EG05341)
- Rawlinson, N., & Spakman, W. (2016). On the use of sensitivity tests in seismic tomography. *GJI*, 205, 1221–1243. [doi:10.1093/gji/ggw084](https://doi.org/10.1093/gji/ggw084)
- Rodi, W. L., Glover, P., Li, T. M. C., & Alexander, S. S. (1975). A fast, accurate method for computing group-velocity partial derivatives for Rayleigh and Love modes. *BSSA*, 65, 1105–1114.
- Rousseeuw, P. J., & Croux, C. (1993). Alternatives to the median absolute deviation. *JASA*, 88, 1273–1283. [doi:10.1080/01621459.1993.10476408](https://doi.org/10.1080/01621459.1993.10476408)
- Sadeghisorkhani, H., Gudmundsson, Ó., & Tryggvason, A. (2018). GSpecDisp: a Matlab GUI package for phase-velocity dispersion measurements from ambient-noise correlations. *Computers & Geosciences*, 110, 41–53. [doi:10.1016/j.cageo.2017.09.006](https://doi.org/10.1016/j.cageo.2017.09.006)
- Schimmel, M., Stutzmann, E., & Gallart, J. (2011). Using instantaneous phase coherence for signal extraction from ambient noise data at a local to a global scale. *GJI*, 184, 494–506. [doi:10.1111/j.1365-246X.2010.04861.x](https://doi.org/10.1111/j.1365-246X.2010.04861.x)
- Seats, K. J., Lawrence, J. F., & Prieto, G. A. (2012). Improved ambient noise correlation functions using Welch's method. *GJI*, 188, 513–523. [doi:10.1111/j.1365-246X.2011.05263.x](https://doi.org/10.1111/j.1365-246X.2011.05263.x)
- Shaw, P. R., & Orcutt, J. A. (1985). Waveform inversion of seismic refraction data and applications to young Pacific crust. *Geophys. J. R. astr. Soc.*, 82, 375–414.
- Snieder, R. (2004). Extracting the Green's function from the correlation of coda waves: a derivation based on stationary phase. *Phys. Rev. E*, 69, 046610. [doi:10.1103/PhysRevE.69.046610](https://doi.org/10.1103/PhysRevE.69.046610)
- Stehly, L., Campillo, M., & Shapiro, N. M. (2006). A study of the seismic noise from its long-range correlation properties. *JGR*, 111, B10306. [doi:10.1029/2005JB004237](https://doi.org/10.1029/2005JB004237)
- Tsai, V. C. (2009). On establishing the accuracy of noise tomography travel-time measurements in a realistic medium. *GJI*, 178, 1555–1564. [doi:10.1111/j.1365-246X.2009.04239.x](https://doi.org/10.1111/j.1365-246X.2009.04239.x)
- Tsai, V. C., & Moschetti, M. P. (2010). An explicit relationship between time-domain noise correlation and spatial autocorrelation (SPAC) results. *GJI*, 182, 454–460. [doi:10.1111/j.1365-246X.2010.04633.x](https://doi.org/10.1111/j.1365-246X.2010.04633.x)
- Vantassel, J. P., & Cox, B. R. (2022). SWprocess: a workflow for developing robust estimates of surface wave dispersion uncertainty. *J. Seismol.*, 26, 731–756. [doi:10.1007/s10950-021-10035-y](https://doi.org/10.1007/s10950-021-10035-y)
- Vincenty, T. (1975). Direct and inverse solutions of geodesics on the ellipsoid with application of nested equations. *Survey Review*, 23, 88–93. [doi:10.1179/sre.1975.23.176.88](https://doi.org/10.1179/sre.1975.23.176.88)
- Wang, J., Wu, G., & Chen, X. (2019). Frequency-Bessel transform method for effective imaging of higher-mode Rayleigh dispersion curves from ambient seismic noise data. *JGR Solid Earth*, 124, 3708–3723. [doi:10.1029/2018JB016595](https://doi.org/10.1029/2018JB016595)
- Wapenaar, K. (2004). Retrieving the elastodynamic Green's function of an arbitrary inhomogeneous medium by cross correlation. *Phys. Rev. Lett.*, 93, 254301. [doi:10.1103/PhysRevLett.93.254301](https://doi.org/10.1103/PhysRevLett.93.254301)
- Wapenaar, K., Draganov, D., Snieder, R., Campman, X., & Verdel, A. (2010). Tutorial on seismic interferometry: Part 1 — Basic principles and applications. *Geophysics*, 75, 75A195–75A209. [doi:10.1190/1.3457445](https://doi.org/10.1190/1.3457445)
- Xi, C., Xia, J., Mi, B., Dai, T., Liu, Y., & Ning, L. (2021). Modified frequency–Bessel transform method for dispersion imaging of Rayleigh waves from ambient seismic noise. *GJI*, 225, 1271–1280. [doi:10.1093/gji/ggab008](https://doi.org/10.1093/gji/ggab008)
- Xu, Y., Lebedev, S., Meier, T., Bonadio, R., & Bean, C. J. (2021). Optimized workflows for high-frequency seismic interferometry using dense arrays. *GJI*, 227, 875–897. [doi:10.1093/gji/ggab260](https://doi.org/10.1093/gji/ggab260)
- Yang, X., Bryan, J., Okubo, K., Jiang, C., Clements, T., & Denolle, M. A. (2023). Optimal stacking of noise cross-correlation functions. *GJI*, 232, 1600–1618. [doi:10.1093/gji/ggac410](https://doi.org/10.1093/gji/ggac410)
- Yang, Y., & Ritzwoller, M. H. (2008). Characteristics of ambient seismic noise as a source for surface wave tomography. *Geochem. Geophys. Geosyst.*, 9, Q02008. [doi:10.1029/2007GC001814](https://doi.org/10.1029/2007GC001814)
- Yao, H., van der Hilst, R. D., & de Hoop, M. V. (2006). Surface-wave array tomography in SE Tibet from ambient seismic noise and two-station analysis — I. Phase velocity maps. *GJI*, 166, 732–744. [doi:10.1111/j.1365-246X.2006.03028.x](https://doi.org/10.1111/j.1365-246X.2006.03028.x)
