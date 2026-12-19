"""Generate bilingual workflow diagrams (docs/figures/workflow.svg and workflow.zh.svg).

python docs/figures/make_workflow.py
"""

import html
import os

HERE = os.path.dirname(os.path.abspath(__file__))

W, H = 1120, 924
CARD_X, CARD_W = 20, 862
COL1_W = 162
COL2_W = 340
COL3_W = CARD_W - COL1_W - COL2_W  # 360
SIDE_X = CARD_X + CARD_W + 18  # 900
SIDE_W = W - SIDE_X - 20  # 200

FONT_SANS = "Noto Sans CJK SC, Microsoft YaHei, Segoe UI, Helvetica, Arial, sans-serif"
FONT_MONO = "DejaVu Sans Mono, Menlo, Consolas, monospace"


def esc(text):
    return html.escape(text, quote=True)


def render_text_lines(lines, x, y0, dy, size=11.5, fill="#1f2328", weight="normal", mono=False, anchor="start"):
    fam = FONT_MONO if mono else FONT_SANS
    out = []
    for i, line in enumerate(lines):
        y = y0 + i * dy
        out.append(
            f'<text x="{x}" y="{y}" font-family="{esc(fam)}" font-size="{size}" '
            f'font-weight="{weight}" fill="{fill}" text-anchor="{anchor}">{esc(line)}</text>'
        )
    return "\n".join(out)


def render_rich_line(parts, x, y, size=11.0, fill="#1f2328", anchor="start"):
    """parts: list of (text, is_mono, weight, color)."""
    tspans = []
    for text, is_mono, weight, color in parts:
        fam = FONT_MONO if is_mono else FONT_SANS
        c = color or fill
        tspans.append(f'<tspan font-family="{esc(fam)}" font-weight="{weight}" fill="{c}">{esc(text)}</tspan>')
    return f'<text x="{x}" y="{y}" font-size="{size}" text-anchor="{anchor}">{"".join(tspans)}</text>'


def stage_card(y, h, accent, bg_tint, step_num, cmd, outdir, ops_title, ops_lines, io_items):
    parts = [
        f'<rect x="{CARD_X}" y="{y}" width="{CARD_W}" height="{h}" rx="8" fill="#ffffff" stroke="#d0d7de" stroke-width="1.2"/>',
        f'<path d="M {CARD_X + 8} {y} H {CARD_X + COL1_W} V {y + h} H {CARD_X + 8} '
        f'A 8 8 0 0 1 {CARD_X} {y + h - 8} V {y + 8} A 8 8 0 0 1 {CARD_X + 8} {y} Z" fill="{bg_tint}"/>',
        f'<rect x="{CARD_X}" y="{y}" width="5" height="{h}" rx="2.5" fill="{accent}"/>',
        f'<line x1="{CARD_X + COL1_W}" y1="{y}" x2="{CARD_X + COL1_W}" y2="{y + h}" stroke="#d8dee4" stroke-width="1"/>',
        f'<line x1="{CARD_X + COL1_W + COL2_W}" y1="{y}" x2="{CARD_X + COL1_W + COL2_W}" y2="{y + h}" stroke="#eaeef2" stroke-width="1"/>',
        # Column 1: Step badge, command, output dir
        f'<rect x="{CARD_X + 14}" y="{y + 12}" width="22" height="18" rx="4" fill="{accent}"/>',
        f'<text x="{CARD_X + 25}" y="{y + 25}" font-family="{esc(FONT_SANS)}" font-size="11" '
        f'font-weight="700" fill="#ffffff" text-anchor="middle">{step_num}</text>',
        f'<text x="{CARD_X + 42}" y="{y + 25}" font-family="{esc(FONT_MONO)}" font-size="13" '
        f'font-weight="700" fill="#1f2328">{esc(cmd)}</text>',
        f'<rect x="{CARD_X + 14}" y="{y + 38}" width="{COL1_W - 26}" height="21" rx="4" fill="#ffffff" stroke="{accent}" stroke-opacity="0.4" stroke-width="1"/>',
        f'<text x="{CARD_X + 21}" y="{y + 52}" font-family="{esc(FONT_MONO)}" font-size="11" fill="{accent}" font-weight="600">{esc(outdir)}</text>',
        # Column 2: Main operations
        f'<text x="{CARD_X + COL1_W + 12}" y="{y + 22}" font-family="{esc(FONT_SANS)}" font-size="11.5" font-weight="700" fill="{accent}">{esc(ops_title)}</text>',
        render_text_lines(ops_lines, CARD_X + COL1_W + 12, y + 40, 16, size=11.0, fill="#24292f"),
    ]
    # Column 3: Outputs, Check Figures, Key Parameters (two aligned <text> columns, no <tspan>)
    x3 = CARD_X + COL1_W + COL2_W + 12
    x3_val = x3 + 56
    yy = y + 21
    for label, text, is_mono in io_items:
        if label:
            parts.append(
                f'<text x="{x3}" y="{yy}" font-family="{esc(FONT_SANS)}" font-size="10.5" '
                f'font-weight="700" fill="#57606a">{esc(label)}</text>'
            )
        fam = FONT_MONO if is_mono else FONT_SANS
        parts.append(
            f'<text x="{x3_val}" y="{yy}" font-family="{esc(fam)}" font-size="10.2" fill="#1f2328">{esc(text)}</text>'
        )
        yy += 16
    return "\n".join(parts)


def down_arrow(x, y1, y2, color="#6e7781"):
    return (
        f'<line x1="{x}" y1="{y1}" x2="{x}" y2="{y2 - 5}" stroke="{color}" stroke-width="1.6"/>'
        f'<polygon points="{x - 4.5},{y2 - 6} {x + 4.5},{y2 - 6} {x},{y2}" fill="{color}"/>'
    )


def build_svg(lang):
    zh = lang == "zh"
    title = (
        "local_ANT (lant) 处理流程：从连续记录到三维 Vs 模型"
        if zh
        else "local_ANT (lant) Workflow: From Continuous Records to a 3-D Vs Model"
    )
    subtitle = (
        "每步依次运行；写出 params.yaml（参数与推导规则）、log.txt、data/ 与待检查图件 figures/"
        if zh
        else "Run steps sequentially; each writes params.yaml (settings + derived rules), log.txt, data/ and figures/ to inspect"
    )

    # Top bar: Inputs -> lant init
    in_title = "输入数据" if zh else "Inputs"
    in_lines = (
        [
            "• 垂直分量连续记录（ObsPy 可读格式）",
            "• 台站表（或 StationXML）+ 预期相速度范围",
            "• 可选：仪器响应文件（StationXML / RESP）",
        ]
        if zh
        else [
            "• Vertical continuous records (ObsPy-readable)",
            "• Station table (or StationXML) + --velocity SLOW FAST",
            "• Optional: instrument response (StationXML / RESP)",
        ]
    )
    init_title = "lant init  →  config.yaml"
    init_lines = (
        [
            "扫描记录头信息，按台阵几何与采样率给出建议值：",
            "clean.fs_hz, cc.fmin_hz/fmax_hz, maxlag_s,",
            "segment_s, substack_hours, start_date/end_date",
        ]
        if zh
        else [
            "Scans headers; suggests values & rules from array:",
            "clean.fs_hz, cc.fmin_hz/fmax_hz, maxlag_s,",
            "segment_s, substack_hours, start_date/end_date",
        ]
    )

    cards = [
        dict(
            y=156,
            h=106,
            accent="#0969da",
            bg="#f0f6ff",
            num="1",
            cmd="lant clean",
            outdir="1_clean/",
            ops_title="预处理" if zh else "Pre-processing",
            ops_lines=(
                [
                    "按台站切分为 UTC 日；去中位数；",
                    "可选去仪器响应（cc 频带平坦预滤波）；",
                    "抗混叠低通滤波并降采样至 clean.fs_hz",
                ]
                if zh
                else [
                    "Cut records into UTC station-days; remove median;",
                    "Remove instrument response if given (flat over cc band);",
                    "Anti-alias low-pass filter and decimate to clean.fs_hz",
                ]
            ),
            io=(
                [
                    ("输出:", "days/*.h5, stations_used.csv", True),
                    ("", "availability.csv, record_index.csv", True),
                    ("检查图:", "stations.png, availability.png", True),
                    ("关键参数:", "clean.fs_hz, data.channel,", True),
                    ("", "data.response, start/end_date", True),
                ]
                if zh
                else [
                    ("Data:", "days/*.h5, stations_used.csv", True),
                    ("", "availability.csv, record_index.csv", True),
                    ("Figs:", "stations.png, availability.png", True),
                    ("Params:", "clean.fs_hz, data.channel,", True),
                    ("", "data.response, start/end_date", True),
                ]
            ),
        ),
        dict(
            y=282,
            h=120,
            accent="#1a7f37",
            bg="#f0fff4",
            num="2",
            cmd="lant cc",
            outdir="2_cc/",
            ops_title="互相关与叠加" if zh else "Cross-correlation & Stack",
            ops_lines=(
                [
                    "分段（Welch 重叠）；剔除缺数段及去趋势峰值",
                    "超 max_over_std × 日段中位 RMS 的脉冲段；",
                    "可选窄带陷波；11 频点滑动平均谱白化；",
                    "全台对互相关；稳健 Huber 或线性叠加",
                ]
                if zh
                else [
                    "Split overlapping segments; reject gaps & spikes",
                    "(detrended peak > max_over_std × day median RMS);",
                    "Optional notch; 11-bin running-mean whitening;",
                    "All-pair correlation; robust Huber or linear stack",
                ]
            ),
            io=(
                [
                    ("输出:", "stack.h5, days/*.h5 (子叠加)", True),
                    ("检查图:", "ccf_sections.png, ccf_time_*.png,", True),
                    ("", "noise_direction.png", True),
                    ("关键参数:", "fmin_hz/fmax_hz, maxlag_s,", True),
                    ("", "segment_s, max_over_std (20),", True),
                    ("", "stack_method, substack_hours", True),
                ]
                if zh
                else [
                    ("Data:", "stack.h5, days/*.h5 (sub-stacks)", True),
                    ("Figs:", "ccf_sections.png, ccf_time_*.png,", True),
                    ("", "noise_direction.png", True),
                    ("Params:", "fmin_hz/fmax_hz, maxlag_s,", True),
                    ("", "segment_s, max_over_std (20),", True),
                    ("", "stack_method, substack_hours", True),
                ]
            ),
        ),
        dict(
            y=422,
            h=136,
            accent="#8250df",
            bg="#f8f5ff",
            num="3",
            cmd="lant disp",
            outdir="3_disp/",
            ops_title="频散曲线提取" if zh else "Dispersion Measurement",
            ops_lines=(
                [
                    "参考曲线（mF-J / F-J 谱、模型或曲线文件）；",
                    "对称分量或较强支；两遍相位匹配分离基阶；",
                    "1-2-5 频点测 U(f) 与 c(f)；相位追踪并在",
                    "隐含群速度偏离实测处截断；",
                    "不等组刀切估计误差与多准则质控",
                ]
                if zh
                else [
                    "Reference curve (mF-J / F-J, 1-D/3-D model, or file);",
                    "Symmetric or stronger branch; two-pass isolation;",
                    "Measure U(f) & c(f) on 1-2-5 grid; phase tracking",
                    "with implied-group-velocity cutoff;",
                    "Unequal-group jackknife errors & quality control",
                ]
            ),
            io=(
                [
                    ("输出:", "dispersion.csv, measurements.h5,", True),
                    ("", "reference.csv, fj.h5", True),
                    ("检查图:", "fj_reference.png (重点检查),", True),
                    ("", "phase_curves.png, group_curves.png,", True),
                    ("", "rejections.png, pair_*.png", True),
                    ("关键参数:", "reference, fj_points, fj_method,", True),
                    ("", "branch, snr_min, max_jackknife_rel", True),
                ]
                if zh
                else [
                    ("Data:", "dispersion.csv, measurements.h5,", True),
                    ("", "reference.csv, fj.h5", True),
                    ("Figs:", "fj_reference.png (key check),", True),
                    ("", "phase_curves.png, group_curves.png,", True),
                    ("", "rejections.png, pair_*.png", True),
                    ("Params:", "reference, fj_points, fj_method,", True),
                    ("", "branch, snr_min, max_jackknife_rel", True),
                ]
            ),
        ),
        dict(
            y=578,
            h=136,
            accent="#bf8700",
            bg="#fffbeb",
            num="4",
            cmd="lant inv",
            outdir="4_inv/",
            ops_title="三维直接反演" if zh else "3-D Direct Inversion",
            ops_lines=(
                [
                    "抽取 1/5 频点并取中位数曲线；一维起始模型",
                    "（Brocher 关系或固定 inv.vp_vs_ratio）；",
                    "三维射线追踪反演（FMM + 深度核，强低速层",
                    "自动退回有限差分 + Huber IRLS +",
                    "深度加权 Occam 正则化与 LSMR 求解）",
                ]
                if zh
                else [
                    "Subsample 1/5 periods & median curve; 1-D starting",
                    "model (Brocher or fixed inv.vp_vs_ratio);",
                    "3-D ray-tracing inversion (FMM + depth kernels with",
                    "FD fallback in strong LVZ + Huber IRLS +",
                    "depth-weighted Occam regularization & LSMR)",
                ]
            ),
            io=(
                [
                    ("输出:", "vs_model.csv, start_model.csv,", True),
                    ("", "residuals.csv, dsurftomo/", True),
                    ("检查图:", "start_model.png, residuals.png,", True),
                    ("", "paths.png, slices.png, sections.png", True),
                    ("关键参数:", "inv.data, inv.weight (0.2),", True),
                    ("", "inv.damping (0.03), grid_km,", True),
                    ("", "depths_km, vp_vs_ratio", True),
                ]
                if zh
                else [
                    ("Data:", "vs_model.csv, start_model.csv,", True),
                    ("", "residuals.csv, dsurftomo/", True),
                    ("Figs:", "start_model.png, residuals.png,", True),
                    ("", "paths.png, slices.png, sections.png", True),
                    ("Params:", "inv.data, inv.weight (0.2),", True),
                    ("", "inv.damping (0.03), grid_km,", True),
                    ("", "depths_km, vp_vs_ratio", True),
                ]
            ),
        ),
        dict(
            y=734,
            h=108,
            accent="#cf222e",
            bg="#fff5f5",
            num="5",
            cmd="lant checker",
            outdir="5_checker_<size>km/",
            ops_title="棋盘分辨率检验" if zh else "Checkerboard Test",
            ops_lines=(
                [
                    "在起始模型上叠加 ±a 正弦棋盘扰动；",
                    "按相同台对正演走时并加数据同级噪声；",
                    "用相同设置反演，按深度计算恢复相关与斜率",
                ]
                if zh
                else [
                    "Add ±a sinusoidal pattern to starting model;",
                    "Forward-trace travel times + data-level noise;",
                    "Invert with same settings; score r & slope per depth",
                ]
            ),
            io=(
                [
                    ("输出:", "model.csv, recovery.csv", True),
                    ("检查图:", "checker.png", True),
                    ("关键参数:", "--size, --flip-depth,", True),
                    ("", "checker.amplitude (0.1),", True),
                    ("", "checker.noise (auto)", True),
                ]
                if zh
                else [
                    ("Data:", "model.csv, recovery.csv", True),
                    ("Figs:", "checker.png", True),
                    ("Params:", "--size, --flip-depth,", True),
                    ("", "checker.amplitude (0.1),", True),
                    ("", "checker.noise (auto)", True),
                ]
            ),
        ),
    ]

    svg_parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        f'<rect x="1" y="1" width="{W - 2}" height="{H - 2}" rx="12" fill="#ffffff" stroke="#d0d7de" stroke-width="1.5"/>',
        # Header
        f'<text x="24" y="32" font-family="{esc(FONT_SANS)}" font-size="16.5" font-weight="700" fill="#1f2328">{esc(title)}</text>',
        f'<text x="24" y="50" font-family="{esc(FONT_SANS)}" font-size="11.5" fill="#57606a">{esc(subtitle)}</text>',
        # Inputs box (left) & lant init box (right)
        '<rect x="20" y="64" width="417" height="72" rx="8" fill="#f6f8fa" stroke="#d0d7de" stroke-width="1.2"/>',
        f'<text x="34" y="83" font-family="{esc(FONT_SANS)}" font-size="12" font-weight="700" fill="#1f2328">{esc(in_title)}</text>',
        render_text_lines(in_lines, 34, 99, 14.5, size=10.5, fill="#24292f"),
        '<line x1="437" y1="100" x2="459" y2="100" stroke="#6e7781" stroke-width="1.6"/>',
        '<polygon points="458,95.5 458,104.5 465,100" fill="#6e7781"/>',
        '<rect x="465" y="64" width="417" height="72" rx="8" fill="#f6f8fa" stroke="#0969da" stroke-opacity="0.5" stroke-width="1.2"/>',
        f'<text x="479" y="83" font-family="{esc(FONT_MONO)}" font-size="12" font-weight="700" fill="#0969da">{esc(init_title)}</text>',
        render_text_lines(init_lines, 479, 99, 14.5, size=10.5, fill="#24292f"),
    ]

    # Down arrow from lant init to Step 1, and between steps
    svg_parts.append(down_arrow(CARD_X + COL1_W // 2, 136, 156))
    for c in cards:
        svg_parts.append(
            stage_card(
                c["y"],
                c["h"],
                c["accent"],
                c["bg"],
                c["num"],
                c["cmd"],
                c["outdir"],
                c["ops_title"],
                c["ops_lines"],
                c["io"],
            )
        )
    for y1, y2 in ((262, 282), (402, 422), (558, 578), (714, 734)):
        svg_parts.append(down_arrow(CARD_X + COL1_W // 2, y1, y2))

    # Side utilities & feedback loops (x = SIDE_X..SIDE_X + SIDE_W)
    # 1. lant export-sac next to Step 2 (y=314..372)
    sac_title = "导出 SAC (可选)" if zh else "Export SAC (opt.)"
    sac_lines = ["lant export-sac", "→ *.sac 文件" if zh else "→ *.sac files"]
    svg_parts.extend(
        [
            f'<line x1="{CARD_X + CARD_W}" y1="342" x2="{SIDE_X - 5}" y2="342" stroke="#1a7f37" stroke-width="1.3" stroke-dasharray="4 3"/>',
            f'<polygon points="{SIDE_X - 6},338 {SIDE_X - 6},346 {SIDE_X},342" fill="#1a7f37"/>',
            f'<rect x="{SIDE_X}" y="314" width="{SIDE_W}" height="56" rx="7" fill="#f6f8fa" stroke="#1a7f37" stroke-opacity="0.5" stroke-width="1.1"/>',
            f'<text x="{SIDE_X + 12}" y="332" font-family="{esc(FONT_SANS)}" font-size="11" font-weight="700" fill="#1a7f37">{esc(sac_title)}</text>',
            render_text_lines(sac_lines, SIDE_X + 12, 348, 14, size=10.5, fill="#24292f", mono=True),
        ]
    )

    # 2. Optional 3-D model reference loop: Step 4 -> Step 3 (dashed, y=490..605)
    ref_title = "三维模型再测 (可选一次)" if zh else "3-D Reference (once, opt.)"
    ref_lines = (
        [
            "强横向速度变化时：",
            "disp.reference: model",
            "参考 4_inv/vs_model.csv",
        ]
        if zh
        else [
            "For strong lateral contrast:",
            "disp.reference: model",
            "using 4_inv/vs_model.csv",
        ]
    )
    svg_parts.extend(
        [
            f'<path d="M {CARD_X + CARD_W} 602 H {SIDE_X + 16} V 538" fill="none" stroke="#8250df" stroke-width="1.4" stroke-dasharray="4 3"/>',
            f'<rect x="{SIDE_X}" y="468" width="{SIDE_W}" height="70" rx="7" fill="#f8f5ff" stroke="#8250df" stroke-opacity="0.6" stroke-width="1.1"/>',
            f'<text x="{SIDE_X + 10}" y="486" font-family="{esc(FONT_SANS)}" font-size="10.8" font-weight="700" fill="#8250df">{esc(ref_title)}</text>',
            render_text_lines(ref_lines, SIDE_X + 10, 502, 14, size=10.0, fill="#24292f"),
            f'<path d="M {SIDE_X} 492 H {CARD_X + CARD_W + 6}" fill="none" stroke="#8250df" stroke-width="1.4" stroke-dasharray="4 3"/>',
            f'<polygon points="{CARD_X + CARD_W + 7},488 {CARD_X + CARD_W + 7},496 {CARD_X + CARD_W + 1},492" fill="#8250df"/>',
        ]
    )

    # 3. lant lcurve loop next to Step 4 (solid, y=624..714)
    lc_title = "选平滑权重" if zh else "Tune inv.weight"
    lc_lines = (
        [
            "lant lcurve → 5_lcurve/",
            "看 lcurve.png 拐角",
            "更新 inv.weight 再反演",
        ]
        if zh
        else [
            "lant lcurve → 5_lcurve/",
            "pick corner of lcurve.png",
            "set inv.weight & rerun inv",
        ]
    )
    svg_parts.extend(
        [
            f'<line x1="{CARD_X + CARD_W}" y1="644" x2="{SIDE_X - 5}" y2="644" stroke="#bf8700" stroke-width="1.5"/>',
            f'<polygon points="{SIDE_X - 6},640 {SIDE_X - 6},648 {SIDE_X},644" fill="#bf8700"/>',
            f'<rect x="{SIDE_X}" y="622" width="{SIDE_W}" height="74" rx="7" fill="#fffbeb" stroke="#bf8700" stroke-opacity="0.7" stroke-width="1.2"/>',
            f'<text x="{SIDE_X + 10}" y="640" font-family="{esc(FONT_SANS)}" font-size="11" font-weight="700" fill="#9a6700">{esc(lc_title)}</text>',
            render_text_lines(lc_lines, SIDE_X + 10, 656, 14.5, size=10.2, fill="#24292f"),
            f'<path d="M {SIDE_X} 682 H {CARD_X + CARD_W + 6}" fill="none" stroke="#bf8700" stroke-width="1.5"/>',
            f'<polygon points="{CARD_X + CARD_W + 7},678 {CARD_X + CARD_W + 7},686 {CARD_X + CARD_W + 1},682" fill="#bf8700"/>',
        ]
    )

    # Footer bar
    footer = (
        "可追溯输出结构：OUT/<步骤>/ 下均保存 params.yaml（所用设置及 lant 推导规则）、log.txt（完整日志与汇总）、data/（HDF5/CSV）与 figures/（检查图件）"
        if zh
        else "Provenance layout: every OUT/<step>/ saves params.yaml (settings + derived rules), log.txt (full log + summary), data/ (HDF5/CSV) and figures/"
    )
    svg_parts.extend(
        [
            f'<rect x="20" y="860" width="{W - 40}" height="42" rx="7" fill="#f6f8fa" stroke="#d0d7de" stroke-width="1"/>',
            f'<text x="{W // 2}" y="885" font-family="{esc(FONT_SANS)}" font-size="11" fill="#57606a" text-anchor="middle">{esc(footer)}</text>',
            "</svg>",
        ]
    )
    return "\n".join(svg_parts) + "\n"


def main():
    for lang, fname in (("en", "workflow.svg"), ("zh", "workflow.zh.svg")):
        path = os.path.join(HERE, fname)
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(build_svg(lang))
        print("wrote:", path)


if __name__ == "__main__":
    main()
