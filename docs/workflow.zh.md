# 处理流程

中文 | [English](workflow.md)

下图概括了 `lant` 从垂直分量连续记录到三维横波速度模型及棋盘分辨率检验的完整处理流程。

![local_ANT 处理流程](figures/workflow.zh.svg)

每一步作为独立命令运行（`lant clean`、`lant cc`、`lant disp`、`lant inv`、`lant lcurve`、`lant checker`），并在 `output_dir` 下写出各自的结果目录：

- `params.yaml`：该步实际使用的设置，以及 `lant` 自动推导的参数及其规则。
- `log.txt`：运行过程中的全部打印信息，末尾为关键汇总数字。
- `data/`：供下一步使用的结果数据（大数组用 HDF5，表格用 CSV；`4_inv/data/dsurftomo/` 为 DSurfTomo 格式工程）。
- `figures/`：进入下一步前需要检查的图件（检查要点见[教程](tutorial.zh.md)）。

如需从源文件重新生成 `figures/workflow.svg` 与 `figures/workflow.zh.svg`：

```bash
python docs/figures/make_workflow.py
```
