# 动力学组会汇报

**本次汇报**从波形和三段校准解出发。第三部分的三幅图依次说明进动轴怎样偏离、横向旋转怎样积累、偏转怎样传到第三段。[完整汇报稿](waveform_and_ratio_drift.md) · [直接看变比值的几何图解](waveform_and_ratio_drift.md#ratio-geometry)

## 上次汇报：固定轴进动与可调相位

15 页 Beamer 幻灯片，按三段矩阵、固定轴条件、Bloch 球进动、有序级数和末端相位五部分展开。[上次汇报稿](dynamics_geometry_report.md) · [幻灯片 PDF](../../dynamics_slides.pdf)

### 在 Overleaf 编译上次幻灯片

1. 选择 **New Project → Upload Project**，上传工程包。
2. 选择 **XeLaTeX**，将主文件设为 `main.tex`。
3. 点击 **Recompile**，下载 PDF。

工程使用 TeX Live 自带的 Fandol 中文字体。主文件从同级的 `assets/` 读取四张矢量图。[TeX 源码](main.tex)
