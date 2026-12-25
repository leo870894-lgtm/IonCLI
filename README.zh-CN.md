# IonCLI · 离子自扩散分析

[English](README.md) · [方法与公开轨迹对照](docs/validation.md) · [接口说明](docs/cli.md) · [更新记录](CHANGELOG.md)

**0.2.0 科研预览版**　输入分子动力学轨迹，检查单位、周期跨界和拟合窗口，输出一行 JSON。科学判断有冲突时，保留诊断记录并暂缓报告扩散系数。需要 Python 3.10 以上及 NumPy，无需模型密钥。

## 本地运行

在包含 `pyproject.toml` 的目录中执行以下命令。建议使用虚拟环境。

```powershell
python -m pip install .
ioncli demo
```

内置合成轨迹的 α 约为 0.996，D 约为 9.99 × 10⁻⁷ cm²/s，状态为 `provisional`。如果本地已有 NumPy，也可以将命令中的 `ioncli` 替换成 `python ioncli.py`，直接从源码运行。

## 先试一次时间冲突

```powershell
$r = ioncli diffusion examples/demo.npy --metadata examples/demo.meta.json --frame-dt "1 ps" | ConvertFrom-Json
$r
ioncli inspect $r.run --field timing
```

示例用每步 2 fs、每 50 步存一帧演示原始的 0.1 ps 保存间隔。上面的命令故意填入 1 ps，预期返回 `FRAME_DT_CONFLICT`、空 D 和退出码 2。换成 100 fs 后再试。

```powershell
$r = ioncli diffusion examples/demo.npy --metadata examples/demo.meta.json --frame-dt "100 fs" | ConvertFrom-Json
ioncli inspect $r.run --field diagnostics
ioncli inspect $r.run --field curve
```

## 输入自己的数据

- 固定晶胞 XDATCAR，可读取 gzip 压缩文件。需要元素标签、单个正缩放因子和连续编号的 Direct 帧。帧间隔由用户或模拟记录提供。
- NPY 为已选定粒子的三维笛卡尔坐标，形状为 `(帧数, 粒子数, 3)`，粒子顺序固定。长度单位支持 Å 和 nm。若为包裹坐标，提供同单位的盒长或元数据中的固定晶胞矩阵。

```powershell
ioncli diffusion XDATCAR --format xdatcar --species Li --frame-dt "100 fs"
ioncli diffusion ions.npy --length-unit nm --coordinates wrapped --box 3 3 3 --frame-dt "0.1 ps"
```

时间必须是**相邻保存帧之间的间隔**。选择 `wrapped` 时，程序按相邻帧的分数位移展开，要求固定、近正交晶胞和足够密的采样。无法识别两次采样之间跨越整个晶胞而未留下可见痕迹的情况。

## 读懂结果

| 状态 | 退出码 | 含义 |
|---|---:|---|
| provisional | 0 | 暂定值，需保留单位、拟合区间及警告 |
| needs_review | 0 | 指数和直线拟合有分歧，或斜率对窗口敏感，暂不报告 D |
| rejected | 0 | 当前规则下不支持报告 D |
| needs_input | 2 | 需要补充或核对输入声明 |
| error | 1 | 文件、数据结构、导出或证据校验失败 |

默认记录保存在当前目录的 `runs/` 中。`--runs DIR` 可指定存储根目录，查询时需使用同一目录。`--full` 展开完整结果，`--artifact FILE` 仅另存到新文件。旧的 `python ioncli.py examples/demo.npy --dt-ps 0.1` 调用仍可用，会标明默认假设。完整字段见[接口说明](docs/cli.md)。

## 真实模拟轨迹对照

![钠离子与锂离子的均方位移和拟合窗口](docs/validation.png)

对两份公开模拟轨迹的三个样本，IonCLI 与 GEMDAT 的 126 个 MSD 对照点在本次运行中的最大绝对差约为 8.0 × 10⁻¹⁵ Å²。钠短片段未通过筛查，另外两组需要复核。数值对齐只验证了这些点的计算。筛查阈值为启发式规则，未验证普适性。当前不处理变胞、整体漂移及后验不确定性，不能直接作为发表级科研结论。kinisi 教程复算与主程序分开运行。

[MIT 许可证](LICENSE) · [测试及构建](CONTRIBUTING.md)
