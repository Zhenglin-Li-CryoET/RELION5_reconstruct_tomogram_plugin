# 在 RELION 5 GUI 中用 IMOD 重构 tomogram

在 RELION GUI 的 **External** 作业中读取已对齐的 tilt-series STAR，默认用 IMOD 的 `ctfphaseflip` 做 CTF 相位校正、用 `mtffilter` 做剂量加权，再用 `tilt` 执行加权反投影（WBP），并把生成的 `tomograms.star` 注册为 RELION 重构输出。默认向 IMOD 传入 **`Radial 0.5 0`**，对应 Etomo 的标准 Gaussian cutoff 0.5 和 falloff 0。频率单位为 cycles/pixel。

适用目标为 Linux 集群上的 `relion/5.0_20260113` 和 `imod/5.0.2_cuda12`。使用现有 module 安装，不需要修改 RELION 的安装目录或重新编译。

## 安装

在登录节点上，把仓库放在 GUI 与计算节点均可访问的共享目录。使用 Conda 创建插件的 Python 环境，RELION 和 IMOD 继续由集群 module 提供。

```bash
git clone https://github.com/Zhenglin-Li-CryoET/RELION5_reconstruct_tomogram_plugin.git
cd RELION5_reconstruct_tomogram_plugin
conda env create -f environment.yml
conda activate relion-imod
./relion_imod_reconstruct --help
```

启动 GUI 前加载你们的 module；如果通过队列提交，计算节点上的作业环境也需要继承这些 module。队列环境没有继承时，在现有的 RELION 队列脚本中加载它们。

```bash
module load relion/5.0_20260113 imod/5.0.2_cuda12
command -v tilt ctfphaseflip mtffilter
```

从已激活 `relion-imod` 的终端启动 GUI。队列脚本若不继承 Conda 环境，请在执行插件前激活它，或将 `RELION_IMOD_PYTHON` 设为该环境中 `bin/python` 的绝对路径。

## 在 GUI 中运行

1. 从 RELION 项目根目录启动常用的 tomography GUI。完成 tilt-series alignment 后，选择 **External**。
2. 在 **External executable** 中填入共享目录下 `relion_imod_reconstruct` 的绝对路径。其他 External 输入选择框留空。
3. 在 **Running → Additional arguments** 中输入以下参数，将 STAR 路径、尺寸和单倾角总曝光剂量改为项目的实际值。RELION 会提供输出目录和线程数。

   ```text
   --t AlignTiltSeries/job010/aligned_tilt_series.star --w 4096 --h 4096 --d 2048 --binned_angpix 7.612 --generate_split_tomograms --dose_per_tilt 3
   ```

   也可用 **ParamN - label / value** 输入带值的参数，例如 label 填 `t`、value 填 STAR 路径。开关参数直接放在 **Additional arguments**。路径含空格时，在 GUI 的命令参数中加引号。

4. 示例中的 `--generate_split_tomograms` 会生成 cryoCARE 去噪输入。只需要完整重构体时，省略该参数。它从同一组倾斜角各自重构 even 和 odd 电影帧，对应 STAR 的 `rlnMicrographNameEven` 和 `rlnMicrographNameOdd`。这两列须在 Motion correction 开启去噪输入并完成倾斜序列对齐后可用。有意用交替 tilt 行拆分时，额外加 `--split_by_tilt`。两种拆分的噪声和角度覆盖条件不同。
5. 例如在 **Running → Number of threads** 填 `8`，并在队列中为同一个任务申请 8 个 CPU。RELION 会自动传入 `--j 8`，附加参数中无需重复填写。插件并行准备对齐堆栈中的投影，并为 IMOD `tilt` 设置相同的线程请求。日志中的 `Preparing … with … worker(s)` 显示对齐堆栈实际使用的工作线程数。IMOD 阶段能用多少线程取决于安装版本，磁盘 I/O 也会影响总耗时。tomogram 和两个 half 仍依次处理。完成后在下游 **Denoise tomograms** 或其他作业中选择 `External/jobNNN/tomograms.star`。输入 STAR 经 External 的附加参数传入，因此 GUI 不会为上游输入绘制依赖边；下游输出由 `RELION_OUTPUT_NODES.star` 注册。

| 用途 | 参数 |
| --- | --- |
| 从 optimisation set 取 tomograms STAR | 用 `--i path/optimisation_set.star` 替代 `--t` |
| 只重构一个 tomogram | `--tn TOMO_NAME` |
| 设置未分箱 X/Y/Z 尺寸 | `--w`、`--h`、`--d`，默认 4096 × 4096 × 2048 |
| 设置最终采样 | `--binned_angpix 10` 或 `--bin 4` |
| 平移倾斜角并写入输出 STAR | `--tiltangle_offset 3` |
| 设置未分箱重构原点 | `--x0`、`--y0`、`--z0` |
| 写中心 Z 切片和 | 默认关闭（`--no_proj`）；用 `--do_proj` 开启，并可用 `--centre_proj`、`--thickness_proj` 调整 |
| 跳过输入及参数均匹配的已完成体 | 继续中断或失败的作业时加 `--only_do_unfinished`。作业成功后清理本次输出的 `.complete` 文件 |
| 跳过默认的 IMOD CTF 相位校正 | `--no_ctf`，例如输入图像已相位校正时 |
| 跳过默认的剂量加权 | `--no_dose_weighting`，例如输入投影已做剂量加权时 |
| 指定已知的单倾角曝光剂量 | `--dose_per_tilt 3`，单位 e⁻/Å² |
| 覆盖 Etomo 滤波参数 | `--cutoff 0.5 --falloff 0`，二者均可省略 |

输出包括 `tomograms.star`、`tilt_series/*.star`、`tomograms/*.mrc`，以及指定 `--do_proj` 时的 `projections/*.mrc`。去噪模式写 `_half1` 和 `_half2` 两个体及对应 STAR 字段。临时堆栈放在作业输出目录下。默认预处理时，两份浮点堆栈会短暂并存，请为它们和重构体预留空间。

## 兼容范围

插件实现 External 作业中的 IMOD WBP。标准输入为 RELION 5 的 `data_global` + 每个 tilt series 独立 STAR，几何取自 RELION 的欧拉角和 Å 平移列。图像支持独立 MRC、`index@stack` 和具有逐倾角 STAR 的 MRC 堆栈。它以 RELION 项目根目录为工作目录，并保留输出中其他 STAR 数据字段。旧式 RELION 4 内嵌 STAR / 投影矩阵需先转换到 RELION 5 的欧拉角格式。

## 默认 CTF 相位校正

插件先对输入图像做实空间抗混叠和仿射重采样，再调用 IMOD `ctfphaseflip` 校正对齐堆栈，再做剂量加权和 WBP。开启去噪输出时，even 和 odd 堆栈各自完成这三个步骤。

- 输入 STAR 可以来自 tilt-series alignment 或 CTF refinement。要使用精修的 defocus，请选 CTF refinement 作业生成的 `tomograms.star`。逐倾角 STAR 必须有 `rlnDefocusU` 和 `rlnDefocusV`（Å，正值表示 underfocus）。`data_global` 须有 `rlnVoltage`、`rlnSphericalAberration`、`rlnAmplitudeContrast` 和 `rlnTomoHand`。插件使用对齐堆栈的实际采样并换算为 nm。
- 当前实现对每张投影使用 U/V 平均 defocus，由 IMOD 沿垂直倾斜轴的方向分条处理离焦变化。它忽略像散方向及 X tilt 引起的沿轴离焦梯度，使用当前重构的 Y tilt、RELION handedness 和 defocus slope。非零 phase-plate shift 和无效或缺失的必需 CTF 参数会使作业报错。
- 该流程只校正相位，不做振幅反卷积。如果输入投影已经翻转过，或想把相位校正交给 IsoNet2，请在 GUI 的 **Additional arguments** 加 `--no_ctf` 来跳过本步骤。
- 将默认流程生成的 tomogram 用于 IsoNet2 时，在 `refine` 和使用同批图像的 `predict` 中设 `--isCTFflipped True`。如果用 `--no_ctf` 且输入投影也未翻转，则使用 `--isCTFflipped False`。

## 默认剂量加权

插件在调用 `tilt` 前，通过支持剂量加权的 IMOD `mtffilter` 按投影累计曝光衰减高频。它从逐倾角 STAR 读 `rlnMicrographPreExposure`（该次曝光前的累计剂量，单位 e⁻/Å²），并按堆栈顺序传入 IMOD。Dose-symmetric 或按倾角重新排序的堆栈保留每张投影原来的累计剂量。两半重构使用相同的物理照射历史，even/odd 拆分不会将累计剂量除以二。

- 单次倾角曝光剂量依次使用显式的 `--dose_per_tilt`、RELION 的每帧剂量 `rlnMicrographDoseRate` 乘以逐倾角电影帧数 `rlnTomoTiltMovieFrameCount`、全局 STAR 中的 `rlnTomoImportFractionalDose`。缺少这些信息时，默认使用 **3 e⁻/Å²**，并在日志中注明。GUI 示例显式填写 `--dose_per_tilt 3`；如果实际采集剂量不同，换成记录的值。每张图的累计剂量仍读自 STAR，累计剂量缺失、无效或全部相同时作业会报错。
- IMOD 此模式支持 200 和 300 kV，从全局 STAR 的 `rlnVoltage` 读取。采样使用对齐堆栈的实际像素尺寸。
- 已做过剂量加权的输入应加 `--no_dose_weighting`，避免重复衰减。校正后的临时堆栈只用于本次重构。输出的逐倾角 STAR 仍引用原始投影。

RELION 原生 **Reconstruct tomograms** 作业提供 Fourier inversion、CTF/Wiener 重构和 MPI。

## 验证与排错

```bash
conda activate relion-imod
python -m unittest discover -s tests -v
```

测试分三层。

- **坐标公式**。用 RELION 5.0.1 的投影矩阵和 IMOD `tilt` 源码中的投影与输出轴转换公式，对照 3,240 个投影坐标。覆盖非零 X tilt、正负 Y tilt、Z rotation、Å 平移、奇偶尺寸、整数和非整数 binning、非零 XYZ 原点以及正负 tilt angle offset。当前最大误差为 `2.84e-14` 个输入像素。
- **作业接口**。用模拟 `tilt` 检查传入的 X/Y 角文件、滤波参数、两半输出、STAR 注册、中止和续跑。Tilt angle offset 只加到 Y tilt，同时写入对应的输出 STAR。
- **实际可执行文件对照**。加载两个目标 module 后执行同一测试命令。测试会让原生 RELION 和 IMOD 路径重构完全相同的合成倾斜序列，比较体尺寸、XYZ 轴顺序、体素采样、STAR 中的倾角和平移，以及偏心点的 XYZ 峰值坐标。峰值允许相差 1 个输出体素，以容纳两种算法的插值与滤波差异。真实 IMOD 测试也会检查去噪两半的输出、STAR 注册和续跑。

几何一致性与体素强度是两项独立检查。IMOD 使用其 WBP 径向滤波，插件的对齐重采样也与 RELION 的低通重采样不同，因此逐体素灰度不应作为坐标一致性的判据。建议在目标集群先跑实际对照，再用一个小型已对齐 tilt series 在 GUI 中试跑。

- 缺少 `tilt` 时，检查计算节点而非仅登录节点上的 module。
- 作业失败时，先查看 External 作业目录中的 `run.err` 和 `run.out`。
### 已验证的版本

云端通过 Conda 安装了 Bioconda RELION 包 `5.1.1-he832cf0_1`，实际可执行文件报告 RELION 5.1.0。IMOD 使用公开源码镜像的 4.8.39 CPU `tilt` 和 `ctfphaseflip`（提交 `499d656`）。剂量加权使用从 IMOD 4.11.25 源码镜像构建的 `mtffilter`（提交 `2435301`）。此组合下 11 项测试全部通过，包括 3 组关闭预处理的双重构对照、真实 IMOD 相位翻转、剂量加权和两半重构。目标集群的 `relion/5.0_20260113`、`imod/5.0.2_cuda12` 以及 GUI 和队列仍需在集群上验证。
