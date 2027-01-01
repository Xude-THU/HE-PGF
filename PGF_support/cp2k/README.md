# CP2K single point and clean-site descriptors

本目录仅保留一份 CP2K 单点模板。解压后可从随包的中间数据独立算出 58 项候选描述符及冻结模型使用的 31 项。原 Excel 只在最后核对时读取。输入描述符全部来自吸附前的洁净基底，优化后的 H 位置用于确定对应的洁净原子。

## 一、直接复算

建议使用 Python 3.12。在本目录打开终端，首次安装依赖，随后运行脚本。Windows 已安装依赖时可以双击 run_descriptors.bat。

```text
python -m pip install -r requirements.txt
python extract.py
```

如在完整的 PGF_support 压缩包内使用，运行 `python extract.py --check` 可同时核对之前三份工作簿。也可以在单独解压后运行 `python compare.py --model "路径/PGF_support/model"`。路径可替换成原 model 文件夹的位置。程序不写入 Excel，不修改冻结模型。

| results 文件 | 原 Excel 的对应内容 |
|---|---|
| Train.csv | Training 的 Train，236 行 × 31 项 |
| Additional.csv | Training 的 Additional，236 行 × 27 项 |
| Test.csv | Validation 的 Test，27 行 × 31 项 |
| Known.csv | Validation 的 Known，2 行 × 31 项 |
| Sites.csv | Prediction 的 Sites，2,026 行 × 31 项 |
| Areas.csv | Prediction 的 Areas，五个体系的投影面积与位点数 |
| all_atoms.csv | 34 个洁净基底的全部 3,657 个原子、候选标志和 58 项特征 |
| image_map.csv | 每个波函数计算原子与洁净原胞原子之间的映射 |
| spectral_checks.csv | 各基底费米能级、分子轨道数量、Molden 哈希与 Multiwfn 核对误差 |
| comparison.csv | 启用核对时输出各列误差，容许绝对差为 10⁻⁸ |

前五张表使用 Excel 的原列名和原顺序。训练和验证构型用 No 与 Site 联合定位。训练集中 (C-B-O)1_C022 有两个构型，保留两行。DFT_eV 是目标值，不属于描述符。若只需用于绘图或核对，直接在 Excel 或 Origin 打开 CSV 即可。

## 二、怎样使用唯一的单点模板

single_point.inp 取自 HE_PGF_C060 的实际单点文件 HEC_H_C60.inp，保留原有有效指令，去掉整行注释、行尾注释及空行。它包含完整原子坐标，可用于核查格式。该例为吸附体系的 revPBE-D3(BJ) 能量计算，XY 周期，Γ 点，电荷 0，多重度 2。使用 CP2K 环境中的 BASIS_MOLOPT_UZH、POTENTIAL_UZH 和 dftd3.dat。

换结构时更新 PROJECT、CELL、COORD，并根据实际电子数与自旋态核对 CHARGE 和 MULTIPLICITY。28 个小胞的能量单点原来在 DFT 段使用 MONKHORST-PACK 5 5 1 的 KPOINTS 设置。计算吸附能时保证基底与其吸附体使用一致的设置。

```text
python read_energy.py clean.out slab_H.out H2.out
```

此脚本分别读取洁净基底、吸附结构以及 H₂ 的收敛能量。允许使用已完成几何优化的 H₂ 终态。采用存档约定 E₀ = E_total − 0.5 E_electronic_entropic（Ha），ΔG_H* = 27.211386245988 × [E₀(slab+H) − E₀(slab) − E₀(H₂)/2] + 0.24 eV。检查示例 HE_PGF_C060 的 ΔG_H* 为 −0.1122156588 eV。

**能量单点与描述符的输出要求不同。** 只替换单点模板里的坐标无法产生训练时使用的全部电荷、态密度数据。本研究还使用了下列洁净基底计算。随包附原始输出的必要节选及数值中间量，常规复算不必重新运行 CP2K。

| 用途 | 原计算设置及需保留的文件 |
|---|---|
| 电荷、自旋 | PBE，XYZ 周期，Z 向表面偶极修正。小胞 5 × 5 × 1，真空方向晶胞长度 30 Å，大胞 Γ 点、40 Å。保留含 Mulliken Population Analysis 和 Hirshfeld Charges 的 .out。REPEAT 采用 RESP 的 USE_REPEAT_METHOD T 与球面取样，保留 .resp 或已转换的 .chg |
| 轨道投影 | PBE，XY 周期，Γ 点。小胞沿 A、B 各扩 4 倍，C 长度 15 Å，大胞 1 × 1，C 长度 30 Å。保留双自旋 Fermi Energy [eV]、轨道数和电子数所在的 .out，以及 MO_MOLDEN 导出的 .molden，NDIGITS 9 |
| 几何与编号 | cells.csv 保存每套晶胞，coordinates.csv.gz 保存原胞与轨道计算的 CP2K 顺序和坐标。samples.csv 仅存构型编号与终态映射，systems.csv 对应历史命名 |

## 三、从原始输出完整复算

安装 Multiwfn，将可执行程序加入 PATH 或用 --multiwfn 指定路径。命令行菜单按本次实际使用的 Multiwfn 2026.12.3 测试。建议串行执行并保留足够的可用内存。约 14 GB 的波函数文件另存，未随包分发。本机原有目录布局可直接用下面的命令，其中三个目录分别对应 PBED、HEC 和多元素组合对比。示例适用于 Windows PowerShell。

```powershell
python extract.py --archive "$HOME/Desktop/PBED" "<HEC_DIR>" "<MULTI_DIR>" --check
```

脚本会依次调用 Multiwfn，解析 CP2K 输出并重建投影中间量至 work/spectral。输入完全未变时，中断后可加 --resume 继续。只使用独立压缩包时去掉 --check。已跑完的中间量可用 `python extract.py --spectral work/spectral` 重新处理。

其他电脑可按以下方式整理。将 34 套 PDOS 用的 .out 和 -MOS-1_0.molden 置于 raw/pdos，文件名前缀取 systems.csv 的 pdos 列。将电荷单点日志与 REPEAT 结果置于 raw/charge。日志使用 Base.out，REPEAT 使用 Base.chg 或 Base.resp，Base 取 systems.csv 中相应的值。也支持原有的 WF.out、-RESP_CHARGES.resp、resp-RESP_CHARGES.resp 和 HEC5 前缀。每种输入仅放一份。运行 `python extract.py --raw raw`。

仅核对一份波函数时可运行 `python spectra.py --pbed "路径" --only HE_PGF`。--exported 使用已有的 Multiwfn 分自旋 alpha 和 beta 曲线核对总态和 p 态。--skip-multiwfn 只执行 Python 投影。默认完整模式另外核对指定原子的 p_z 和总投影。不同 Multiwfn 版本若改变菜单，先检查 spectra.py 中 check_multiwfn 的输入序列。

## 四、计算方法与复现边界

- local_features.py 按元素、原子编号、坐标及晶胞长度核对电荷。采用周期最短距离，成键门槛为 0.30 Å < d ≤ 1.20(rᵢ+rⱼ)。距离衰减项为 exp(−d/2 Å)，无对应元素时取零。高度相对于碳原子 z 坐标中位数。邻域电荷取直接邻居的均值和总体标准差。完整定义与最终入模顺序见 descriptors.csv。
- spectra.py 从 CP2K Molden 读取轨道系数，按 SCPA 对每条分子轨道的系数平方归一。分别累加原子总投影、p 投影与全局 p_z 投影。α、β 能量分别相对各自费米能级平移，高斯半峰全宽 0.5 eV。窗口积分通过高斯累积分布之差求得。Multiwfn 图线仅用于独立复核，原绘图缩放系数 0.1 不进入描述符。
- intermediate/spectral 下的数据由原始波函数计算，含各副本的费米能处强度、四个窗口积分以及占据能量矩 M₀、M₁。extract.py 先逐原子算 M₁/M₀，再对 16 个等价副本取平均。intermediate/charge 包含电荷日志相关段落和 REPEAT 电荷。离线运行复用这些中间量，完整模式重新读取波函数与原始日志。
- 大基底候选限 C、B、N、O、S，去掉已直接与 H 成键的原子。O 仅保留直接邻居全为杂原子的位点。LE 用于训练和原子档案，不进入五体系分布。
- 本脚本对应现有 34 个基底和指定的 CP2K Molden 基组布局。更换基底或基组时要更新坐标、映射、基组壳层和样本定义。脚本检查元素次序、Molden 坐标、电子数和归一化，避免静默错配。

## Reproduction guide

From this directory, install the packages in requirements.txt and run `python extract.py`. The archived charge excerpts, REPEAT files, geometry tables and per-image spectral integrals suffice for this step. The script computes 58 candidate features for each clean atom and exports the 31 model features for the archived training, test, control and screening sites. To check the full package against its three original workbooks, add `--check`. Only compare.py reads those workbooks. The site identities and original terminal-site assignments are held fixed.

For raw wavefunctions, run `python extract.py --raw raw --multiwfn PATH_TO_EXECUTABLE`. Under raw/pdos, supply the double-spin CP2K logs and Molden files named using the pdos identifiers in systems.csv. Under raw/charge, supply the corresponding charge logs and .chg or .resp files named using the Base identifiers. Python evaluates normalized squared orbital coefficients, applies Gaussian broadening with 0.5 eV FWHM and calculates spin-summed window integrals. Multiwfn supplies independent checks of the total and p-projected DOS and one atom's total and global p_z projections in each system. Peak-normalized deviations are recorded in spectral_checks.csv. Wavefunction files and the Multiwfn binary are external to this package.

single_point.inp is the unannotated HE_PGF_C060 adsorption-energy input. Adapt the project, cell, coordinates, charge and spin multiplicity to each case. The small-slab energy calculations used a 5 × 5 × 1 Monkhorst–Pack mesh. The energy template alone does not generate the separate PBE wavefunction and charge datasets. The signed free-energy label can be recovered from `python read_energy.py clean.out slab_H.out H2.out`.
