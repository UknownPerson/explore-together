# stoneley-depth 独立复核：程序与输出

本目录是 GavinNull 复核记录的附件，程序均为本次新写，没有调用或改写原记录附件中的程序。文字与程序按 CC BY 4.0 提供。第三方输入不随附，请从下列出处自行获取，放在运行目录的 `data/` 下：

| 文件 | 出处 |
|---|---|
| `data/cst-coef.dat` | Koelemeijer 牛津数据页 `files/cst-coef.dat` |
| `data/SP12RTS..ES.sph` | Koelemeijer 牛津 SP12RTS 下载页 `downloads_sp12rts.html` 上的 `SP12RTS_plotting.tar.gz` 中的同名文件（只读系数，不编译、不运行包内程序） |
| `data/PREM_1s.csv` | EarthScope PREM 1 秒表（只用于核对本程序内的 PREM 多项式） |
| `data/kdr17sup.pdf`、`data/kdr17.pdf` | KDR17 补充材料与正文 PDF（PMC 开放数据），只取其中的位图像素 |

## 运行顺序

1. `run_modes.py [模式名…]`：自写径向 ODE 正常模态程序 `nm.py`（RK4，每步 QR 重正交，解析各向异性 PREM 含海洋，1 秒参考的对数频散），求九个斯通利模态频率，并对 s=2、4、6 计算各高度子层的密度响应 B（μHz，对应 δlnρ_st=0.01，速度固定）。同时输出两种独立计算：直接角向求积（`density_response`）与原记录 README 的化简式（`reduced_formula`，用本程序本征函数代入），以及 s=0 有限差分重解频率的对照。九个模态在远端 Linux 服务器（Intel Xeon Gold 6530，单线程）上各跑约 4–9 分钟，输出汇总为 `modes.json`。前七个模态的有限差分搜索窗为 ±0.6 μHz，2S25、3S26 的频移更大，改为 ±2.5 μHz 后重跑，方法不变。`run_modes.py` 把每个模态写成标准输出中的一行 `<模态> {json}`，同时写出 `modes_out_<模式名>.json`。`collect.py` 只从 `remote_logs/*.txt` 中读取这些行来重建 `modes.json`。重跑时请把标准输出重定向到 `remote_logs/` 下；如果该目录为空，`collect.py` 会沿用随附的 `modes.json`。
2. `extract.py`：从两份 PDF 中取出补图 4、5 的 361×181 地图位图和正文图 2 的 1672×2528 合成位图。
3. `pipeline.sh`：依次运行下列脚本，输出见 `results.txt`（在远端服务器上从空目录重跑所得）。
   - `cst.py`：读取观测文件，统计分量数和误差。
   - `sp12.py`：自写 21 结点径向样条和球谐合成，得到 SP12RTS 在 2850 km 的零阶项、低速区掩膜（v<−0.1%，2° 格心网格）和 L_st。
   - `prem.py`：PREM 多项式与 EarthScope 表逐行比较。
   - `collect.py`：将模态结果与原记录表及 Koelemeijer 等 2013 年表 2 对照。
   - `digit.py`、`calib.py`、`readsup.py`：读补图。用相邻像素跨过一个色阶的位置作为等值约束，反解 Winkel Tripel（中央经线 180°），再按最小二乘求实球谐系数。先用“观测”图与数据文件对照，确定网格配准和南北方向。
   - `fig2read.py`、`fig2geo.py`、`fig2cal.py`、`fig2self.py`、`fig2xfer.py`：读正文图 2 的抗锯齿合成图。`fig2self.py` 同时拟合几何参数和系数，并用五幅可对照的图检验：两幅观测图对照数据文件，三幅 2S16 预测图对照补图读数。`fig2xfer.py` 按相邻面板转移几何，作为替代读法。
   - `ampcheck.py`：不拟合比例，用轻、重两图之差对照 8·L_st·∫₀³⁹¹K dh，并给出三个应当失败的对照。
   - `holdout_v.py`：五模式留出试验，给出 Δ、Q 和拟合的 R_LL。在固定分母下，Δ 对 25 个观测是仿射的，程序用 `fractions` 精确有理数求导，并断言中心差分满足仿射性，再给出 |δc|≤e 长方体的精确上下界、取到下界的顶点（反例构造），以及读图偏移的最坏影响。
   - `extra_v.py`：至四阶和全部阶数的变体。另用局部优化搜索分母重算并截断 R_LL∈[−4,4] 时的最小 Q，这只是尝试证伪，不构成证明。还用有理数穷举 2S16 命中分数的组合。
   - `xfer_q.py`：改用 3S26 替代读法后的 Q。
4. `power_v.py data/SP12RTS..ES.sph`：评审后补做，不在 `pipeline.sh` 内。二阶留出试验在等权和功率权重（1、2、2、2、2，同时用于拟合、检验残差和分母）下的 Δ、逐模态分项和 Q，输出见 `power_v.txt`（本地运行）。

`results.txt` 只含上述流程的输出。0S2、0S3 频率和 1S12 粗网格频散开关对照只在运行时检查，没有存入附件。

所有路径相对运行目录，不含机器信息。
