# DFT 绘图模板

![八类模拟数据预览](preview.jpg)

## 运行

用 Python 3.11 在本目录运行。每次选一个新输出目录。脚本离线绘制 PNG（360 dpi）、PDF、SVG，优先使用 Times New Roman，缺失时使用 DejaVu Serif。SVG 保留文本，梯度填充和三维表面使用嵌入位图。

```shell
python -m pip install -r requirements.txt
python -B test_dft.py
python -B plot_dft.py demo -o example
python -B plot_dft.py all -i example/inputs -o replay
python -B plot_dft.py free_energy -i mydata -o energy_fig
python -B plot_dft.py charge -i mydata -o density_fig --iso 0.005
```

demo 生成独立的数值示例，用于展示版式。各图不对应同一个体系。inputs 目录中的 SYNTHETIC 标志使重绘保留模拟标识。真实计算请新建 mydata 文件夹，仅放入相应数据文件。按以下字段导出 UTF-8 CSV，文件名和列名区分大小写。单张绘图仅需该图输入。请使用已完成后处理的结果，本脚本不执行 DFT 或直接解析 VASP 原始文件。

## 数据与图例

|命令与文件|列名|约定|
|---|---|---|
|pdos.csv|orbital,E,up,down|E 为相对费米能级的 eV 值。各轨道共用递增网格，两个通道都填非负态密度，单位 states/eV。下自旋仅在显示时取负。|
|dband.csv|E,dos|输入所选 d 态密度，脚本在输入全窗按梯形积分计算 ∫E·D(E)dE / ∫D(E)dE。只分析占据态时请先截取至 0 eV 并包含端点。多模型比较需统一窗口、投影和自旋处理。|
|cohp.csv|E,cohp|输入原始 COHP，绘制 −COHP，蓝色正区为成键，橙色负区为反键。|
|free_energy.csv|model,state,G|每个模型的中间态名称和顺序一致。G 为相同参照下的相对自由能（eV），箭头标出所有路径中最大的正向上坡步。等值时标首个，虚线只连接状态。|
|volcano.csv + sites.csv|x,y,activity 及 label,x,y|x 为 OH* 吸附自由能，y 为 O* 与 OH* 吸附自由能之差（eV），activity 为限制电位（V）。完整矩形网格和独立标注点分开提供。图中不从散点拟合活性面。|
|charge.npz|rho,origin,steps|三维电子数密度差（e/Å³），原点为长度 3 的向量（Å），步进矩阵三行分别为三个数组轴的空间步矢（Å）。坐标为 origin + [i,j,k] @ steps。正黄负青，等值面默认 ±0.005 e/Å³。|
|neb.csv|distance,energy|按递增路径距离（Å）给沿途各构型能量（eV）。球为输入点，PCHIP 曲线辅助阅读。箭头为最高采样能量相对初态的差值，过渡态收敛需独立验证。|
|scaling.csv|OH,OOH|同一参考下的两种吸附自由能（eV）。普通最小二乘与基于 t 分布的逐点 95% 均值置信区间，假设独立、同方差、正态误差。阴影不代表单个新观测的预测区间。|

### 可选结构与网格

自由能图的 atoms.csv 列为 state,element,x,y,z，使用第一个模型各状态的笛卡尔坐标（Å）。先对齐基底，再取同一局部窗口。图中以统一尺度投影到 xz 平面。预设 Fe、Co、N、O、C、H、Zn，其他元素为紫色。可选 bonds.csv 列为 state,i,j，两端索引按各状态内的行号从 1 起计，不自动猜键。

生成差分电荷文件时统一晶胞、坐标与网格。下例的片段密度采用复合物构型，rho 为三维数组。

```python
import numpy as np
rho = rho_total - rho_slab - rho_adsorbate
# 周期网格不含重复末端，cell 的每一行为对应晶格矢量
np.savez_compressed("charge.npz", rho=rho, origin=np.zeros(3),
                    steps=cell / np.array(rho.shape)[:, None])
```

参考 [COHP 符号定义](https://www.cohp.de/)、[NEB 与过渡态](https://vasp.at/wiki/Category%3ATransition_states)、[回归均值和新观测区间](https://www.statsmodels.org/devel/generated/statsmodels.regression.linear_model.OLSResults.get_prediction.html)。组图可参考 [Fe/W 双位点 Fig. 6](https://www.nature.com/articles/s41467-025-63540-w#Fig6) 和 [Sabatier 火山图 Fig. 1](https://www.nature.com/articles/s41467-024-50377-y#Fig1)。
