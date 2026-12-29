# 电化学、电池与 DFT 绘图

![八类模拟示例](gallery.jpg)

使用 Python 3.11 和 Matplotlib 离线绘制。运行 demo 可生成八份模拟 CSV 和对应的 350 dpi PNG、SVG、PDF。示例只演示排版。此工具独立运行，不生成 Origin 工程。

```shell
python -m pip install numpy pandas "matplotlib>=3.7"
python -B test_gallery.py
python plot.py demo --out output
python plot.py cycling --csv my_cycles.csv --out cycles
python plot.py spectra --csv my_spectra.csv --band 1315 1390 --out spectra_plot
python plot.py ragone --csv my_device.csv --style sphere --out device
```

使用空目录或新目录。以 demo 的 CSV 为模板替换数据，文件使用 UTF-8 编码。单图模式不标注模拟数据。默认 Times New Roman，缺字库时使用 DejaVu Serif。

## 点、线与颜色

![左侧平面实心点，右侧渐变球](compare.jpg)

左图为 flat，右图为默认 gradient。另可用 sphere 保留高光和固定基色。两组样品用蓝、橙区分。gradient 按循环圈数或组内对数比功率由浅到深变化。Nyquist 保持各组基色。三种模式只影响点标记。点线图线宽 1.15 pt，循环、阻抗、阻抗插图和 Ragone 的点径依次为 5、4.5、3.6、7.5 pt。密集区域减少标记，保留连线数据。色带用于连续场，谱线按输入条件顺序着色。

## 数据约定

| 命令 | CSV 列 | 读图和输入要求 |
|---|---|---|
| cycling | cell,segment,cycle,charge_V,discharge_V | 每圈一行，累计圈号严格递增，重启时更换 segment。实线充电，虚线放电，下面为两者之差。跨段或缺圈断线。 |
| gap | stage,charge_V,discharge_V | 按先后输入两行，压差变化等于充电电压变化减去放电电压变化，转换为 mV。 |
| nyquist | cell,frequency_Hz,real_ohm,imag_ohm | 输入带符号的原始虚部，纵轴取负。主图等比例，插图显示高频段。 |
| drt | time_h,tau_s,gamma_ohm,voltage_V | 输入已反演的时间与弛豫时间网格，同一时刻电压须一致。缺测保留坐标并留空 gamma，灰色表示缺测。 |
| spectra | condition,shift_cm1,intensity | 按希望展示的顺序输入拉曼光谱，纵向错开。可用 --band 指定关注区间。 |
| ragone | cell,power_W_kg,energy_Wh_kg | 两轴使用相同质量基准且为正。斜线对应能量与功率之比。不能直接填面积功率密度。 |
| pdos | orbital,E_minus_Ef_eV,dos_states_eV | 提供对齐费米能级的统一能量网格，各轨道归一化基准一致。 |
| free_energy | model,state,G_eV | 每组按同一中间体顺序输入相对自由能，统一电位和参考态。虚线连接相邻态，不代表过渡态能垒。 |

## 参考案例

- 阻抗与原位表征可对照 [impedance.py 的绘图实现](https://github.com/ECSHackWeek/impedance.py/blob/main/impedance/visualization.py)、[pyDRTtools](https://github.com/ciuccislab/pyDRTtools) 和 [纤维锌离子电池的 EIS 与 DRT 图组](https://www.nature.com/articles/s41467-026-75859-z)。这里仅接收已有 DRT 结果。
- DFT 可参考 [sumo 的态密度绘图](https://github.com/SMTG-Bham/sumo)、[CatMAP 的电化学约定](https://github.com/SUNCAT-Center/catmap/blob/master/docs/source/topics/electrochemistry.rst) 和 [ORR 位点协同研究](https://www.nature.com/articles/s41467-025-66841-2)。本工具只绘制输入数据。
- 电池测试可参考 [cellpy](https://github.com/jepegit/cellpy) 的循环与工步组织、[liionpack 的容量差异示例](https://github.com/pybamm-team/liionpack/blob/develop/examples/mixed_capacity.py) 和 [碘碳电池倍率与循环对照](https://www.nature.com/articles/s41467-017-00649-7)。
