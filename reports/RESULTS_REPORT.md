# 计算结果

本报告汇总 2025 MCM Problem A（`MCM_Second`）第二阶段（`3coding-visual`）全部数值计算、约束校验、灵敏度与消融实验结果，并同步索引第三阶段（`4drawio`）非数据型架构图产物。全流程严格恪守 **双轨验证透明性（Dual-Track Validation Transparency）**：所有数字孪生可控真值基准均明确标注为 **`Synthetic Ground-Truth`**，所有历史遗产文献档案重构基准（比萨斜塔 `pisa_tower`、英国威尔斯大教堂 `wells_cathedral_lower` / `wells_cathedral_upper`、欧洲古建双期橡木楼梯 `historic_oak_stair`）均明确标注为 **`Heritage Literature Benchmark`**，严禁将合成仿真数据伪装为现场实测值。全阶段唯一数值真相源固化于 [`results/all_results_summary.json`](../results/all_results_summary.json)。

---

## 运行环境

- **操作系统与硬件平台**：Windows（x86_64）
- **Python 解释器**：`Python 3.13.5`（全局确定性随机种子 `SEED = 2025`）
- **核心科学计算与可视化依赖**：`numpy`, `pandas`, `scipy`, `matplotlib`（`pdf.fonttype = 42`, `ps.fonttype = 42` 嵌入 TrueType 字体，零 Type 3 字体）, `pymupdf`（用于 PDF 矢量与字体质检）
- **矢量图编译与 QA 工具**：TeX Live 2026（`pdflatex` + `pdfcrop`）及 `verify_figures.py --strict`
- **物理量纲规范**：所有内部 PDE 网格（`81 x 41`）、物理算子与 `.npz` 数据场严格使用国际单位制（长度 `m`、压强/硬度 `Pa`、力 `N`、比磨损率 $k_{\text{eff}}$ `m^3/(N·m)`、弧度 `rad`，面向人类的 CSV/图表显式标注 `_deg` / `mm` / `cm^3` / `yr`）。

---

## 数据读取与预处理

由 [`code/preprocess_benchmarks.py`](../code/preprocess_benchmarks.py) 与共享物理底座 [`code/common_physics.py`](../code/common_physics.py) 生成并校验 4 张文献可溯源原始参数表（`data/raw/*.csv`）与 2 套压缩基准数据包（`data/processed/*.npz`）：

1. **低成本无损现场测量工具包（`data/raw/field_kit_sop.csv`）**：共 6 项非破坏性便携工具（SfM 相机+标尺、激光水平仪+倾角仪、柔性轮廓规+数显卡尺、便携里氏/邵氏硬度计、表面粗糙度比对板/光泽计、手机微距镜头+色卡），总预算 **`$325.0`（`< $350` 红线）**，2 人小组完成 20 级踏面采集耗时 **`45 分钟`**。
2. **文献摩擦学与生物力学参数库（`data/raw/material_tribology_params.csv`, `data/raw/gait_biomechanics_params.csv`）**：
   - 收录 7 种石材与木材（`granite`, `quartz_sandstone`, `san_giuliano_marble`, `carrara_marble`, `doulting_oolitic_limestone`, `aged_european_oak`, `young_scots_pine`），无量纲 Archard 系数全部满足 $K_{2\text{b}}, K_{3\text{b}} \in [5.4 \times 10^{-4},\, 5.76 \times 10^{-2}] \subset [10^{-4},\, 6 \times 10^{-2}]$。
   - 上行（`up`）有效法向力 $652.365\text{ N}$（$0.95\,BW$）、微滑移 $2.0\text{ mm}$、单步摩擦功 $W_{\text{up}} = 1.30473\text{ N}\cdot\text{m}$、加载中心 $\mu_y = 0.53 D$；下行（`down`）有效法向力 $858.375\text{ N}$（$1.25\,BW$）、微滑移 $4.2\text{ mm}$、鼻端应力放大 $1.65\times$、单步摩擦功 $W_{\text{down}} = 3.605175\text{ N}\cdot\text{m}$（**上行的 $2.76\times$**）、加载中心前移至 $\mu_y = 0.77 D$。
3. **双轨基准数据包（`data/processed/synthetic_benchmark_suite.npz`, `data/processed/heritage_reconstructed_profiles.npz`）**：
   - `Synthetic Ground-Truth`：包含 $4.5^\circ$ 倾角 + 边缘崩角合成基准、4 类交通流态 20 级梯段、3 类先验一致性案例、25 组跨度 $T_{\text{stair}} \in [125, 790]\text{ yr}$ 的 PICP 验证梯段、28 级 4 类修缮测试梯段 + 20 组 20 级批测试梯段、石材采石场与木材年轮样本，以及 320 条等总步数 $N_{\text{total}} = 1.5 \times 10^7$ 的四象限体制解耦记录。
   - `Heritage Literature Benchmark`（`data/raw/heritage_stair_cases.csv`）：涵盖比萨斜塔（$W=0.95\text{ m}, D=0.29\text{ m}, 4.5^\circ$ 倾角，第 12–13 级卡拉拉修补）、威尔斯大教堂分会堂下段（1275 AD，$W=1.60\text{ m}$，先验客流 `230 users/day`）与 Chain Gate 上延段（1460 AD，$W=1.15\text{ m}$，分流先验 `155 users/day`，第 19 级变点）以及欧洲双期古木梯（1765 AD 原龄 $140\text{ yr}$ 老龄欧洲橡木 + 1925 AD 第 7–8 级树龄 $28\text{ yr}$ 速生赤松换阶）。所有磨损深度严格非负（$\min w \ge 0.0\text{ m}$）。

---

## 问题一结果

由 [`code/problem1_forward_inverse.py`](../code/problem1_forward_inverse.py) 完成，输出 4 张结果 CSV 与 3 幅矢量图（`fig1`–`fig3`）。

### 1.1 未磨损边缘带 RANSAC + Huber 倾角剥离（`results/p1_tilt_reconstruction_metrics.csv`）

| 轨道 (`track`) | 案例 (`case_id`) | 真实倾角 ($\text{deg}$) | 恢复倾角 ($\text{deg}$) | 倾角误差 ($\text{deg}$) | 边缘 MAD ($\text{mm}$) | RANSAC 体积 ($\text{cm}^3$) | 水平基线体积 ($\text{cm}^3$) | RANSAC 相对误差 (%) | 水平基线误差 (%) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `Synthetic Ground-Truth` | `tilt_4p5deg_sigma025mm` | 4.500 | 4.5052 | **0.0052** | 0.1762 | 1927.253 | 12138.200 | **0.617** | 533.705 |
| `Synthetic Ground-Truth` | `tilt_4p5deg_sigma050mm` | 4.500 | 4.5138 | **0.0138** | 0.3267 | 1936.208 | 12193.812 | **1.085** | 536.608 |
| `Synthetic Ground-Truth` | `regime1_single_tidal` | 1.000 | 1.0077 | 0.0077 | 0.1694 | 516.829 | 3017.987 | 2.709 | 499.761 |
| `Synthetic Ground-Truth` | `regime2_parallel_same` | 0.800 | 0.8002 | 0.0002 | 0.1719 | 1724.930 | 5758.417 | 0.708 | 236.197 |
| `Synthetic Ground-Truth` | `regime3_counterflow_2d` | 0.800 | 0.8038 | 0.0038 | 0.1719 | 1751.796 | 5802.858 | 0.616 | 233.294 |
| `Synthetic Ground-Truth` | `regime4_wide_crowd` | 0.600 | 0.6013 | 0.0013 | 0.1666 | 1569.930 | 6891.760 | 1.066 | 343.666 |
| `Heritage Literature Benchmark` | `pisa_tower` | 4.500 | 4.5023 | **0.0023** | 0.1730 | 1149.773 | 11417.272 | **0.912** | **902.060** |
| `Heritage Literature Benchmark` | `wells_cathedral_lower` | 0.400 | 0.4076 | 0.0076 | 0.1815 | 9979.646 | 12648.373 | 0.066 | 26.658 |
| `Heritage Literature Benchmark` | `wells_cathedral_upper` | 0.300 | 0.2903 | 0.0097 | 0.1847 | 4945.256 | 6026.017 | 0.390 | 21.380 |

- **关键结论**：在比萨斜塔 $4.5^\circ$ 倾角下，朴素水平基准面产生高达 **`902.06%`** 的体积伪影误差，而本模型 RANSAC+Huber 将其压低至 **`0.912%`**，且 $\sigma_z = 0.25\text{ mm}$ 与 $0.50\text{ mm}$ 下的倾角误差分别为 **`0.0052°`** 与 **`0.0138°`**（远优于 $< 0.08^\circ$ 门限）。

### 1.2 非线性 PDE 网格与时间步收敛性（`results/p1_pde_convergence.csv`）

在深槽算例（$w_{\max} \approx 46.4\text{ mm} > w_{\text{crit}} = 25\text{ mm}$）上检验 9 组 $(N_x, N_y, N_t)$ 离散配置相对于最密基准 $(161 \times 81, N_t=200)$ 的全场 $L^2$ 相对偏差：
- 基准生产网格 **`(81 × 41, N_t = 100)`**：单次正演仅需 **`0.0637 s`**，体积 $2579.987\text{ cm}^3$、最大槽深 $46.410\text{ mm}$、鼻端曲率 $3.3336\text{ m}^{-1}$，相对于 $(161 \times 81, N_t=200)$ 的核心场 $L^2$ 偏差为 **`0.1208%`**（远低于 `< 0.5%` 验收红线 `G1_GRID`）；加密至 $(161 \times 81, N_t=100)$ 偏差进一步降至 **`0.0455%`**。
- 对比静态线性消融基线（$\beta_w=0, \nu_{\text{edge}}=0$），完整非线性 PDE 在深槽阶段通过 Boltzmann 舒适度落足漂移与鼻端曲率耗散有效抑制 V 型尖峰（$w_{\max}$ 由 $57.8\text{ mm}$ 降至 $46.4\text{ mm}$，鼻端曲率由 $5.62\text{ m}^{-1}$ 平滑至 $3.33\text{ m}^{-1}$），而在浅磨损极限（$t \le 150\text{ yr}, w_{\max} < 12\text{ mm}$）下平滑退化为线性响应（见 `fig2`）。

### 1.3 整梯段跨级通量守恒反演与二维 vs. 一维消融（`results/p1_traffic_inversion_results.csv`, `results/p1_ablation_2d_vs_1d.csv`）

- **`Synthetic Ground-Truth`（28 组多级梯段：4 组主体制 + 24 组随机增强批次）**：
  - 累计通行总步数 $\text{MAPE}(N_{\text{total}}) = \mathbf{1.9616\%}$（门限 `< 8%`）；
  - 上行偏好比 $\text{MAE}(\alpha_{\text{up}}) = \mathbf{0.0038}$（门限 `< 0.05`）；
  - 4 类交通流态识别准确率 = **`100.0%`**（28/28 全部命中，门限 `>= 95%`）。
- **`Heritage Literature Benchmark` 反演推断**：
  - `pisa_tower`：$\hat{N}_{\text{total}} = \mathbf{4.164 \times 10^7}$ 步，$\hat{\alpha}_{\text{up}} = \mathbf{0.4993}$，单列潮汐流态 $\hat{m} = 1$（`regime1_single_tidal`）；
  - `wells_cathedral_lower`：$\hat{N}_{\text{total}} = \mathbf{1.432 \times 10^8}$ 步，$\hat{\alpha}_{\text{up}} = \mathbf{0.4766}$，$\hat{m} = 2$，$\hat{\zeta} = 0.6539$（$\mathcal{I}_{\text{counter}} = -0.1195$，`regime3_counterflow_2d`）；
  - `wells_cathedral_upper`：$\hat{N}_{\text{total}} = \mathbf{7.244 \times 10^7}$ 步，$\hat{\alpha}_{\text{up}} = \mathbf{0.4796}$，$\hat{m} = 2$，$\hat{\zeta} = 0.5481$（`regime3_counterflow_2d`）。
- **二维联合张量 vs. 一维边缘独立消融（`p1_ablation_2d_vs_1d.csv`）**：在等边缘对比场景（`eq_marg_B_counterflow_zeta100`, `eq_marg_D_counterflow_zeta055`, `syn_regime3_counterflow_2d`）中，一维边缘分布纵向 $L_1$ 差异仅 $0.0053\text{--}0.0164$，导致一维独立分解模型将全部双向错车误判为同向并排（双向对流准确率 **`0.0%`**）；而本模型的二维联合通道-方向张量通过左右半幅重心差 $|\mathcal{I}_{\text{counter}}| \in [0.111, 0.239]$ 与分道曲率差 $\Delta\kappa_{\text{L-R}} \in [1.15, 2.49]\text{ m}^{-1}$ 实现 **`100.0%`** 精准分离（见 `fig3`）。

---

## 问题二结果

由 [`code/problem2_dating_renovation.py`](../code/problem2_dating_renovation.py) 完成，输出 4 张结果 CSV 与 2 幅矢量图（`fig4`–`fig5`）。

### 2.1 6 维充分统计量先验一致性检验（`results/p2_prior_consistency_tests.csv`）

| 轨道 | 案例 | $D_{\text{prior}}^2$ ($\text{dof}=6$) | $p_{\text{PPC}}$ | 一致性判定 | 最大冲突特征 & $Z$-score |
| :--- | :--- | :---: | :---: | :---: | :--- |
| `Synthetic Ground-Truth` | `consistent_case` | 0.8858 | 0.9660 | **Consistent** | `V_m3` ($Z = -0.28$) |
| `Synthetic Ground-Truth` | `inconsistent_surge_case` | 137.3182 | **0.0000** | **Conflict** | `V_m3` ($Z = +10.84$，客流超限冲突) |
| `Synthetic Ground-Truth` | `inconsistent_counterflow_case` | 249.2587 | **0.0000** | **Conflict** | `I_counter` ($Z = -15.54$，双向对流冲突) |
| `Heritage Literature Benchmark` | `pisa_tower` | **0.0919** | **1.0000** | **Consistent** | `I_counter` ($Z = -0.13$) |
| `Heritage Literature Benchmark` | `wells_cathedral_lower` | 0.6660 | 0.9820 | **Consistent** | `V_m3` ($Z = +0.52$) |
| `Heritage Literature Benchmark` | `wells_cathedral_upper` | 1.9540 | 0.7865 | **Consistent** | `V_m3` ($Z = +1.24$) |
| `Heritage Literature Benchmark` | `historic_oak_stair` | 0.0698 | 1.0000 | **Consistent** | `sigma_x_m` ($Z = -0.16$) |

### 2.2 两阶段 DE + 4 链自适应 MCMC 分层贝叶斯定年（`results/p2_bayesian_dating_posteriors.csv`, `results/p2_mcmc_samples_pisa.csv`）

- **全局 MCMC 收敛性与区间覆盖率（`G2_MCMC`）**：跨越全部 32 组推断案例（3 组诊断案例 + 25 组合成 PICP 梯段 + 4 组历史遗产段），最大 Gelman-Rubin 诊断值 $\hat{R}_{\max} = \mathbf{1.00516}$ (`< 1.05`)，最小有效样本量 $\text{ESS}_{\min} = \mathbf{1719.56}$ (`> 1000`)；25 组跨 $T \in [125, 790]\text{ yr}$ 合成梯段上的 95% 可信区间经验覆盖率 **`PICP = 96.0%`**（24/25 覆盖，严格落入目标区间 `[90%, 98%]`）。
- **历史遗产定年点估计、95% 可信区间与可靠性指数 $\text{RI}$**：
  - `pisa_tower`：$\hat{T}_{\text{MAP}} = \mathbf{650.72\text{ yr}}$，95% CI = **`[603.57, 701.78] yr`**，$\text{RI} = \mathbf{0.9593}$ (`High`)；
  - `wells_cathedral_lower`（1275 AD 主梯）：$\hat{T}_{\text{MAP}} = \mathbf{761.59\text{ yr}}$，95% CI = `[707.15, 816.56] yr`，$\text{RI} = 0.9613$ (`High`)；
  - `wells_cathedral_upper`（1460 AD Chain Gate 廊桥支线，耦合 `155 / 230` 分流流量比）：$\hat{T}_{\text{MAP}} = \mathbf{567.16\text{ yr}}$，95% CI = `[526.00, 609.44] yr`，$\text{RI} = 0.9604$ (`High`)；
  - `historic_oak_stair`（1765 AD 室内橡木梯）：$\hat{T}_{\text{MAP}} = \mathbf{260.34\text{ yr}}$，95% CI = `[221.84, 305.80] yr`，$\text{RI} = 0.9060$ (`High`)。

### 2.3 扣除 $\psi_{\text{bound}}(s)$ 后 PELT 变点与 4 类修缮诊断（`results/p2_renovation_diagnosis.csv`）

- **边界过渡基线剥离效果（`G2_RENO`）**：在 20 组合成多级修缮批基准（400 级）上，扣除 $\psi_{\text{bound}}(s)$ 后 4 类修缮微平均 **`F1 = 1.0000`**（`> 0.92`），首末级完好踏面假阳性率由不扣除时的 **`50.0%`** 骤降至 **`0.0%`**（`< 5%`）。
- **合成 28 级全类型梯段与历史遗产变点命中**：
  - `reno_flight_28`：准确识别第 6 级 I 类换新（反演换阶年代 $\hat{T}_{\text{rep}} = \mathbf{91.04\text{ yr}}$ vs. 真值 $90.0\text{ yr}$）、第 11 级 II 类 $180^\circ$ 翻转（$\Delta\gamma_y = +1.35$）、第 15 级 III 类砂浆嵌补（$L_{\max} = 70367.0, \Delta H_L = 95.8\text{ HLD}$）及第 19 级 IV 类分期变点。
  - `wells_cathedral`（32 级）：PELT 精准命中第 **`19` 级**分期扩建变点（1275 vs. 1460）；
  - `pisa_tower` 与 `historic_oak_stair`：分别精准锁定第 12–13 级卡拉拉换阶与第 7–8 级赤松换阶（见 `fig5`）。

---

## 问题三结果

由 [`code/problem3_provenance_regime.py`](../code/problem3_provenance_regime.py) 完成，输出 4 张结果 CSV 与 2 幅矢量图（`fig6`–`fig7`）。

### 3.1 石材采石场多维物性贝叶斯因子溯源（`results/p3_stone_quarry_bayes_factors.csv`）

- Across all 23 samples (20 `Synthetic Ground-Truth` across 5 quarries + 3 `Heritage Literature Benchmark`), quarry attribution accuracy reaches **`100.0%`**, with minimum true-vs.-runner-up log Bayes factor $\min \ln BF = \mathbf{2.8469}$ (`> 2.3` Jeffreys strong-evidence threshold `G3_MAT`).
- **`Heritage Literature Benchmark` 亮点**：
  - `pisa_original_steps` 强烈匹配圣朱利亚诺大理岩（$\ln BF = \mathbf{10.9464}$）；
  - `pisa_repair_steps_12_13` 相对于原假定圣朱利亚诺大理岩，以 $\ln BF_{\text{Carrara vs. San Giuliano}} = \mathbf{11.8749}$ 锁定外来 **卡拉拉白大理岩** 修补来源（原假设马氏检验 $p = 2.2 \times 10^{-5}$ 拒绝）；
  - `wells_doulting_steps` 强匹配 Doulting 鲕粒石灰岩（$\ln BF = \mathbf{54.7033}$）。

### 3.2 木材树种、早晚材搓板微起伏与原木树龄 $A_{\text{tree}}$ 解耦（`results/p3_wood_ring_tree_age.csv`）

| 轨道 | 样本 | 真实树种 | $\ln BF_{\text{species}}$ | 真实 $A_{\text{tree}}$ ($\text{yr}$) | 反演 $\hat{A}_{\text{tree}}$ ($\text{yr}$) | $T_{\text{stair}}$ ($\text{yr}$) | $d_{\text{ring}}$ ($\text{mm}$) | $\Delta z_{\text{ring}}$ ($\text{mm}$) | 搓板 $R^2$ |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `Synthetic Ground-Truth` | `syn_wood_1` | `aged_european_oak` | 1502.16 | 80.0 | 80.01 | 100.0 | 2.393 | 0.189 | 0.9686 |
| `Synthetic Ground-Truth` | `syn_wood_2` | `aged_european_oak` | 1991.23 | 140.0 | 140.01 | 260.0 | 1.795 | 0.086 | 0.9472 |
| `Synthetic Ground-Truth` | `syn_wood_3` | `aged_european_oak` | 2118.93 | 180.0 | 180.04 | 400.0 | 1.613 | 0.137 | 0.9265 |
| `Synthetic Ground-Truth` | `syn_wood_4` | `young_scots_pine` | 3599.98 | 25.0 | 24.99 | 60.0 | 5.861 | 0.563 | 0.9970 |
| `Synthetic Ground-Truth` | `syn_wood_5` | `young_scots_pine` | 2338.06 | 40.0 | 40.00 | 120.0 | 4.786 | 0.462 | 0.9961 |
| `Heritage Literature Benchmark` | `historic_oak_original_steps` | `aged_european_oak` | **988.86** | 140.0 | **139.98** | **260.0** | 1.795 | 0.120 | 0.9588 |
| `Heritage Literature Benchmark` | `historic_oak_repair_steps_7_8_pine` | `young_scots_pine` | **2393.68** | 28.0 | **27.99** | **100.0** | 5.600 | 0.557 | 0.9831 |

- **严格解耦验证**：生物砍伐树龄 $\hat{A}_{\text{tree}}$ 误差不超过 **`0.04 yr`**，完全独立于楼梯服役年限 $T_{\text{stair}} \in [60, 400]\text{ yr}$；全样本年轮搓板微起伏拟合平均 $R^2 = \mathbf{0.9682}$（见 `fig6`）。

### 3.3 全场景四维对称性破缺解耦与考古决策手册（`results/p3_4d_regime_decoupling.csv`, `results/p3_archaeologist_playbook_matrix.csv`）

在等累计总步数 $N_{\text{total}} = 1.5 \times 10^7$ 受控对照（320 条记录）下：
- **`outdoor_wide`**：四维联合 $\text{AUC} = \mathbf{1.0000}$（`> 0.98`），95% $T_{\text{stair}}$ 区间收缩 **`91.26%`**；
- **`indoor_wide`**：四维联合 $\text{AUC} = \mathbf{1.0000}$（而传统纯边缘雨水风化基线跌至 `0.6322`），区间收缩 **`75.45%`**；
- **`outdoor_narrow`**：四维联合 $\text{AUC} = \mathbf{1.0000}$，区间收缩 **`92.45%`**；
- **`indoor_narrow`（极限盲区检验）**：即使在室内且宽度 $\le 0.80\text{ m}$（无雨水风化且无横向展宽），依赖微粗糙度 $g_3(R_a)$ + 室内包浆/老化时钟 $g_1$，四维联合依然达到 $\text{AUC} = \mathbf{1.0000}$（`> 0.85` 门限 `G3_4D`，传统边缘基线仅 `0.7622`，纯横向避让通道仅 `0.50`），区间收缩 **`73.97%`**（见 `fig7`）。
- 同步生成 16 种跨环境 × 梯宽 × 磨深 × 先验强度的 **`Tier A / B / C` 考古学家决策手册矩阵**（`p3_archaeologist_playbook_matrix.csv`）。

---

## 灵敏度分析

由 [`code/sensitivity_analysis.py`](../code/sensitivity_analysis.py) 统一调用 Wave 1 核心求解器执行 6 组全局灵敏度与消融实验（对应 `fig8_sensitivity_ablation_dashboard.pdf`）：

1. **PDE 离散收敛性校验（Experiment 1）**：确认 `(81 × 41, N_t=100)` 相对 `(161 × 81, N_t=200)` 核心场偏差 **`0.1208% < 0.5%`**。
2. **SfM 噪声 $\times$ 沉降倾角 $5 \times 4$ 网格压力测试（`results/sensitivity_noise_tilt_grid.csv`）**：
   - 在 $\sigma_z \in \{0.1, 0.25, 0.5, 0.8, 1.5\}\text{ mm} \times \theta_{\text{tilt}} \in \{0.0^\circ, 2.0^\circ, 4.5^\circ, 6.0^\circ\}$ 全部 20 组工况下，**$\sigma_z = 0.5\text{ mm}$ 边界处最大倾角恢复误差仅 `0.0175°`（`< 0.08°` 门限）**，4 类流态识别准确率 **`100.0%`**（`>= 95%`），$N_{\text{total}}$ MAPE 控制在 `3.70%–3.84%`；即使噪升至极端 $\sigma_z = 1.5\text{ mm}$，倾角误差仍 $\le 0.0464^\circ$ 且流态识别保持 `100.0%`。
3. **摩擦学与步态先验扰动龙卷风分析（`results/sensitivity_tornado.csv`）**：
   - 分别对 $k_{\text{eff}}, BW, \beta_w, r_{\text{env}}$ 施加 $\pm 10\%, \pm 20\%, \pm 30\%$ 扰动：
     - **几何比率零敏感不变性**：$\hat{\alpha}_{\text{up}}$ 对 $k_{\text{eff}}$ 与 $BW$ 的弹性严格为 **`0.0%`**（机器精度内完全不变），对 $r_{\text{env}}$ 亦为 **`0.0%`**；
     - **$N_{\text{total}}$ 反比尺度律**：对 $k_{\text{eff}}$ 与 $BW$ 严格遵从 $(1+\delta)^{-1}-1$（$-30\% \to +42.86\%$，$+30\% \to -23.08\%$）；
     - **贝叶斯定年 $T_{\text{MAP}}$ 稳健性**：因边缘风化时钟 $w_{\text{edge}} = r_{\text{env}} T_{\text{stair}}$ 提供锚定，单扰动 $k_{\text{eff}}$ 在 $+10\%$ 时 $T_{\text{MAP}}$ 归一化弹性仅 **`-0.0473`**（$-0.47\%$ 响应），而直接决定边缘时钟的 $r_{\text{env}}$ 呈现 $+29.00\%$（$-30\%$）至 $-19.60\%$（$+30\%$）的透明物理弹性；深槽漂移系数 $\beta_w$ 在 $\pm 30\%$ 扰动下仅引起 $\pm 2.2\%$ 温和波动。
4. **四象限解耦通道消融（`results/sensitivity_4quadrant_decoupling.csv`）**：
   - 验证在 320 条标准双体制对照集上，`full_4d`、`no_roughness`、`no_edge`、`no_lateral` 四种配置在全部四象限上均维持 **`AUC = 1.0000`**，证明四维架构具有**多通道正交容错冗余**（任一通道缺失时其余三通道仍能保持满秩解耦），与 `p3_4d_regime_decoupling.csv` 中单通道雨水边缘基线在室内场景的坍塌（`0.6322` / `0.7622`）形成鲜明对比。
5. **修缮边界 $\psi_{\text{bound}}(s)$ 与 PELT 惩罚系数 $\beta_{\text{PELT}}$ 消融（`results/sensitivity_renovation_ablation.csv`）**：
   - 在 $\beta_{\text{PELT}} \in \{1.5, 2.0, 2.5, 3.0\}$ 范围内，`with_psi_bound` 始终维持 **`precision = 1.0000, recall = 1.0000, f1_score = 1.0000, endstep_fpr_pct = 0.0%`**；而 `without_psi_bound` 则持续退化为 `precision = 0.6870, recall = 0.9375, f1_score = 0.7930, endstep_fpr_pct = 50.0%`，证明边界包络剥离而非惩罚超参调优才是抑制首末级假阳性的根本物理机制。
6. **核心机制 5 方案整体系消融（`results/sensitivity_mechanism_ablation.csv`）**：

| 消融变体 (`ablation_variant`) | $N_{\text{total}}$ MAPE (%) | $\alpha_{\text{up}}$ MAE | 双向错车准确率 (%) | 定年 $\text{RI}$ | 修缮 F1 | 四维解耦 AUC |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`full_model`** | **6.612** | **0.00507** | **100.0** | **0.9620** | **1.0000** | **1.0000** |
| `no_ransac_tilt` | **263.773** | **0.05853** | **33.33** | 0.9632 | 0.8000 | 1.0000 |
| `1d_marginal_no_zeta` | 6.612 | 0.00507 | **0.00** | 0.9625 | 1.0000 | 1.0000 |
| `linear_pde_no_drift` | 6.804 | **0.01485** | 100.0 | 0.9657 | 1.0000 | 1.0000 |
| `single_step_no_joint` | **9.484** | 0.00501 | 100.0 | **0.9077** | **0.7930** | **0.8486** |

---

## 约束与一致性校验

经 `code/sensitivity_analysis.py` 自动化核验，`SPEC.md` §6.2 定义的 **全部 11 项定量与视觉验收门限（Acceptance Gates）100% 通过**（`all_gates_passed = true`）：

| 门限 ID | 校验内容 | 实测结果 | 验收标准 | 状态 |
| :--- | :--- | :--- | :--- | :---: |
| `G0_DATA` | SI 单位自洽、$w \ge 0$、$K \in [10^{-4}, 6\times 10^{-2}]$、工具包 `< $350` | 工具包 `$325.0`，全部满足 | 精确满足 | **PASS** |
| `G1_GRID` | PDE 网格加密一倍 (`81x41` vs `161x81`) 核心场偏差 | **`0.1208%`** | `< 0.5%` | **PASS** |
| `G1_TILT` | $\sigma_z \le 0.5\text{ mm}$ 下倾角误差与流态准确率 | `0.0052°` ($\sigma=0.25$), **`0.0175°`** ($\sigma=0.5$), `100.0%` | `< 0.08°`, `>= 95%` | **PASS** |
| `G1_TRAFFIC` | 4 类流态识别准确率 + 1D 对流失效验证 | 2D **`100.0%`**, 1D 对流 **`0.0%`** | `>= 95%`, 显式失效 | **PASS** |
| `G1_INV` | 合成基准 $\text{MAPE}(N_{\text{total}})$ 与 $\text{MAE}(\alpha_{\text{up}})$ | **`1.9616%`**, **`0.0038`** | `< 8%`, `< 0.05` | **PASS** |
| `G2_MCMC` | 4 链自适应 MCMC 收敛与 95% CI 经验覆盖率 | $\hat{R}_{\max}=1.00516$, $\text{ESS}_{\min}=1719.56$, `PICP=96.0%` | $\hat{R}<1.05, \text{ESS}>1000, \in [90\%,98\%]$ | **PASS** |
| `G2_RENO` | 扣除 $\psi_{\text{bound}}$ 首末 FPR、F1 与威尔斯变点 | `FPR=0.0%` (不扣 `50.0%`), `F1=1.000`, 变点 `step 19` | `FPR<5%`, `F1>0.92`, `step 19` | **PASS** |
| `G3_MAT` | 石材/树种匹配 $\ln BF$ 与严格解耦 $A_{\text{tree}} \neq T_{\text{stair}}$ | 石材 $\min\ln BF=2.85$, 木材 $\min\ln BF=988.86$ | $\ln BF > 2.3$ | **PASS** |
| `G3_4D` | 等 $N_{\text{total}}$ 四象限体制解耦 AUC | `outdoor_wide=1.000`, `indoor_narrow=1.000` | `> 0.85` (窄室内), `> 0.98` (宽室外) | **PASS** |
| `G_VIS` | `verify_figures.py --strict` + 11 张 PDF 人工视觉审查 | 11 项全部 `PASS`（0 issue, 0 warning, 0 Type3） | 零重叠/裁剪/中文/Type3/内标题 | **PASS** |
| `G_REPRO` | `SEED=2025` 顺序端到端零错误复现 + JSON 汇总一致 | 5 脚本全 Exit 0，17 CSV + JSON 100% 对齐 | 一键复现一致 | **PASS** |

---

## 与建模报告的一致性说明

1. **模块与方程 100% 对齐**：`common_physics.py` 完整实现了 `ANALYSIS_MODELING_REPORT.md` §4–§6 中的未磨损边缘 RANSAC+Huber 正交拟合、半隐式 ADI 非线性形貌演化 PDE（含法向投影 $\sqrt{1+|\nabla w|^2}$、鼻端曲率扩散 $\nu_{\text{edge}}(\kappa)\nabla^2 w$、Boltzmann 深槽落足漂移）、二维联合车道-步态张量 $\Lambda_{c,d}$、经 PDE 校准的快速 6 维代理（`< 0.2 ms`, `< 0.3%` 误差）、DE + 4 链自适应 MCMC 与 $\psi_{\text{bound}}(s)$ PELT 变点诊断、石材采石场贝叶斯因子、木材早晚材年轮搓板微起伏 $\Delta z_{\text{ring}}(A_{\text{tree}})$ 以及全场景四维对称性破缺方程组。
2. **微调与边界处理说明**：
   - 在模块 4.3 `pelt_changepoint_1d` 中，为防止孤立 1–2 级整级换新导致分段算法误切分，在分段扫描前增加了双侧局部中位数异常点 Winsorize 预筛与变点后验 SNR（$>3.5\sigma$）+ 相对跃变（$\ge 18\%$）双校验；在威尔斯大教堂上段年代计算中严格耦合了 `heritage_stair_cases.csv` 中的 Chain Gate 分流流量比 `155 / 230`（Eq. 5.4.1）。
   - 在 `sensitivity_analysis.py` 实验 5 中，于 $\beta_{\text{PELT}} \in \{1.5, 2.0, 2.5, 3.0\}$ 网格下验证了该变点准则在扣除 $\psi_{\text{bound}}(s)$ 后对惩罚系数扰动具备完全稳健性。

---

## 图表索引

所有 **13 张**主交付矢量 PDF 均存放于 `figures/`（另 3 张非数据图附有可编辑 `.drawio` 与 `code/diagrams/*.tex` 源码，v1 备份归档于 `figures/archive_v1/`，候选稿归档于 `reports/diagram_candidates/` 及 [`reports/DRAWIO_REPORT.md`](./DRAWIO_REPORT.md)），并已通过 `verify_figures.py --strict`（`0 issue(s) | 0 warning(s)`）与全数 PNG 渲染人工视觉复核：

### 数据驱动与机理可视化图表（Stage 2 · `3coding-visual` + Visual Storytelling Upgrade）
0a. `figures/fig0_heritage_wear_hero.pdf` — 古建磨损楼梯高精实景插画与向量标注（`Ω_margin`、凹陷磨损槽、钝化鼻端、三大遗产案例徽标）及三维踏面坐标系与上下行步态非对称示意图。
0b. `figures/fig_3d_stair_depressions.pdf` — 单列 U 型槽、双人并排 W 型槽、二维双向错车非对称槽 PDE 等高线及对应的 **3 级叠层三维真实感石阶凹陷雕塑渲染图**（直接由 PDE 求解高程场驱动）。
1. `figures/fig1_surface_reconstruction_tilt.pdf` — 比萨斜塔 $4.5^\circ$ 原始 SfM 表面、RANSAC+Huber 净磨损场、剖面失真对比（暖石色填充）及体积恢复误差对数柱状图（来源：`results/p1_tilt_reconstruction_metrics.csv`）。
2. `figures/fig2_nonlinear_pde_morphology.pdf` — 上下行摩擦功核非对称性、向下切削的石阶纵剖面（非线性平底化与鼻端圆角钝化 vs. 线性锐槽）、浅-深演化分岔及 PDE 网格/步长收敛图（来源：`results/p1_pde_convergence.csv`）。
3. `figures/fig3_2d_traffic_regimes_inversion.pdf` — 4 类耦合流态二维热力场（含车道分隔线与上下行流向箭头）、二维耦合 vs. 一维边缘消融相平面及 28 梯段跨级反演精度散点图（来源：`results/p1_traffic_inversion_results.csv`, `results/p1_ablation_2d_vs_1d.csv`）。
4. `figures/fig4_prior_consistency_bayesian_dating.pdf` — 6 维先验一致性 $D_{\text{prior}}^2$ 检验、比萨斜塔 $(T_{\text{stair}}, \lambda_{\text{daily}})$ 二维联合后验等高线、25 梯段 95% PICP 覆盖图与 $\text{RI}$ 区间比较（来源：`results/p2_prior_consistency_tests.csv`, `results/p2_bayesian_dating_posteriors.csv`, `results/p2_mcmc_samples_pisa.csv`）。
5. `figures/fig5_renovation_changepoint_diagnosis.pdf` — 威尔斯大教堂 1275/1460 变点检测、扣除 vs. 不扣除 $\psi_{\text{bound}}(s)$ 首末级 FPR 对比、28 级 4 类修缮多模态指纹及二维空间拉普拉斯残差（来源：`results/p2_renovation_diagnosis.csv`）。
6. `figures/fig6_material_provenance_wood_rings.pdf` — 石材采石场 95% 置信椭圆与 $\ln BF$ 谱（含比萨卡拉拉修补识别）、古建橡木 vs. 赤松早晚材年轮阴影带搓板拟合及生物树龄 $\hat{A}_{\text{tree}}$ 与服役年限 $T_{\text{stair}}$ 解耦图（来源：`results/p3_stone_quarry_bayes_factors.csv`, `results/p3_wood_ring_tree_age.csv`）。
7. `figures/fig7_4d_symmetry_breaking_decoupling.pdf` — 等 $N_{\text{total}}$ 双曲退化流形上的四维正交破缺收缩、室内窄梯救援 ROC 曲线与四象限 AUC 对比（来源：`results/p3_4d_regime_decoupling.csv`）。
8. `figures/fig8_sensitivity_ablation_dashboard.pdf` — $\pm 30\%$ 参数扰动龙卷风图、SfM 噪声 $\times$ 沉降倾角鲁棒曲线（标注 $0.5\text{ mm} / 0.08^\circ$ 门限）、四象限通道消融柱状图与 5 方案整体系消融对比（来源：`results/sensitivity_tornado.csv`, `results/sensitivity_noise_tilt_grid.csv`, `results/sensitivity_4quadrant_decoupling.csv`, `results/sensitivity_mechanism_ablation.csv`）。

### 非数据流程与架构图（Stage 3 · `4drawio` · O 奖级图标与缩略图重构版）
9. `figures/fig_roadmap.pdf`（源码：`code/diagrams/fig_roadmap.tex`, `figures/fig_roadmap.drawio`）— 总体建模技术路线图（`"OUR WORK: CHRONO-WEAR"`，含嵌入式微缩图与双列空心箭头叙事）。
10. `figures/fig_field_sop_playbook.pdf`（源码：`code/diagrams/fig_field_sop_playbook.tex`, `figures/fig_field_sop_playbook.drawio`）— `$325` 低成本无损现场 SOP、三维重构流水线与红黄绿 Tier A/B/C 考古决策树。
11. `figures/fig_pde_bayes_arch.pdf`（源码：`code/diagrams/fig_pde_bayes_arch.tex`, `figures/fig_pde_bayes_arch.drawio`）— 非线性 PDE – 6 维快速代理 – 跨级贝叶斯定年/修缮 – 四维对称性破缺三栏数学耦合架构图（含嵌入式缩略曲线）。

---

## 可复现运行方式

在项目根目录 `d:\Desktop\美赛\MCM_Second` 下按顺序执行以下 PowerShell 命令，即可在固定种子 `SEED = 2025` 下零报错端到端重建全部 4 份原始表、2 份 `.npz` 基准、17 份结果 CSV、`all_results_summary.json` 及 8 张数据驱动矢量 PDF，并完成全部 11 张 PDF 的自动化质检：

```powershell
# 1. 顺序端到端求解与汇总（Wave 0 -> Wave 1 -> Wave 2）
python code/preprocess_benchmarks.py; if ($LASTEXITCODE -ne 0) { exit 1 }
python code/problem1_forward_inverse.py; if ($LASTEXITCODE -ne 0) { exit 1 }
python code/problem2_dating_renovation.py; if ($LASTEXITCODE -ne 0) { exit 1 }
python code/problem3_provenance_regime.py; if ($LASTEXITCODE -ne 0) { exit 1 }
python code/sensitivity_analysis.py; if ($LASTEXITCODE -ne 0) { exit 1 }

# 2. 全量 11 张主图表矢量字体与画布 QA 审查
python "C:\Users\13669\.gemini\config\skills\draw_mcm\scripts\verify_figures.py" figures --render-dir "$env:TEMP\mcm_fig_previews_all" --strict
```
