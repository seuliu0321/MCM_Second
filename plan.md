# 方案

要依次调用这些 skill，按照里面要求完成任务。

用户偏好：
- 排版引擎：LaTeX（`xelatex`，本机已安装 TeX Live 2026）
- 竞赛类型：MCM（2025 MCM Problem A: Testing Time: The Constant Wear On Stairs）
- 论文语言：英文主论文（所有图表、格式、排版与最终修改均以英文版为目标，MCM 强制要求）+ 中文同步翻译版（仅作对应中文翻译，直接复用英文版 `../../figures/*.pdf` 图表，同样使用 `.tex` 编写并支持导出中文审阅 `.docx`）
- 子问题数量：拆解为 **3 个顶层子问题（涵盖 5 大核心建模模块）**（详见下文“赛题逐步拆解”与“建模方向与总蓝图”，最终章节数与细节将在 `2analysis-modeling` 阶段固化至 `reports/ANALYSIS_MODELING_REPORT.md`）

workflow:
   step      skills
1. 赛题分析与建模设计 - `2analysis-modeling` -> `reports/ANALYSIS_MODELING_REPORT.md`
2. 编程实现和图表生成 - `3coding-visual` -> `code/`, `data/raw/`, `data/processed/`, `results/`, `figures/*.pdf`, `reports/RESULTS_REPORT.md`
3. 流程与架构图绘制 - `4drawio` -> `figures/*.drawio`, `figures/*.pdf`, `reports/DRAWIO_REPORT.md`
4. 竞赛论文撰写 - `5writing` -> `paper/en/main.tex`（英文主论文）+ `paper/en/sections/*.tex` + `paper/zh/main.tex`（中文翻译版）+ `paper/zh/sections/*.tex`（两版共用 `../../figures/*.pdf` 英文图表）
5. 验证和验收 - `6verity` -> `reports/VERIFY_REPORT.md`

---

## 项目目录结构

```text
MCM_Second/
├── 2025_MCM_Problem_A.pdf              # 官方原题 PDF（只读保留）
├── plan.md                             # 1: 本方案文件（1start-mathmodel）
├── todo.md                             # 1: 阶段性待办清单（1start-mathmodel）
├── README.md                           # 1: 仓库说明与编译指南
├── .gitignore                          # 1: Git 忽略规则（保留 *.pdf 与 *.tex）
├── data/
│   ├── raw/                            # 2: 文献物理/摩擦学/步态参数表与公开考古楼梯廓线基准
│   └── processed/                      # 2: 正演仿真三维高度场、含噪验证基准与重构净磨损深度场
├── reports/                            # 各阶段文档报告
│   ├── ANALYSIS_MODELING_REPORT.md     # 1: 赛题分析与建模报告（2analysis-modeling）
│   ├── RESULTS_REPORT.md               # 2: 实验结果与图表说明（3coding-visual）
│   ├── DRAWIO_REPORT.md                # 3: 非数据型图示说明（4drawio）
│   └── VERIFY_REPORT.md                # 5: 最终验收报告（6verity）
├── code/                               # 2: 可复现建模与可视化代码（3coding-visual）
├── results/                            # 2: 数值反演结果、后验分布统计与评估导出表（3coding-visual）
├── figures/                            # 2+3: 所有英文图表（两版论文共享）
│   ├── *.pdf                           #     数据图（3coding-visual）+ 流程/架构图（4drawio）
│   └── *.drawio                        #     非数据图源文件（4drawio）
└── paper/                              # 4: LaTeX 论文目录（5writing）
    ├── en/                             #     英文主论文（最终格式与修改目标）
    │   ├── main.tex
    │   └── sections/
    └── zh/                             #     中文翻译版（复用 ../../figures/*.pdf）
        ├── main.tex
        └── sections/
```

---

## 2025A 赛题逐步拆解（Step-by-Step Problem Decomposition）

### 题面背景与数学本质

2025 MCM Problem A（*Testing Time: The Constant Wear On Stairs*）**未提供官方附带数据集**，属于典型的 **MCM A 题（连续物理机理建模 + 接触摩擦力学 PDE/积分算子 + 考古反问题与贝叶斯统计推断）**。

其核心科学矛盾在于：
1. **空间非均匀与力学非对称性**：行人在踏面横向位置、纵向步态落点（足跟/前掌压力与微滑移）以及上行 vs. 下行生物力学加载上的差异，会在踏面刻画出非均匀的三维凹陷形貌。
2. **乘积共线性退化（Identifiability Bottleneck）**：在纯线性累积磨损假设下，总磨损量正比于“日均流量 × 使用年限”（$N_{\text{total}} = 365 \cdot N_{\text{daily}} \cdot T$），单独依靠总磨损体积无法区分“短时大量人员频繁使用”与“长时少量人员稀疏使用”。
3. **复杂考古干扰叠加**：古老建筑往往经历多期扩建、局部换阶或翻转修缮、自然风化侵蚀以及材料异质性（层理/均质石材 vs. 正交各向异性及老化的木材），使表面几何信号高度耦合。

### 题面原始问题逐条映射表

下表将英文原题 Page 1–2 全部 9 项明确任务要求映射至统一架构下的 **3 个顶层子问题（5 大核心建模模块）**：

| 序号 | 原题要求（2025 MCM Problem A Page 1–2） | 核心科学问题 | 归属子问题与模块 |
| --- | --- | --- | --- |
| 1 | **现场无损测量方案**：非破坏性、低成本、极少工具、小团队可实施，明确所需测量指标 | 如何低成本高精度获取几何磨损场与物理代理量并剥离原始基准面 | **子问题一 · 模块 1** |
| 2 | **基础预测 1**：楼梯使用频率如何（How often were the stairs used?） | 从空间磨损积分场反演累计通行总步数与相对使用强度 | **子问题一 · 模块 2 & 3** |
| 3 | **基础预测 2**：通行方向是否偏好特定方向（Was a certain direction of travel favored?） | 利用上下行步态法向/切向微滑移非对称性识别主通行方向比 | **子问题一 · 模块 2 & 3** |
| 4 | **基础预测 3**：同时使用人数有多少，如双人并排 vs. 单列通行（Simultaneous users: side-by-side vs. single file） | 利用横向磨损剖面的模态数、峰度与混合高斯分解识别通道模式 | **子问题一 · 模块 2 & 3** |
| 5 | **进阶推断 1**：实测磨损是否与现有考古先验信息一致（Is the wear consistent with available info?） | 正演先验预测包络与实测场之间的统计检验与一致性度量 | **子问题二 · 模块 4.1** |
| 6 | **进阶推断 2**：楼梯间年代是多少？估计可靠性如何？（Age & reliability of the estimate） | 多源信息融合的分层贝叶斯定年与后验不确定性量化 | **子问题二 · 模块 4.2** |
| 7 | **进阶推断 3**：楼梯曾进行过哪些修缮或翻修？（Repairs or renovations conducted） | 跨级序连续性与单级局部残差异常的变点/分类诊断 | **子问题二 · 模块 4.3** |
| 8 | **进阶推断 4**：能否确定材料来源？石材是否匹配原采石场、木材是否匹配假定树种与树龄？ | 无损物性参数与微纹理/年轮本构的多维溯源与贝叶斯因子检验 | **子问题三 · 模块 5.1** |
| 9 | **进阶推断 5**：典型一日使用人数，以及“短时大量 vs. 长时少量”甄别 | 打破 $N_{\text{daily}} \times T$ 退化的非线性风化-磨削-拥挤解耦机制 | **子问题三 · 模块 5.2** |

---

## 建模方向与总蓝图（Modeling Direction & Blueprint）

围绕 **“非破坏性三维表面重构 $\to$ 生物力学-摩擦学连续正演核 $\to$ 正则化/分层贝叶斯反演与对称性破缺解耦”** 主线，串联全部 5 个核心建模模块：

### 子问题一：低成本无损测量底座、机理正演模型与基础通行特征反演

1. **模块 1 — 非破坏性低成本现场测量体系与三维磨损场重构**
   - **极简低成本无损工具包**：手持相机/智能手机多视角摄影测量（SfM Photogrammetry，亚毫米级点云）+ 棋盘格标尺/激光水平仪（尺度标定与倾角校正）+ 机械式型面轮廓规/数显卡尺（鼻端圆角与局部深槽复核）+ 里氏回弹仪/邵氏硬度计（无损表面硬度 $H_L$ 代理）+ 便携式粗糙度/色差比对卡。
   - **原始基准面与净磨损场重构**：利用每级踏面两侧靠墙/栏杆区域的**未磨损边缘带（Unworn Margin Strips）**及立面（Riser）正交几何约束，通过稳健平面拟合（RANSAC/Huber 回归）恢复建造成型时的初始基准面 $z_0(x,y)$，剥离建筑长期不均匀沉降导致的刚体倾角，从而提取净磨损深度场 $w_{\text{obs}}(x,y) = z_0(x,y) - z(x,y)$、单级磨损体积 $V_s$ 及表面粗糙度梯度。

2. **模块 2 — 耦合步态生物力学与随机人流的连续磨损正演模型**
   - **修正 Archard 磨损偏微分积分演化方程**：
     $$\frac{\partial w(x,y,t)}{\partial t} = \frac{K(x,y)}{H(x,y)} \sum_{d \in \{\text{up},\,\text{down}\}} \lambda_d(t) \iint_{\Omega_{\text{foot}}} p_d(\xi,\eta)\, s_d(\xi,\eta)\, f_{X,Y}^{(d)}(x-\xi, y-\eta)\, d\xi d\eta + \mathcal{W}_{\text{env}}(w, t)$$
     其中 $K/H$ 为材料比磨损率，$p_d(\xi,\eta)$ 与 $s_d(\xi,\eta)$ 分别为足底压力分布与踏面微观切向滑移位移分布，$f_{X,Y}^{(d)}$ 为行人落足空间概率密度，$\mathcal{W}_{\text{env}}$ 为环境风化速率项。
   - **上下行生物力学非对称核**：
     - *上行（Ascent）*：以中前掌蹬伸推进为主（法向峰值约 $1.1\text{--}1.2\,BW$，制动滑移极小），磨损中心偏向踏面中部（Mid-tread），踏面鼻端（Nosing）磨损相对平缓；
     - *下行（Descent）*：伴随明显的制动冲击与前掌/足跟微观滑移（法向冲击峰值达 $1.3\text{--}1.6\,BW$，切向滑移 $\Delta s_{\text{down}} > \Delta s_{\text{up}}$），使最大磨损槽显著向踏面外缘鼻端前移，并刻画出更大的**鼻端圆角曲率** $\kappa_{\text{nosing}}$ 与**纵向偏度** $\gamma_y$。
   - **横向通行队列空间核**：受有效踏面宽 $W$ 与人体肩宽/避让间距约束，单列通行（$m=1$）产生中心单峰高斯/截断 Beta 分布；双人并排或双向错车（$m=2$）生成对称或非对称双峰混合分布 $\sum_{k=1}^m \pi_k \mathcal{N}(\mu_k, \sigma_k^2)$（高流量下可呈平顶低峰度分布）。

3. **模块 3 — 基础通行特征正则化反演**
   - 将三维实测磨损场 $w_{\text{obs}}(x,y)$ 分解为纵向（方向性特征）与横向（并排队列特征），采用带非负约束的 Tikhonov 正则化反演与高斯混合模态识别（BIC 准则 + 横向超额峰度 $\text{Kurt}_x$ + 鼻端曲率比），联合输出：
     1. 累计使用强度 / 等效通行总步数 $\hat{N}_{\text{total}}$ 与相对使用频率；
     2. 上下行方向偏好比 $\hat{\alpha}_{\text{up}} = \lambda_{\text{up}} / (\lambda_{\text{up}} + \lambda_{\text{down}})$；
     3. 同时并排通行模式判定及混合比例 $\hat{\boldsymbol{\pi}} = (\pi_1, \pi_2, \dots)$（单列 vs. 双人并排）。

---

### 子问题二：先验一致性检验、分层贝叶斯定年与修缮翻修诊断

4. **模块 4 — 考古信息一致性评估、贝叶斯定年与多类翻修变点识别**
   - **4.1 先验信息一致性检验**：将考古先验 $(\hat{T}_{\text{prior}}, \hat{\lambda}_{\text{daily}}, \hat{\mathcal{U}}_{\text{prior}})$ 及参数不确定性输入正演核生成先验预测磨损包络 $\mathcal{M}_{\text{prior}}$，构建降维特征空间的马氏距离统计量 $D^2$ 与后验预测 $p_{\text{PPC}}$ 值，定量检验观测磨损是否与历史生活规律及年代估计自洽。
   - **4.2 分层贝叶斯年代估计与可靠性量化**：将建造年代 $T$、日均客流 $\lambda_{\text{daily}}$、材料比磨损率 $k_{\text{eff}}$ 及风化参数纳入分层贝叶斯框架（MCMC 采样），输出建造年代后验分布 $p(T \mid w_{\text{obs}}, \mathcal{I}_{\text{prior}})$、95% 可信区间 $[T_L, T_U]$，以及结合 Fisher 信息敏感度与相对四分位距的**定年可靠性指数** $\text{RI} = 1 - \text{IQR}(T)/\hat{T}_{\text{MAP}}$。
   - **4.3 修缮与翻修历史多类型诊断**：沿楼梯级序 $s = 1, \dots, S$ 建立扣除首末级平台过渡效应后的平滑磨损体积基线 $\hat{V}_s$，并结合单级二维残差拉普拉斯算子 $|\nabla^2 r_s(x,y)|$ 与局部回弹硬度跃变，自动区分 4 类典型修缮行为：
     - *单级或成组整体换新*：$V_{s^*} \ll \hat{V}_{s^*}$，且由磨损比例反推换阶发生的相对/绝对年代 $T_{\text{rep}}$；
     - *踏面 180° 翻转重铺（Tread Flipping）*：单级纵向偏度 $\gamma_y$ 符号相对邻级反转或存在非典型底面残余凹槽；
     - *局部砂浆嵌补/补丁修补（Patching）*：空间残差呈现尖锐不连续边界且表面回弹硬度/色差发生局部阶跃；
     - *多期扩建分段分界（Phased Construction）*：沿级序出现阶跃式持续性磨损基线变点（Changepoint Detection）。

---

### 子问题三：材料来源一致性鉴定与“短时高频 vs. 长时低频”对称性破缺解耦

5. **模块 5 — 石材/木材多维溯源与典型日客流模式甄别**
   - **5.1 建筑材料来源（采石场 / 树种与树龄）一致性检验**：
     - 联合反演表观比磨损率 $k_{\text{eff}} = K/H$ 与现场无损物性测量向量 $\mathbf{y}_{\text{mat}} = (H_L, R_a, \Delta_{\text{aniso}}, \Delta z_{\text{ring}})$：
     - *石材分支（Stone）*：构建候选采石场 $Q_j$（如花岗岩、大理岩、石灰岩、砂岩）的耐磨性-硬度多维高斯先验，计算贝叶斯因子 $BF_{j0}$ 判断磨损特征是否与原采石场匹配，并检测沉积层理导致的面内各向异性波纹；
     - *木材分支（Wood）*：建立**正交各向异性木材磨损本构**，利用早材（Earlywood）与晚材（Latewood）密度差在长期踩踏下形成的**年轮搓板状微起伏**（Washboard Micro-relief $\Delta z_{\text{ring}}$）、纤维方向切向抗磨比，结合 Janka 硬度校准与心材/边材径向密度梯度及时间老化衰减因子 $\eta_{\text{age}}(t)$，共同检验是否与推测树种及原木树龄一致。
   - **5.2 典型日客流推断与“短时大量人 vs. 长时少量人”三重对称性破缺解耦**：
     针对线性模型 $N_{\text{total}} = 365 \cdot N_{\text{daily}} \cdot T$ 的乘积退化难题，引入三项正交物理可辨识信号实现解耦：
     1. *边缘—中心自然风化时钟（Edge-to-Center Weathering Clock）*：靠墙/栏杆无踩踏边缘仅受时间依赖的自然风化/氧化/光降解影响，提取纯时间驱动的微蚀刻深度/粗糙度基线 $w_{\text{edge}}(T)$，从而独立锚定暴露总年限 $T$；
     2. *风化脆化层—踩踏磨削耦合动力学（Weathering-Abrasion Coupling）*：低频长时通行条件下，两次踩踏间隔 $\Delta t$ 较长，表层反复形成微风化软化/脆化层而被下一脚步剥离，导致有效单步磨损率 $k_{\text{eff}}(\Delta t)$ 放大且表面微抛光特征不同于高频短时连续机械磨削；
     3. *拥挤诱发横向展宽效应（Congestion-Induced Lateral Dispersion）*：短时大量人员集中通行（高瞬时流量 $q$）会产生侧向避让与队列挤压，使行人横向分布方差 $\sigma_x^2(q)$ 显著展宽、超额峰度 $\text{Kurt}_x$ 降低、双列比例 $\pi_2$ 上升；而长时少量人员独行始终沿心理最优中心路径通过，形成窄而深的低方差高尖峰磨损槽。

---

## 阶段顺序与预期产物（Stage Sequence & Expected Deliverables）

| 阶段 | 负责 Skill | 核心工作内容 | 预期产物 | 完成标志 |
| --- | --- | --- | --- | --- |
| 0 | `1start-mathmodel` | 模仿 2025C 建立目录骨架、逐步拆解 2025A 试题、制定 `plan.md` 与 `todo.md`、初始化本地 Git 仓库 | `plan.md`, `todo.md`, `README.md`, `.gitignore`, 初始目录树 | 本地仓库初始化提交且规划结构完整 |
| 0.5 | 用户确认 | （可选）关联并推送至 GitHub 远程仓库 `MCM_Second` | 远程仓库 `MCM_Second` | 用户明确确认后执行或跳过 |
| 1 | `2analysis-modeling` | 固化 3 子问题/5 模块输入输出、符号表、假设敏感性预检、文献物性参数收集与完整方程算法设计 | `reports/ANALYSIS_MODELING_REPORT.md` | 涵盖全部题面要求及公式与编码任务清单 |
| 2 | `3coding-visual` | 搭建文献参数库与带真值合成基准、实现正演/反演/贝叶斯定年/翻修诊断/材料溯源/体制解耦代码、敏感性与噪声实验、输出矢量数据图与指标表 | `code/*.py`, `data/raw/*`, `data/processed/*`, `results/*`, `figures/*.pdf`, `reports/RESULTS_REPORT.md` | 全脚本可复现运行，数据图全部为高分辨率英文矢量 PDF |
| 3 | `4drawio` | 绘制总体技术路线图（Our Work）、无损测量与基准重构流程图、正演-反演-对称性破缺架构图 | `figures/*.drawio`, `figures/*.pdf`, `reports/DRAWIO_REPORT.md` | 非数据图不与数据图重复，导出矢量 PDF 且文字为英文 |
| 4 | `5writing` | 按 O 奖排版标准撰写英文主论文（≤25 页含 Summary/TOC/References + 文末 AI Use Report）及中文同步翻译版（共用 `../../figures/*.pdf`） | `paper/en/main.tex`, `paper/en/sections/*.tex`, `paper/zh/main.tex`, `paper/zh/sections/*.tex`, 编译后 PDF | 两版 `xelatex` 双遍编译零错误，英文版严格满足 25 页上限 |
| 5 | `6verity` | 检查正文与 `RESULTS_REPORT.md` 数值一致性、图表引用、无内部文件名泄露、文献核查、代码可复现性及提交就绪状态 | `reports/VERIFY_REPORT.md` | 无硬错误，所有关键数值 100% 可溯源 |

---

## 约束与风险控制（Constraints & Risk Control）

### 硬性比赛约束
1. **低成本无损极简现场测量约束**：题面明确要求测量方案必须 **无损（non-destructive）**、成本低、仅需极少数工具且可由小团队完成；禁止在核心方案中依赖破坏性取芯、碳十四测年取样或昂贵大型车载激光雷达设备（仅可作可选高阶对照提及）。
2. **无官方数据集下的参数溯源与验证透明性约束**：本题无官方 CSV 数据，所有材料物理参数（石材/木材 Archard 耐磨系数、密度、Janka/Mohs/里氏硬度）、步态足底压力及微滑移参数 **必须来自可核查的同行评审文献** 并在 `data/raw/` 与参考文献中完整标明；模型验证采用“公开考古楼梯照片/廓线参考 + 可控带真值多场景合成基准”双轨验证，严禁把合成测试结果伪装成真实文物实测值。
3. **篇幅控制**：英文主论文 PDF 总页数 **不超过 25 页**（含 1 页 Summary Sheet、Table of Contents、正文与 References）；AI Use Report 附于文末且 **不计入** 25 页上限。
4. **数值与图表溯源**：论文正文所有数值、区间与结论必须严格来源于 `reports/RESULTS_REPORT.md`、`results/` 与 `figures/`，严禁编造或手改指标。

### A 题建模与数值反演核心陷阱及防控预案
1. **$N_{\text{daily}} \times T$ 乘积共线性退化陷阱**：纯机械磨损仅依赖总踩踏次数，存在无穷多组 $(N_{\text{daily}}, T)$ 给出相同总磨损体积；通过“边缘风化时钟 + 风化-磨削耦合 + 拥挤横向展宽”三重对称性破缺信号并配合先验置信区间分析显式化解。
2. **反问题噪声放大与病态性风险**：从二维含噪离散高程反演落足分布与参数易发生振荡；须采用 Tikhonov/光滑性正则化、空间降维特征统计量（偏度、峰度、曲率）以及参数后验采样，并在代码中加入不同信噪比（SNR）与 SfM 测绘误差扰动实验。
3. **初始基准面未知与建筑沉降倾角干扰**：古建筑台阶常发生整体倾斜或表面轻微风化，直接取水平面作基准会高估某侧磨损；须强制利用靠墙/栏杆未踩踏边缘带与立面正交几何关系做稳健倾斜基准面拟合。
4. **上下行步态力学对称化导致方向不可识别**：若简化假设上下行足压与滑移相同，将完全丧失方向辨别力；必须从步态生物力学文献引入下行制动冲击与鼻端切向滑移放大因子，保证方向偏度与鼻端曲率可观测。
5. **石材与木材本构混用失真**：木材具有极强的顺纹/横纹各向异性、早晚材密度差异（年轮波纹）与长期干缩/生物老化衰减，不能简单套用均质石材的常数 $K/H$，须按材料大类分枝建模。
6. **首末级天然步态过渡效应误判为翻修**：行人进入或离开楼梯时，底层首级与顶层末级因跨步调整天然存在与中间梯段不同的磨损量；翻修变点检测模型必须先扣除平台边界效应（Boundary Transition Baseline），避免假阳性误判。

---

## 阶段边界约定

- `3coding-visual` 负责生成所有依赖物理仿真、实验输出或统计推断的数据图表（PDF），统一输出至 `figures/`。
- `4drawio` 只负责概念图、测量流程图、技术路线图、物理机制架构图等非数据型图示（`.drawio` 源码 + 导出 `.pdf`），不重复绘制统计或仿真数据图。
- `5writing` 负责决定图表在论文中的布局与章节插入（英文主论文与中文翻译版共用 `../../figures/*.pdf`），并负责使用 `xelatex` 编译验证（跑两遍以解决交叉引用），严禁编造数值结论。
