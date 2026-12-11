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

围绕 **“非破坏性三维表面重构 $\to$ 非线性形貌演化 PDE 与二维车道-步态耦合正演核 $\to$ 整梯段分层贝叶斯反演、四维对称性破缺解耦与考古决策手册”** 主线，串联全部 5 个核心建模模块（已融合全部 8 项 O 奖对标优化）：

### 子问题一：低成本无损测量底座、非线性形貌演化 PDE 与二维耦合通行特征反演

1. **模块 1 — 非破坏性低成本现场测量体系、三维磨损场重构与考古现场作业 SOP**
   - **极简低成本无损工具包（总预算 < \$350，2 人小组单梯段 ~45 min 完成）**：手持相机/智能手机多视角摄影测量（SfM Photogrammetry，亚毫米级稠密点云）+ 棋盘格标尺/激光水平仪（尺度标定与倾角校正）+ 机械式型面轮廓规/数显卡尺（鼻端圆角曲率 $\kappa_{\text{nosing}}$ 与深槽复核）+ 便携式里氏回弹仪/邵氏 D 硬度计（无损表面硬度 $H_L$ 代理）+ 便携式表面粗糙度比对卡/触针仪（微粗糙度 $R_a$，区分二体抛光包浆与三体磨粒划痕）+ 微距镜头（木材年轮宽度 $d_{\text{ring}}$、晚材占比 $\phi_{\text{LW}}$ 与石材矿物纹理无损采集）。
   - **原始基准面与净磨损场重构**：利用每级踏面两侧靠墙/栏杆区域的**未磨损边缘带（Unworn Margin Strips）**及立面（Riser）正交几何约束，通过稳健平面拟合（RANSAC/Huber 回归）恢复建造成型时的初始基准面 $z_0(x,y)$，剥离建筑长期不均匀沉降（如比萨斜塔倾斜）导致的刚体倾角，提取净磨损深度场 $w_{\text{obs},s}(x,y) = z_{0,s}(x,y) - z_s(x,y)$、单级磨损体积 $V_s$ 及边缘—中心粗糙度/硬度梯度。

2. **模块 2 — 耦合步态生物力学、自由边界几何反馈与二维车道流态的非线性磨损 PDE**
   - **非线性自由边界形貌演化偏微分-积分方程（Nonlinear Morphological Evolution PDE）**：
     $$\frac{\partial w_s(x,y,t)}{\partial t} = \sqrt{1 + |\nabla w_s|^2}\,\frac{K_{\text{eff}}(x,y,w_s,\Delta t)}{H(x,y,t)} \sum_{c=1}^{m} \sum_{d \in \{\text{up},\,\text{down}\}} \lambda_{c,d}(t) \iint_{\Omega_{\text{foot}}} \Phi_{\text{edge}}(\kappa_s)\, p_d(\xi,\eta)\, s_d(\xi,\eta)\, f_{X,Y}^{(c,d)}(x-\xi, y-\eta \mid w_s)\, d\xi d\eta + \nu_{\text{edge}}(\kappa_s)\nabla^2 w_s + \mathcal{W}_{\text{env}}(x,y,t)$$
     通过三项真实物理几何机制消除“常系数静态积分伪装 PDE”的缺陷：
     1. *曲面法向退缩与鼻端应力集中圆角耗散*：引入法向投影因子 $\sqrt{1+|\nabla w_s|^2}$、局部曲率应力放大因子 $\Phi_{\text{edge}}(\kappa_s)$ 及鼻端直角钝化曲率扩散项 $\nu_{\text{edge}}\nabla^2 w_s$，动态刻画直角鼻端被磨圆的边界演化；
     2. *深槽舒适度负反馈落足漂移（Footing Drift Feedback）*：当局部凹槽深度 $w_s$ 或坡度 $|\nabla w_s|$ 超过踝关节舒适阈值 $w_{\text{crit}}$ 时，落足分布 $f_{X,Y}^{(c,d)}(\cdot \mid w_s) \propto f_0^{(c,d)}(x,y)\exp(-\beta_w [w_s/w_{\text{crit}}]^2 - \beta_g |\nabla w_s|^2)$ 自动向两侧微移，从机理上导出古石阶典型的“平底碗状深槽”；
     3. *多层覆面/翻修层穿透条件*：若存在历史覆面/硬化表层厚度 $\delta_i$，当 $w_s(x,y,t) \ge \delta_i$ 时穿透暴露下层基材参数 $(K_0, H_0)$。
   - **上下行生物力学非对称核**：
     - *上行（Ascent）*：以中前掌蹬伸推进为主（法向峰值 $1.1\text{--}1.2\,BW$，制动滑移极小），磨损中心偏向踏面中部（Mid-tread），鼻端磨损平缓；
     - *下行（Descent）*：伴随明显的制动冲击与前掌过鼻端微观滑移（法向冲击峰值 $1.3\text{--}1.6\,BW$，切向滑移 $\Delta s_{\text{down}} > \Delta s_{\text{up}}$），使最大磨损槽向踏面外缘鼻端前移，刻画出更大的**鼻端圆角曲率** $\kappa_{\text{nosing}}$ 与**纵向偏度** $\gamma_y$。
   - **二维联合车道-步态耦合核（打破 $x$-$y$ 边缘独立假设）**：综合有效踏面宽 $W$、直梯/螺旋梯曲率偏置与扶手引力势，显式建模车道 $c$ 与方向 $d$ 的联合交通张量 $\Lambda_{c,d}$，精确区分题面追问的 **4 类精细交通流态**：
     - *流态 I（单列单向/潮汐流）*：$m=1$，横向中心或扶手侧单峰；
     - *流态 II（双人同向并排通行）*：$m=2$，左右双道纵向落点对称（$\mu_{y,L} \approx \mu_{y,R}$，交叉协方差 $\text{Cov}_w(X,Y) \approx 0$）；
     - *流态 III（同时上下双向错车对流）*：$m=2$，靠右/靠左分道上下行导致**二维斜对角非对称磨损场**（左/右道纵向重心错位 $\mu_{y,L} \neq \mu_{y,R}$ 且分道鼻端曲率差 $|\Delta \kappa_{\text{L-R}}| > 0$）；
     - *流态 IV（宽梯多列/高密拥挤平顶流）*：$m \ge 2$ 或横向低峰度平顶分布（超额峰度 $\text{Kurt}_x < 0$）。

3. **模块 3 — 整梯段跨级通量守恒联合反演（Flight-Level Joint Inversion）**
   - 利用连续梯段（级序 $s=1,\dots,S$，无中途出口）的**行人步数通量守恒**，结合入梯/出梯加减速动力学建立首末级过渡基线，对原装完好踏面集合 $\mathcal{S}_{\text{intact}}$ 进行跨级正则化联合反演（将局部材料随机异质性与 SfM 测绘噪声降低 $1/\sqrt{|\mathcal{S}_{\text{intact}}|}$），输出：
     1. 累计等效通行总步数 $\hat{N}_{\text{total}}$ 与相对使用频率；
     2. 上下行方向偏好比 $\hat{\alpha}_{\text{up}}$；
     3. 同时使用人数（模态数 $\hat{m}$、并排比例 $\hat{\boldsymbol{\pi}}$）及“同时双向错车 vs. 分时单向潮汐”判别指标 $\mathcal{I}_{\text{counter}}$。

---

### 子问题二：先验一致性检验、快速代理分层贝叶斯定年与多类修缮诊断

4. **模块 4 — 考古信息一致性评估、两阶段分层贝叶斯定年与跨级翻修变点识别**
   - **4.1 先验信息一致性检验**：将考古先验 $(\hat{T}_{\text{prior}}, \hat{\lambda}_{\text{daily}}, \hat{\mathcal{U}}_{\text{prior}})$ 及参数不确定性输入正演核生成先验预测磨损包络 $\mathcal{M}_{\text{prior}}$，构建物理正交充分统计量空间（磨损体积、纵向重心、鼻端曲率、横向峰度、左右分道交叉矩）的马氏距离统计量 $D^2$ 与后验预测 $p_{\text{PPC}}$ 值，定量检验实测磨损是否与历史先验自洽。
   - **4.2 基于正交模态快速代理似然的分层贝叶斯定年与可靠性量化**：为避免在 MCMC 内循环直接求解二维网格 PDE 导致算力爆炸，构建经 PDE 精确标定的**充分统计量半解析代理似然算子**，采用“全局优化初值定位（DE/PSO）+ 分层贝叶斯 MCMC 采样”两阶段策略，联合抽样建造年代 $T_{\text{stair}}$、日均客流 $\lambda_{\text{daily}}$、比磨损率 $k_{\text{eff}}$ 与环境老化参数，输出后验分布 $p(T_{\text{stair}} \mid \{w_{\text{obs},s}\}, \mathcal{I}_{\text{prior}})$、95% 可信区间 $[T_L, T_U]$，以及结合后验收缩率（Posterior Contraction）与相对四分位距的**定年可靠性指数** $\text{RI}$。
   - **4.3 修缮与翻修历史多类型诊断**：沿楼梯级序 $s = 1, \dots, S$ 扣除动力学导出的首末平台步态过渡曲线 $\psi_{\text{bound}}(s)$ 后建立整梯段磨损基线 $\hat{V}_s$，结合单级二维残差拉普拉斯算子 $|\nabla^2 r_s(x,y)|$、纵向偏度符号与局部里氏硬度跃变，自动区分 4 类典型修缮行为：
     - *单级或成组整体换新（Step Replacement）*：$V_{s^*} \ll \hat{V}_{s^*}$，并由残余磨损比反推换阶发生年代 $T_{\text{rep}}$；
     - *踏面 180° 翻转重铺（Tread Flipping）*：单级纵向偏度 $\gamma_{y,s^*}$ 或前后缘圆角相对邻级反转，或底面存在残余旧槽；
     - *局部砂浆/嵌块补丁修补（Mortar/Insert Patching）*：空间残差高频梯度 $|\nabla^2 r_{s^*}|$ 出现闭合尖锐边界且表面硬度 $H_L$ / 粗糙度 $R_a$ 发生局部阶跃；
     - *多期扩建分段分界（Phased Construction）*：沿级序出现持续性均值变点（PELT / 贝叶斯变点检测），精准切分不同历史时期增建的梯段。

---

### 子问题三：石材/木材（树种与原木树龄）溯源、全场景四维对称性破缺解耦与考古决策手册

5. **模块 5 — 石材采石场 / 木材树种与原木树龄鉴定、典型日客流解耦及考古学家决策指南**
   - **5.1 建筑材料来源（采石场 / 树种与原木砍伐树龄 $A_{\text{tree}}$）一致性检验**：
     - 严格区分 **楼梯服役年限 $T_{\text{stair}}$** 与 **原木砍伐时的树木生物树龄 $A_{\text{tree}}$**！联合反演表观比磨损率 $k_{\text{eff}}$ 与现场无损物性测量向量 $\mathbf{y}_{\text{mat}} = (H_L, R_a, \Delta_{\text{aniso}}, d_{\text{ring}}, \phi_{\text{LW}}, \Delta z_{\text{ring}})$：
     - *石材分支（Stone）*：构建候选采石场 $Q_j$（如圣朱利亚诺大理岩、鲕粒石灰岩、石英砂岩、花岗岩）的耐磨系数-里氏硬度-各向异性多维高斯先验，计算贝叶斯因子 $BF_{j0}$ 判断实测磨损与候选采石场岩性是否一致；
     - *木材分支（Wood）*：建立**正交各向异性树轮磨损本构**，利用早材（Earlywood）与晚材（Latewood）密度差在长期踩踏下形成的**年轮搓板状微起伏**（Washboard Micro-relief 振幅 $\Delta z_{\text{ring}}$ 与波长 $\lambda_{\text{ring}}$）、顺纹/横纹抗磨比，以及由微距图像测得的平均年轮间距 $d_{\text{ring}}$、晚材占比 $\phi_{\text{LW}}$ 与髓心曲率推断**原木树龄 $A_{\text{tree}}$**（百年老龄心材窄年轮、高晚材比、高 Janka 硬度 vs. 幼龄速生材宽年轮、低硬度）和树种类别（如欧洲橡木 vs. 松木），同时计入长期纤维素降解/干湿老化因子 $\eta_{\text{age}}(T_{\text{stair}})$。
   - **5.2 典型日客流推断与“短时大量人 vs. 长时少量人”全场景四维对称性破缺解耦**：
     针对线性累积 $N_{\text{total}} = 365 \cdot N_{\text{daily}} \cdot T_{\text{stair}}$ 的乘积退化，并兼顾**室内 vs. 室外**、**宽梯 vs. 窄螺旋梯**的适用边界，构建四维正交解耦判据矩阵：
     1. *泛化边缘时间时钟（Edge Aging/Weathering Clock）*：靠墙/栏杆无踩踏边缘仅受纯时间过程驱动——室外石梯提取微风化蚀刻/风化壳深度 $w_{\text{edge}}(T_{\text{stair}})$，室内石/木梯提取表面氧化包浆层（Patina）色差/光泽或未磨损木材表面自然老化硬度衰减率 $H_{\text{edge}}(T_{\text{stair}})$，独立锚定时间轴 $T_{\text{stair}}$；
     2. *间歇风化/应力松弛—踩踏磨削时间耦合（Interval-Dependent Wear Rate $k_{\text{eff}}(\Delta t)$）*：长时稀疏踩踏（大间隔 $\Delta t$）允许表层微风化软化或湿度循环脆化层在每次踩踏前再生并被剥离，改变单位步数有效磨损率；
     3. *表面微观摩擦形貌与次表层疲劳解耦（Two-Body Polishing vs. Three-Body Grit & Cyclic Fatigue，室内窄梯仍适用！）*：“短时大量人群集中涌入”会带入高浓度外源鞋底砂砾形成**三体磨粒切削**并诱发次表层循环接触微剥落，表现为较高表面微粗糙度 $R_a$ 与微划痕；“长时少量人员稀疏使用”则以**二体黏着微抛光**为主，形成镜面低 $R_a$ 光滑包浆层；
     4. *拥挤诱发横向展宽效应（Congestion-Induced Lateral Dispersion，宽梯 $W > W_{\text{crit}}$ 强信号）*：短时高瞬时流量 $q$ 产生侧向避让与并排挤压，使横向磨损方差 $\sigma_x^2(q)$ 展宽、超额峰度 $\text{Kurt}_x$ 下降、双列比例 $\pi_2$ 升高；长时少量独行则沿最优路径刻画出窄而深的高尖峰凹槽。
   - **5.3 面向考古学家的现场测量与可辨识度决策手册（Archaeologist Field Playbook）**：
     汇总输出“无损工具成本-精度-工时标准表”与“不同场景（磨损深度 × 梯宽 × 室内外 × 先验强弱）可辨识度与可靠性分级决策矩阵”，直观指导考古队在现场能得出哪些高置信结论、哪些需要补充先验。

---

## 双轨实证与验证基准设计（Dual-Track Validation Architecture）

为兼具**严格数学误差可验证性**与**真实历史文物说服力**，采用“数字孪生真值基准 + 3 个公开文献真实历史楼梯案例”双轨体系：
1. **轨道一：可控带真值多场景数字孪生基准库（Controlled Ground-Truth Synthetic Suite）**
   - 覆盖不同流量体制（短时高频 vs. 长时低频）、4 类方向/并排流态、含噪 SfM 点云与建筑倾斜沉降、4 类人工修缮注入、石材/木材多候选源，用于精确评测反演相对误差、95% 后验区间覆盖率（PICP）、修缮检出 ROC/AUC 与贝叶斯因子判别力。
2. **轨道二：3 个文献记录完备的真实历史楼梯考古案例（Real-World Heritage Case Studies）**
   - **案例 A（大理石 · 螺旋偏置 + 塔体倾斜沉降 + 长历时游客流）**：意大利**比萨斜塔（Leaning Tower of Pisa）**内部圣朱利亚诺大理石螺旋阶梯（始建于 1173–1372 年，约 294–296 级，具公开几何尺寸、倾斜角、石材物性与历史客流文献记录）；
   - **案例 B（石灰岩 · 分期扩建变点 + 多向分流耦合）**：英国**威尔斯大教堂分会堂（Wells Cathedral Chapter House）**古鲕粒石灰岩阶梯（约 1280–1300 年建造，15 世纪增建走廊桥接导致同一梯段出现显著分期与流向耦合非对称磨损，是验证分期扩建与二维流态耦合的经典考古标本）；
   - **案例 C（古建木材 · 树种与原木砍伐树龄 $A_{\text{tree}}$ 鉴定）**：欧洲古建**老龄橡木（Quercus robur）楼梯踏面**公开摩擦学与树轮形态文献基准（对比百年老龄心材橡木与速生松木修补踏面，专门验证木材正交各向异性年轮搓板微起伏模型）。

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
1. **$N_{\text{daily}} \times T_{\text{stair}}$ 乘积共线性退化及室内/窄梯失灵陷阱**：纯机械磨损仅依赖总踩踏次数，且纯室外风化或横向展宽在室内窄螺旋梯上可能失效；通过“泛化边缘时间时钟（风化壳/氧化包浆/木材老化）+ 间歇松弛-磨削耦合 + 二体微抛光 vs. 三体磨粒粗糙度 $R_a$ 与次表层疲劳 + 拥挤横向展宽”四维全场景对称性破缺矩阵显式化解，并明确各通道可观测域。
2. **$x$-$y$ 边缘独立分解抹杀“同时双向错车 vs. 同向并排/分时潮汐”陷阱**：若将横向与纵向边缘分布直接相乘，将无法区分两人同向并排与同时上下双向错车；强制引入二维联合车道-步态耦合张量与左右分道鼻端曲率差 $\Delta \kappa_{\text{L-R}}$ / 交叉协方差矩。
3. **“常系数静态积分伪装 PDE”陷阱**：若磨损率不依赖表面几何 $w, \nabla w, \nabla^2 w$，偏微分方程退化为平凡乘法；必须显式纳入曲面法向投影因子 $\sqrt{1+|\nabla w|^2}$、鼻端应力集中曲率圆角扩散项 $\nu_{\text{edge}}\nabla^2 w$ 与深槽踝关节舒适度落足漂移反馈。
4. **反问题噪声放大与 MCMC 网格 PDE 算力爆炸风险**：从二维含噪离散高程直接逐像素反演易振荡且在 MCMC 中跑二维 PDE 网格极慢；采用整梯段跨级通量守恒联合反演压低方差 $1/\sqrt{|\mathcal{S}_{\text{intact}}|}$，并构建物理正交充分统计量半解析快速代理似然（配合全局启发式初值 + MCMC 两阶段采样）。
5. **初始基准面未知与建筑沉降倾角干扰**：古建筑台阶常发生整体倾斜（如比萨斜塔）或表面微风化，直接取水平面作基准会严重高估某侧磨损；须强制利用靠墙/栏杆未踩踏边缘带与立面正交几何关系做稳健倾斜基准面拟合（RANSAC/Huber）。
6. **木材“原木砍伐树龄 $A_{\text{tree}}$”与“楼梯服役年限 $T_{\text{stair}}$”概念混淆陷阱**：题面 *age and type of trees* 指砍伐树木的生物成熟度（老龄心材窄年轮 vs. 幼龄速生宽年轮），须在符号表与木材正交各向异性年轮搓板起伏模型中与 $T_{\text{stair}}$ 严格解耦。
7. **首末级天然步态过渡效应误判为翻修**：行人进入或离开楼梯时，底层首级与顶层末级因加减速跨步调整天然存在与中间梯段不同的磨损量；翻修变点检测模型必须先扣除入梯/出梯动力学边界过渡曲线 $\psi_{\text{bound}}(s)$，避免假阳性误判。

---

## 阶段边界约定

- `3coding-visual` 负责生成所有依赖物理仿真、实验输出或统计推断的数据图表（PDF），统一输出至 `figures/`。
- `4drawio` 只负责概念图、测量流程图、技术路线图、物理机制架构图等非数据型图示（`.drawio` 源码 + 导出 `.pdf`），不重复绘制统计或仿真数据图。
- `5writing` 负责决定图表在论文中的布局与章节插入（英文主论文与中文翻译版共用 `../../figures/*.pdf`），并负责使用 `xelatex` 编译验证（跑两遍以解决交叉引用），严禁编造数值结论。
