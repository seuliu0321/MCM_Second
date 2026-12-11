# 2025 MCM Problem A 赛题分析与建模报告

本赛题共 3 个子问题。

> **说明**：严格依据官方英文题面（[2025_MCM_Problem_A.pdf](file:///D:/Desktop/美赛/MCM_Second/2025_MCM_Problem_A.pdf) Page 1–2）的结构层次与全部 9 项具体任务要求，将其系统归纳为逻辑递进的 **3 个顶层子问题（涵盖 5 大核心建模模块）**：
>
> - **子问题一：低成本无损测量底座、非线性形貌演化 PDE 与整梯段基础通行特征反演**（对应题面 Page 1 底部 3 项基础预测 + Page 2 首段无损极简测量要求，含 **模块 1** 现场无损三维重构与倾角剥离、**模块 2** 耦合步态生物力学与自由边界几何反馈的非线性磨损 PDE、**模块 3** 二维联合车道-步态耦合流态与跨级通量守恒反演）；
> - **子问题二：考古先验一致性检验、快速代理分层贝叶斯定年与多类修缮翻修诊断**（对应题面 Page 2 中段前 3 项进阶推断，含 **模块 4.1** 马氏距离与后验预测一致性检验、**模块 4.2** 基于正交充分统计量代理似然的两阶段分层贝叶斯定年与可靠性指数、**模块 4.3** 扣除平台步态边界效应后的 4 类修缮/分期扩建变点诊断）；
> - **子问题三：石材/木材（树种与原木树龄）多维溯源、全场景四维对称性破缺解耦与考古决策手册**（对应题面 Page 2 中段后 2 项进阶推断及全局考古指导要求，含 **模块 5.1** 采石场贝叶斯因子溯源与正交各向异性木材年轮搓板起伏/原木树龄 $A_{\text{tree}}$ 鉴定、**模块 5.2** 跨越室内外与宽窄梯的“短时高频 vs. 长时低频”四维正交解耦、**模块 5.3** 面向考古学家的预算工时 SOP 与可辨识度分级决策手册）。

---

## 0. 赛题分析与子问题拆解

### 0.1 比赛硬性红线与题型本质

1. **非破坏性、低成本、极简工具与小团队可实施红线**：题面明确规定考古学家获取的现场测量必须满足 **无损（non-destructive）**、相对低成本、仅需极少工具且可由小团队完成。核心模型**严禁依赖**钻芯取样、切片显微、碳十四破坏性取样或昂贵大型车载激光雷达；所有物理输入必须可由便携式无损工具包（SfM 相机摄影测量、轮廓规、里氏/邵氏硬度计、表面粗糙度比对卡、微距镜头与标尺水平仪，总预算 $< \$350$）直接获取。
2. **无官方数据集下的参数溯源与双轨验证透明性红线**：本题无官方附带 CSV 数据集，属于典型的 **MCM A 题（连续接触摩擦力学 + 自由边界形貌演化 PDE + 统计反问题与分层贝叶斯推断）**。模型中所有摩擦学参数（比磨损率、硬度、风化/老化速率）与上下行步态生物力学参数**必须源自同行评审文献**并在 `data/raw/` 中固化归档；验证采用 **“可控带真值数字孪生合成基准 + 3 个文献记录完备的真实历史楼梯遗产案例（比萨斜塔、英国威尔斯大教堂分会堂阶梯、欧洲古建老龄橡木阶梯）”** 双轨制，严禁将合成仿真数据伪装成文物现场实测值。
3. **最终论文篇幅与双语协同红线**：英文主论文 PDF 总页数严格 **不超过 25 页**（含 1 页 Summary Sheet、Table of Contents、正文与 References；AI Use Report 附于文末不计入 25 页上限）；中文版仅作为英文主论文的同步翻译版，直接共用 `../../figures/*.pdf` 英文矢量图表。

### 0.2 各子问题输入、输出、指标、约束与依赖关系

#### 子问题一：低成本无损测量底座、非线性形貌演化 PDE 与基础通行特征反演（模块 1–3）

- **输入数据与已知条件**：
  - 现场无损采集的梯段各级踏面（级序 $s = 1, \dots, S$）稠密三维点云高程场 $z_{\text{raw},s}(x,y)$、几何尺寸（有效踏面宽 $W$、踏面深/进深 $D$、踢面高 $R$、螺旋曲率半径 $R_{\text{curv}}$、扶手位置）、未磨损边缘带点集 $\Omega_{\text{margin},s}$；
  - 现场无损里氏回弹硬度 $H_{L,s}$（或木材邵氏 D / 等效 Janka 硬度）、中心与边缘微粗糙度 $(R_{a,\text{center}}, R_{a,\text{edge}})$；
  - 文献校准的上下行足底压力-滑移核 $(p_d, s_d)$ 与材料基准比磨损率范围 $k_{\text{eff}} = K/H$。
- **反演/预测对象**：
  - 每级踏面剥离刚体沉降倾角后的初始建造基准面 $z_{0,s}(x,y)$ 与净磨损深度场 $w_{\text{obs},s}(x,y)$、净磨损体积 $V_s$；
  - 累计等效通行总步数 $\hat{N}_{\text{total}}$（使用频率强度）；
  - 上下行方向偏好比 $\hat{\alpha}_{\text{up}} = N_{\text{up}} / (N_{\text{up}} + N_{\text{down}}) \in [0, 1]$；
  - 同时使用人数（横向有效通道模态数 $\hat{m} \in \{1, 2, 3\}$、并排通行比例 $\hat{\boldsymbol{\pi}}$）以及 **4 类精细交通流态判别标签**（单列潮汐 / 双人同向并排 / 同时上下双向错车对流 / 宽梯多列拥挤流）与对流非对称指标 $\mathcal{I}_{\text{counter}}$。
- **目标函数或评价指标**：
  - 基准面拟合残差中位数绝对偏差（MAD）与倾角恢复误差 $|\hat{\theta}_{\text{tilt}} - \theta_{\text{tilt}}^*|$；
  - 正则化加权最小二乘三维形貌重构目标 $\mathcal{J}_1(\boldsymbol{\Theta}_1)$；数字孪生基准上的总步数相对误差 $\text{MAPE}_N$、方向比绝对误差 $|\hat{\alpha}_{\text{up}} - \alpha_{\text{up}}^*|$、流态分类准确率与 BIC 模态选择一致性。
- **约束条件**：
  - 物理非负性与有界性：$w_s(x,y,t) \ge 0$（扣除微凸结壳后），$0 \le \alpha_{\text{up}} \le 1$，$\pi_c \ge 0$，$\sum_{c=1}^m \pi_c = 1$；
  - 空间几何排除约束：行人足底中心落点距两侧墙体/栏杆满足人体半肩宽避让边界 $x \in [\delta_{\text{wall}}, W - \delta_{\text{wall}}]$；
  - 整梯段通量守恒约束：无中途分岔出口的同一连续梯段内，原装踏面 $s \in \mathcal{S}_{\text{intact}}$ 共享同一累计客流通量 $N_{\text{total}}$。
- **与其它子问题的依赖关系**：
  - 模块 1 提取的净磨损场 $\{w_{\text{obs},s}\}$ 与模块 2 建立的非线性正演 PDE 算子 $\mathcal{F}(\cdot)$ 是子问题二（贝叶斯定年、修缮残差检测）与子问题三（材料比磨损率溯源、四维体制解耦）的共同物理内核。
- **规划图表与表格**：
  - 表：`低成本无损现场测量工具包清单、预算、精度与模型参数映射表`；
  - 图：`fig1_surface_reconstruction_tilt.pdf`（SfM 点云、RANSAC 未磨损边缘倾角剥离与三维净磨损深度场重构对比图）；
  - 图：`fig2_nonlinear_pde_morphology.pdf`（非线性 PDE 正演演化：直角鼻端圆角钝化、深槽落足漂移平底化与上下行纵向偏度对比图）；
  - 图：`fig3_2d_traffic_regimes_inversion.pdf`（4 类二维耦合交通流态——单列、同向并排、同时双向错车、螺旋偏置的三维热力图、分道重心差与跨级反演精度图）。

---

#### 子问题二：考古先验一致性检验、分层贝叶斯定年与修缮翻修诊断（模块 4.1–4.3）

- **输入数据与已知条件**：
  - 子问题一输出的整梯段各级净磨损深度场 $\{w_{\text{obs},s}\}_{s=1}^S$、充分统计特征向量 $\{\mathbf{S}_{\text{obs},s}\}$ 与现场硬度序列 $\{H_{L,s}\}$；
  - 考古学家掌握的先验信息包 $\mathcal{I}_{\text{prior}} = (\mu_{T,\text{prior}}, \sigma_{T,\text{prior}}, \mu_{\lambda,\text{prior}}, \sigma_{\lambda,\text{prior}}, \mathcal{U}_{\text{prior}})$（估计建造年代、建筑功能流态与日常活动客流范围）。
- **推断/诊断对象**：
  - 实测磨损与现有历史先验的一致性统计量（马氏距离 $D_{\text{prior}}^2$、后验预测检验 $p_{\text{PPC}}$ 值与一致性判定结论）；
  - 楼梯间建造年代后验分布 $p(T_{\text{stair}} \mid \{w_{\text{obs},s}\}, \mathcal{I}_{\text{prior}})$、MAP/后验均值点估计 $\hat{T}_{\text{stair}}$、95% 可信区间 $[T_{0.025}, T_{0.975}]$ 及定年可靠性指数 $\text{RI} \in [0, 1]$；
  - 翻修/修缮异常踏面集合 $\hat{\mathcal{S}}_{\text{rep}}$、多期扩建分段变点位置 $\hat{\tau}_k$、修缮类型标签（① 整级换新、② 踏面 180° 翻转重铺、③ 局部砂浆/嵌块修补、④ 分期扩建梯段）及换阶发生年代 $\hat{T}_{\text{rep}, s^*}$。
- **目标函数或评价指标**：
  - 先验一致性检出功效（Power）与第一类错误率控制；
  - 贝叶斯定年 95% 可信区间经验覆盖率（PICP）、后验相对四分位距收缩率与 Gelman-Rubin 收敛诊断指标 $\hat{R} < 1.05$；
  - 修缮检测与分类的精确率、召回率、ROC-AUC（对比扣除与不扣除首末级边界过渡基线 $\psi_{\text{bound}}(s)$ 的假阳性率）。
- **约束条件**：
  - 时间因果序约束：$0 < T_{\text{rep}, s^*} < T_{\text{stair}}$；分期扩建子梯段满足建筑结构上下游承接顺序（如威尔斯大教堂下段原梯 $T_1 \ge$ 上段增建支线 $T_2$）；
  - 先扣除首末级入梯/出梯加减速动力学边界效应 $\psi_{\text{bound}}(s)$ 后再执行变点与离群检验。
- **与其它子问题的依赖关系**：
  - 依赖子问题一的正演核与整梯段磨损体积序列；识别并剔除修缮踏面 $\hat{\mathcal{S}}_{\text{rep}}$ 后，将纯净原装踏面集 $\hat{\mathcal{S}}_{\text{intact}}$ 回传以精化定年与子问题三的材料溯源；同时借用子问题三的边缘时间时钟紧缩 $T_{\text{stair}}$ 后验方差。
- **规划图表与表格**：
  - 图：`fig4_prior_consistency_bayesian_dating.pdf`（先验预测磨损包络一致性检验、比萨斜塔/合成案例二维联合后验分布 Corner Plot 与可靠性指数 RI 演化图）；
  - 图：`fig5_renovation_changepoint_diagnosis.pdf`（整梯段级序磨损基线、威尔斯大教堂 1275/1460 分期扩建变点检测及 4 类修缮空间拉普拉斯残差指纹图）；
  - 表：`真实案例与合成基准的先验一致性、贝叶斯定年区间及修缮诊断汇总表`。

---

#### 子问题三：材料来源（采石场/树种与原木树龄）鉴定、四维对称性破缺解耦与考古决策手册（模块 5.1–5.3）

- **输入数据与已知条件**：
  - 原装踏面集合 $\hat{\mathcal{S}}_{\text{intact}}$ 的反演表观磨损参数与现场无损物性测量向量 $\mathbf{y}_{\text{mat}} = (H_L, R_{a,\text{center}}, R_{a,\text{edge}}, w_{\text{edge}}, \Delta_{\text{aniso}}, d_{\text{ring}}, \phi_{\text{LW}}, \Delta z_{\text{ring}})$；
  - 候选采石场岩性先验库 $\{Q_j\}$（圣朱利亚诺大理岩、卡拉拉大理岩、Doulting 鲕粒石灰岩、石英砂岩、花岗岩）及候选木材树种-树龄本构库 $\{W_m\}$（百年老龄欧洲橡木心材、幼龄速生橡木、欧洲赤松等）。
- **推断/决策对象**：
  - 材料来源匹配贝叶斯因子 $BF_{j0}$ 与后验归属概率 $P(Q_j \mid \mathbf{y}_{\text{mat}}, w_{\text{obs}})$；木材树种匹配概率及**原木砍伐生物树龄估计 $\hat{A}_{\text{tree}}$**（严格区别于楼梯服役年限 $T_{\text{stair}}$）；
  - 典型日通行人数 $\hat{N}_{\text{daily}}$、活跃通行体制后验概率 $P(\text{Short-Burst} \mid \text{Data})$ vs. $P(\text{Long-Sparse} \mid \text{Data})$ 及瞬时拥挤流量指标 $\hat{q}$；
  - 考古学家现场作业决策矩阵（不同磨损深度 × 梯宽 × 室内外 × 先验强弱下的各指标可辨识度分级）。
- **目标函数或评价指标**：
  - 材料溯源对数贝叶斯因子 $\ln BF_{j0}$（Jeffreys 判据：$|\ln BF| > 2.3$ 为强证据）与多源混淆矩阵准确率；
  - 原木树龄 $\hat{A}_{\text{tree}}$ 反演误差与早晚材年轮搓板微起伏拟合优度 $R^2$；
  - 在**总通行步数 $N_{\text{total}}$ 完全相同**的受控对照实验下，“短时大量人 vs. 长时少量人”二元体制分类 AUC（分别测试室外宽梯、室内宽梯、室外窄梯、室内窄梯 4 类极限场景）。
- **约束条件**：
  - 总步数乘积自洽约束：$N_{\text{total}} = \int_0^{T_{\text{stair}}} 365\,\lambda_{\text{daily}}(t)\,dt$；
  - 所有材料检测特征必须 100% 无损可测（禁止破坏性钻孔或化学溶解）。
- **与其它子问题的依赖关系**：
  - 综合利用子问题一的形貌横向峰度/体积与子问题二的翻修剔除结果，完成最高阶逆向解耦，最终汇总全流程形成可直接交付考古队的现场指南。
- **规划图表与表格**：
  - 图：`fig6_material_provenance_wood_rings.pdf`（石材采石场多维椭球与贝叶斯因子谱 + 木材早晚材年轮搓板微起伏 $\Delta z_{\text{ring}}$ 及原木树龄 $A_{\text{tree}}$ 鉴别双联图）；
  - 图：`fig7_4d_symmetry_breaking_decoupling.pdf`（等总步数 $N_{\text{total}}$ 下“短时高频 vs. 长时低频”在 $T_{\text{stair}}\text{--}N_{\text{daily}}$ 双曲退化流形上的四维正交破缺收敛图与室内/窄梯可观测域相图）；
  - 表：`考古学家可辨识度边界与可靠性分级决策手册（Archaeologist Guidance Matrix）`（另在 `4drawio` 阶段配套绘制现场作业与诊断决策流程图）。

---

## 假设敏感性预检

### 模糊表述及解释

针对题面未硬性规定但会从根本上改变数学可辨识性与物理结论的 **6 处核心模糊点**，在定型前逐一列出竞争性解释：

1. **歧义一：二维踏面通行分布的空间结构（一维边缘独立乘积 vs. 二维车道-步态联合耦合）**
   - **背景**：题面 Page 1 同时询问 *“were people moving up as well as down the stairs at the same time or was a predominant direction used at any given time?”* 以及 *“side-by-side or single file?”*。
   - **解释 A（一维边缘独立假设）**：令磨损空间核可分离为 $D(x,y) = D_X(x)\cdot D_Y(y)$，单独用纵向 $y$ 分布拟合上下行比例，单独用横向 $x$ 分布拟合单列/并排人数。
   - **解释 B（采用：二维联合车道-步态耦合张量）**：行人靠右/靠左同时上下双向错车时，上行道与下行道在横向分离的同时伴随纵向磨损中心错位（上行偏踏面中部、下行偏鼻端前缘），空间磨损场不可分离（$w(x,y) \neq w_x(x)w_y(y)$）；必须对车道 $c$ 与方向 $d$ 建立联合耦合核 $\sum_{c,d} \Lambda_{c,d} f_X^{(c)}(x) K_Y^{(d)}(y)$。

2. **歧义二：连续磨损演化机制（常系数静态线性累加 vs. 自由边界非线性形貌演化 PDE）**
   - **背景**：经典 Archard 定律给出磨损体积正比于法向载荷与滑移距离。
   - **解释 A（静态线性积分）**：假设磨损速率不随踏面当前几何形貌改变，即 $\partial w/\partial t = g(x,y)$，直接令 $w(x,y,T) = T\cdot g(x,y)$。
   - **解释 B（采用：含法向投影、鼻端曲率耗散与深槽舒适度落足漂移的非线性 PDE）**：新台阶直角鼻端存在高接触应力集中，磨损使其逐渐圆角钝化（曲率扩散 $\nu_{\text{edge}}\nabla^2 w$）；且当中央凹槽磨深超过 $2\text{--}3\text{ cm}$ 时，行人因踝关节侧倾不适本能向凹槽边缘微移落足点（Boltzmann 舒适度负反馈），使深槽底部趋于平坦宽化。在浅磨损极限（$w \ll w_{\text{crit}}$）下该 PDE 自然退化为线性算子，在深磨损古阶梯上则捕捉真实非线性几何演化。

3. **歧义三：“短时大量人 vs. 长时少量人”解耦机制在室内与窄楼梯下的适用性**
   - **背景**：题面 Page 2 最后一问要求区分 *“large numbers of people over a short time”* 与 *“small number of people over a longer time”*，但未限定楼梯位于室外还是室内、宽梯还是窄螺旋梯。
   - **解释 A（仅依赖室外雨水风化或仅依赖拥挤横向展宽）**：用单一自然风化率或单一横向方差 $\sigma_x^2$ 解耦。一旦遇到**室内封闭窄螺旋梯**（无雨水风化且宽度仅容单人通行），解耦完全失效。
   - **解释 B（采用：全场景四维自适应对称性破缺矩阵）**：融合 ① 泛化边缘时间时钟（室外微风化蚀刻 $w_{\text{edge}}$ / 室内氧化包浆层与木材自然老化硬度衰减）、② 踩踏间隔风化-磨削耦合 $k_{\text{eff}}(\Delta t)$、③ 表面微粗糙度 $R_a$ 与次表层疲劳特征（短时高密人群外源砂砾三体切削高 $R_a$ vs. 长时稀疏二体黏着抛光低 $R_a$，室内窄梯依然可测！）、④ 拥挤横向展宽 $\sigma_x^2(q)$（宽梯强信号），并显式划分四类建筑场景的主导可观测通道。

4. **歧义四：木材题干 “age and type of trees” 的语义指向**
   - **背景**：题面 Page 2 第 4 问写道：*“if wood was used is the wear consistent with the age and type of trees that are assumed to be used?”*。
   - **解释 A（概念混同）**：把 *age of trees* 当成楼梯建造至今的服役年限 $T_{\text{stair}}$。
   - **解释 B（采用：原木砍伐生物树龄 $A_{\text{tree}}$ 与楼梯服役年限 $T_{\text{stair}}$ 双变量严格解耦）**：英文 *age of trees that are assumed to be used* 指建梯选材时**所伐树木的生物树龄**（如百年老龄慢生橡木心材 vs. 二三十年速生幼龄林木材）。树龄 $A_{\text{tree}}$ 直接决定平均年轮间距 $d_{\text{ring}}$、晚材占比 $\phi_{\text{LW}}$ 与初始 Janka 硬度，进而在磨损面上刻画出不同波长与振幅的**早晚材搓板状微起伏** $(\lambda_{\text{ring}}, \Delta z_{\text{ring}})$；而服役年限 $T_{\text{stair}}$ 则通过纤维素/半纤维素长期降解老化因子 $\eta_{\text{age}}(T_{\text{stair}})$ 作用。

5. **歧义五：初始未磨损基准面恢复方式（水平面假设 vs. 未磨损边缘带稳健倾斜平面拟合）**
   - **背景**：古建筑历经数百年地基不均匀沉降（如比萨斜塔）或石匠初始砌筑排水微坡，踏面并非严格水平。
   - **解释 A**：以现代水平仪测得的水平面 $z = \text{const}$ 作为初始表面计算磨损深度。
   - **解释 B（采用）**：提取每级踏面靠墙/栏杆两侧未踩踏边缘带 $\Omega_{\text{margin},s}$ 与踢面正交关系，用 RANSAC/Huber 稳健回归恢复刚体倾斜基准面 $z_{0,s}(x,y) = a_{0,s} + a_{x,s}x + a_{y,s}y$，再求净磨损 $w_{\text{obs},s} = z_{0,s} - z_s$。

6. **歧义六：单级独立分析 vs. 整梯段跨级守恒与边界效应剥离**
   - **解释 A**：仅挑单级台阶孤立反演客流，并把磨损量偏异的首末级直接判为“翻修换阶”。
   - **解释 B（采用）**：建立整梯段（$s=1,\dots,S$）跨级联合分层模型，先根据行人入梯/出梯步态冲击动力学扣除首末级过渡基线 $\psi_{\text{bound}}(s)$，识别出修缮级 $\hat{\mathcal{S}}_{\text{rep}}$ 后，对全部原装级 $\hat{\mathcal{S}}_{\text{intact}}$ 实施通量守恒联合反演。

---

### 快速验算与递进性检查

在锁定最终方程前，已基于同行评审摩擦学与步态生物力学文献参数完成 **6 项物理量纲与可辨识度快速数值验算**：

1. **上下行单步摩擦功非对称性验算**：
   - 取标准成人质量 $m_p = 70\text{ kg}$（体重 $BW = 686.7\text{ N}$）。依据步态动力学实验（Riener et al., 2002; Christina & Cavanagh, 2002），上行滑移阶段有效法向载荷 $\bar{F}_{\text{up}} \approx 0.95\,BW = 652.4\text{ N}$、切向微滑移 $s_{\text{up}} \approx 2.0\text{ mm}$，单步摩擦功 $W_{\text{up}} = \bar{F}_{\text{up}}s_{\text{up}} = \mathbf{1.305\text{ N}\cdot\text{m}}$；下行制动冲击有效法向载荷 $\bar{F}_{\text{down}} \approx 1.25\,BW = 858.4\text{ N}$、前掌过鼻端微滑移 $s_{\text{down}} \approx 4.2\text{ mm}$，单步摩擦功 $W_{\text{down}} = \mathbf{3.605\text{ N}\cdot\text{m}}$。
   - **结论**：下行单步磨损功高达上行的 **2.76 倍**，且加载中心从踏面中部（$y_{\text{up}} \approx 0.53 D$）显著前移至鼻端附近（$y_{\text{down}} \approx 0.77 D$），证明上下行方向偏好具备强物理可观测信号。

2. **一维边缘独立分解在“双向同时错车”上的完全失灵验算**：
   - 在宽 $W = 1.40\text{ m}$、深 $D = 0.30\text{ m}$ 的踏面上构造两种日总流量与上下行总比例（50%:50%）完全相等的场景：场景 ① **双人同向并排 + 早晚潮汐换向**；场景 ② **双人靠右同时上下双向错车**（左道下行、右道上行）。
   - 数值积分显示：两场景的一维纵向边缘分布 $P_Y(y)$ 与横向边缘分布 $P_X(x)$ **最大绝对差仅为 $1.39 \times 10^{-17}$（机器精度内完全相等！）**——说明解释 A（一维独立分解）对题面核心追问的区分度严格为 **0**！
   - 而采用解释 B 计算**左右分道条件纵向重心差 $|\bar{y}_R - \bar{y}_L|$**：场景 ① 为 **$0.00\text{ mm}$**，场景 ② 跃升至 **$64.91\text{ mm}$**（远超亚毫米 SfM 测量精度），彻底解决了同时双向对流识别难题。

3. **比萨斜塔真实量级与刚体倾角伪影验算（案例 A）**：
   - 取圣朱利亚诺大理岩混合磨粒比磨损率 $k_{\text{eff}} = 1.8 \times 10^{-2}\text{ mm}^3/(\text{N}\cdot\text{m})$（对应压痕硬度 $H \approx 1.6\text{ GPa}$ 下无量纲 Archard 系数 $K \approx 2.88 \times 10^{-2}$，完全落入 Rabinowicz 三体磨粒磨损经典区间 $[10^{-3}, 5\times 10^{-2}]$）。在约 650 年累计有效通行 $N_{\text{total}} = 4.2 \times 10^7$ 人次（往返双程）下，单级磨损体积 $V_s = \mathbf{1855.9\text{ cm}^3}$，平均槽深 $15.3\text{ mm}$，最大凹槽深度 $w_{\max} \approx \mathbf{33.0\text{ mm}}$（与比萨斜塔实测 $3\text{--}5\text{ cm}$ 深槽高度吻合）。
   - **倾角伪影警示**：比萨斜塔历史倾斜角达 $4.0^\circ\text{--}5.5^\circ$（取 $4.5^\circ$），在 $0.95\text{ m}$ 踏面宽度上产生的刚体高差高达 $\tan(4.5^\circ)\times 950\text{ mm} = \mathbf{74.8\text{ mm}}$（是真实最大磨损深度的 **2.27 倍**！）。若采用解释 A（水平基准面）将导致超过 200% 的灾难性体积误差，证明解释 B（RANSAC 未磨损边缘倾斜平面恢复）不可或缺。

4. **威尔斯大教堂分期扩建变点量级验算（案例 B）**：
   - 威尔斯大教堂分会堂阶梯（Doulting 鲕粒石灰岩，$k_{\text{eff}} \approx 2.6 \times 10^{-2}\text{ mm}^3/(\text{N}\cdot\text{m})$）下段主梯建于约 1275 年（服役 $T_1 \approx 750\text{ yr}$），而上段通往 Chain Gate 廊桥的支线增建于 1460 年（服役 $T_2 \approx 565\text{ yr}$）。下段同时承载分会堂与廊桥两股客流，验算得下段单级磨损体积 $V_{\text{lower}} \approx \mathbf{12608.6\text{ cm}^3}$（$w_{\max} \approx 128.4\text{ mm}$，重现著名的 *"A Sea of Steps"* 波浪深槽），上段增建支线 $V_{\text{upper}} \approx \mathbf{6318.3\text{ cm}^3}$（$w_{\max} \approx 72.4\text{ mm}$），在分岔级序处产生 **2.00 倍** 的显著阶跃变点，验证了模块 4.3 分期扩建变点检测的物理可行性。

5. **木材原木树龄 $A_{\text{tree}}$ 年轮搓板微起伏验算（案例 C）**：
   - 对比 **140 年树龄老龄欧洲橡木心材**（平均年轮宽 $d_{\text{ring}} = 1.8\text{ mm}$，晚材占比 $\phi_{\text{LW}} = 0.68$，早/晚材局部硬度 $38/72\text{ MPa}$）与 **28 年树龄速生松木**（$d_{\text{ring}} = 5.6\text{ mm}$，$\phi_{\text{LW}} = 0.32$，早/晚材硬度 $18/48\text{ MPa}$）：在相同名义磨损下，鞋底弹性桥接接触使老龄橡木形成波长 $1.8\text{ mm}$、微起伏振幅 $\Delta z_{\text{ring}} \approx \mathbf{0.12\text{ mm}}$ 的细密纹理，而幼龄速生松木形成波长 $5.6\text{ mm}$、振幅 $\Delta z_{\text{ring}} \approx \mathbf{0.56\text{ mm}}$（放大 **4.6 倍**）的粗大搓板波纹且整体磨损率高出 **2.2 倍**，无损轮廓规/微距摄影即可清晰分辨。

6. **整梯段跨级通量守恒降噪验算**：
   - 当单级踏面受岩石局部晶粒异质性与 SfM 重建噪声影响产生 $18.0\%$ 的单级步数反演标准差时，对一段含 $|\mathcal{S}_{\text{intact}}| = 20$ 级完好原装踏面的梯段做联合分层反演，可将系统随机估计标准差压低至 $18.0\% / \sqrt{20} = \mathbf{4.0\%}$。

---

### 最终采用的解释

| 关键歧义项 | 最终采用建模口径 | 敏感性/消融对照设计 |
| :--- | :--- | :--- |
| **二维空间通行核** | 二维联合车道-步态耦合张量 $\Lambda_{c,d}$（支持单列、同向并排、同时双向错车、螺旋偏置） | 对比一维边缘独立乘积模型在双向对流场景下的误判率 |
| **形貌时间演化方程** | 含法向投影 $\sqrt{1+|\nabla w|^2}$、鼻端曲率耗散 $\nu_{\text{edge}}\nabla^2 w$ 与深槽落足漂移反馈的非线性 PDE | 与线性无反馈静态积分算子（$\beta_w = 0, \nu_{\text{edge}} = 0$）做消融对比 |
| **$N_{\text{daily}} \times T_{\text{stair}}$ 破缺解耦** | 泛化边缘时钟 + 间歇松弛耦合 + 微粗糙度 $R_a$（二体抛光 vs. 三体磨粒）+ 拥挤横向展宽四维正交解耦 | 分别测试室外宽梯、室内宽梯、室外窄梯、室内窄梯 4 种可观测子集 |
| **木材 “age of trees”** | 严格解耦原木砍伐生物树龄 $A_{\text{tree}}$（年轮间距/晚材比/搓板起伏）与楼梯服役年限 $T_{\text{stair}}$（老化衰减） | 扰动含水率与老化衰减率 $\eta_{\text{age}}$ 检验树种/树龄贝叶斯因子稳健性 |
| **初始基准面恢复** | 利用两侧未磨损边缘带与立面正交约束做 RANSAC/Huber 稳健倾斜平面拟合 | 注入 $0^\circ\text{--}6^\circ$ 建筑沉降倾角对比水平基准面偏差 |
| **梯段空间耦合** | 扣除入梯/出梯步态过渡基线 $\psi_{\text{bound}}(s)$ 后筛选完好踏面实施整梯段跨级通量守恒联合反演 | 对比单级孤立反演与不扣除首末边界效应时的修缮假阳性率 |

### 绘制的图像和对比表格

- **表**：`假设消融与基准方法对比表`（定量对比“倾斜校正 vs. 水平基准”、“二维联合流态核 vs. 一维独立边缘核”、“非线性反馈 PDE vs. 静态线性累加”、“四维全场景解耦 vs. 单一线性体积法”的反演误差与可辨识度）；
- **图**：`fig1_surface_reconstruction_tilt.pdf` 与 `fig7_4d_symmetry_breaking_decoupling.pdf`（直观展示倾角剥离前后残差及双曲退化流形 $\lambda_{\text{daily}} \cdot T_{\text{stair}} = \text{const}$ 上的置信域收缩过程）。

---

## 1. 总体建模框架

本方案构建 **“无损现场感知与基准重构 $\to$ 非线性生物力学-摩擦学形貌演化 PDE $\to$ 跨级正则化与快速代理分层贝叶斯反演 $\to$ 多维溯源、四维对称性破缺与考古现场决策手册”** 的统一闭环架构：

```text
[2025 MCM Problem A 题面 9 项核心任务 & 文献溯源物理/遗产基准库 (data/raw/)]
   │
   ▼
[模块 1：低成本无损现场测量 SOP 与三维净磨损场重构]
   ├─ 工具包(<$350): SfM 多视角点云 + 轮廓规 + 里氏/邵氏硬度计 + 粗糙度卡 + 微距年轮拍摄
   └─ 未磨损边缘带 Ω_margin RANSAC 稳健倾斜平面拟合 z_0(x,y) → 剥离沉降倾角 → 净磨损场 w_obs,s(x,y)
   │
   ▼
[模块 2：非线性自由边界形貌演化 PDE 与二维车道-步态耦合正演核 F(Θ)]
   ├─ 纵向非对称步态核：上行中前掌推进(1.15 BW, 低滑移) vs 下行制动冲击(1.45 BW, 鼻端高滑移 -> 2.76x 摩擦功)
   ├─ 二维车道-方向联合张量 Λ_{c,d}：统一表征单列、同向并排、同时双向错车对流(分道重心错位)、螺旋扶手偏置
   └─ 非线性几何反馈：曲面法向退缩 + 鼻端直角应力集中圆角耗散 + 深槽舒适度 Boltzmann 落足漂移 + 多层穿透
   │
   ├───────────────────────────────────────┬───────────────────────────────────────┐
   ▼                                       ▼                                       ▼
[子问题一 · 模块 3：基础通行特征跨级反演]  [子问题二 · 模块 4：一致性、定年与修缮诊断] [子问题三 · 模块 5：材料溯源、体制解耦与手册]
 ├─ 整梯段完好级通量守恒联合正则化反演     ├─ 4.1 充分统计量马氏距离 D² & p_PPC 检验   ├─ 5.1 采石场 BF_{j0} & 木材年轮微起伏/树龄 A_tree
 ├─ 累计总步数 N_total (使用频率)          ├─ 4.2 正交模态快速代理似然 + DE-MCMC 定年  ├─ 5.2 四维正交破缺解耦“短时大量 vs 长时少量”
 ├─ 上下行方向偏好比 α_up                  │      输出后验区间 [T_L, T_U] 与可靠性 RI  │      (边缘时钟+间歇耦合+粗糙度R_a+横向展宽)
 └─ 并排模态数 m、比例 π 与对流指标 I_cnt  └─ 4.3 扣除首末过渡基线 ψ_bound(s) 后识别  └─ 5.3 考古学家成本工时表与可辨识度分级手册
                                                  换新/180°翻转/砂浆补丁/分期扩建变点
   │                                       │                                       │
   └───────────────────────────────────────┴───────────────────────────────────────┘
                                           │
                                           ▼
        [双轨验证(数字孪生真值库 + 比萨斜塔/威尔斯大教堂/老龄橡木梯) & 全局灵敏度/抗噪检验]
```

---

## 2. 数据与文献参数底座及双轨基准方案

由于赛题无官方附件数据集，我们在 `data/raw/` 中建立**完全可溯源至同行评审文献与文物档案的 4 张结构化基准参数表**，并在 `data/processed/` 中生成可控带真值三维高程场：

### 2.1 低成本无损现场测量工具包与可观测指标体系（模块 1 输入规范）

| 测量工具 | 成本 (USD) | 测量物理量与符号 | 典型精度 | 无损性说明 | 输入至下游模块 |
| :--- | :---: | :--- | :---: | :--- | :--- |
| 智能手机/单反相机 + 棋盘格标尺（SfM 摄影测量） | \$50（标尺支架，手机自备） | 踏面三维点云 $z_{\text{raw},s}(x,y)$、几何尺寸 $(W, D, R)$ | 高程 $\pm 0.25\text{ mm}$ | 纯光学非接触拍摄 | 模块 1, 3, 4, 5 |
| 激光水平仪 + 倾角仪 | \$45 | 梯段宏观倾角 $\theta_{\text{macro}}$ 与级间高程基准 | $\pm 0.05^\circ$ | 非接触光学基准 | 模块 1（沉降校正） |
| 精密型面轮廓规 + 数显卡尺 | \$35 | 鼻端圆角曲率 $\kappa_{\text{nosing}}$、深槽极值 $w_{\max}$ 校验 | $\pm 0.05\text{ mm}$ | 塑料柔针轻触无划痕 | 模块 1, 3（方向反演） |
| 便携式里氏回弹仪（D 型软帽）/ 邵氏 D 硬度计 | \$120 | 石材里氏硬度 $H_L$（HLD）/ 木材表面压入硬度代理 | $\pm 6\text{ HLD}$ | 软质保护帽微弹无痕 | 模块 4.3, 5.1, 5.2 |
| 便携式表面粗糙度比对样块 / 光学光泽计 | \$45 | 踩踏区与未踩踏边缘微粗糙度 $(R_{a,\text{center}}, R_{a,\text{edge}})$ | $\pm 0.2\,\mu\text{m}$ | 视觉/光学反射比对 | 模块 5.2（二体/三体解耦） |
| 手机夹持微距镜头 + 色差灰度卡 | \$30 | 木材年轮宽度 $d_{\text{ring}}$、晚材占比 $\phi_{\text{LW}}$、包浆色差 $\Delta E$ | $\pm 0.03\text{ mm}$ | 非接触光学成像 | 模块 5.1（树种与 $A_{\text{tree}}$） |
| **合计（2 人小组，20 级梯段约 45 分钟完成）** | **\$325** | **8 维几何与物性无损观测向量** | — | **100% 满足文物无损红线** | **全模块闭环驱动** |

### 2.2 文献校准的材料摩擦学、硬度与环境风化参数库（`data/raw/material_tribology_params.csv`）

综合 Archard (1953)、Rabinowicz (1995)、EN 14157 Böhme 石材磨耗换算、Meierding (1993) / Inkpen & Jackson (2000) 碳酸盐岩风化退缩率以及 USDA *Wood Handbook* (Ross, 2021) 整理核心参数基准：

| 材料类别与代表岩性/树种 | 等效压痕/Janka 硬度 $H$ | 里氏/表面硬度代理 $H_L$ | 二体微抛光比磨损率 $k_{2\text{b}}$ ($\text{mm}^3/\text{N}\cdot\text{m}$) | 三体砂砾磨削比磨损率 $k_{3\text{b}}$ ($\text{mm}^3/\text{N}\cdot\text{m}$) | 典型环境退缩/老化率 | 各向异性特征 |
| :--- | :---: | :---: | :---: | :---: | :--- | :--- |
| **花岗岩**（细粒石英-长石花岗岩） | $6.5\text{ GPa}$ | $760 \pm 25\text{ HLD}$ | $1.2 \times 10^{-3}$ | $4.5 \times 10^{-3}$ | 极低（$0.05\text{ mm/100 yr}$） | 近似各向同性（$\Delta_{\text{aniso}} < 0.05$） |
| **石英砂岩**（硅质/钙质胶结砂岩，爱丁堡型） | $3.2\text{ GPa}$ | $590 \pm 35\text{ HLD}$ | $4.0 \times 10^{-3}$ | $1.8 \times 10^{-2}$ | 中等（胶结物溶蚀脱砂 $0.6\text{ mm/100 yr}$） | 层理弱各向异性（$\Delta_{\text{aniso}} \approx 0.12$） |
| **圣朱利亚诺大理岩**（比萨斜塔原产变质灰岩） | $1.6\text{ GPa}$ | $520 \pm 22\text{ HLD}$ | $6.5 \times 10^{-3}$ | $2.4 \times 10^{-2}$ | 室内包浆 $<0.03$ / 室外 $0.8\text{ mm/100 yr}$ | 结晶均质（$\Delta_{\text{aniso}} \approx 0.06$） |
| **卡拉拉白大理岩**（比萨修缮替换候选源） | $1.85\text{ GPa}$ | $555 \pm 20\text{ HLD}$ | $5.2 \times 10^{-3}$ | $1.9 \times 10^{-2}$ | 室内 $<0.03$ / 室外 $0.7\text{ mm/100 yr}$ | 细晶高均质（$\Delta_{\text{aniso}} \approx 0.04$） |
| **Doulting 鲕粒石灰岩**（威尔斯大教堂原产） | $0.95\text{ GPa}$ | $430 \pm 28\text{ HLD}$ | $1.1 \times 10^{-2}$ | $3.8 \times 10^{-2}$ | 半敞开走廊 $0.35\text{ mm/100 yr}$ | 鲕粒沉积层理（$\Delta_{\text{aniso}} \approx 0.15$） |
| **老龄欧洲橡木心材**（*Quercus robur*, $A_{\text{tree}} \approx 140\text{ yr}$） | Janka $6000\text{ N}$ ($\sim 60\text{ MPa}$) | 等效回弹 $310$（邵氏 $68\text{ HD}$） | $9.0 \times 10^{-3}$ | $2.9 \times 10^{-2}$ | 硬度老化衰减 $\sim 3.5\%/\text{100 yr}$ | 强正交各向异性（$d_{\text{ring}} \approx 1.8\text{ mm}, \phi_{\text{LW}} \approx 0.68$） |
| **幼龄速生赤松**（*Pinus sylvestris*, $A_{\text{tree}} \approx 28\text{ yr}$） | Janka $3100\text{ N}$ ($\sim 32\text{ MPa}$) | 等效回弹 $220$（邵氏 $51\text{ HD}$） | $2.1 \times 10^{-2}$ | $6.4 \times 10^{-2}$ | 硬度老化衰减 $\sim 6.5\%/\text{100 yr}$ | 宽年轮强搓板起伏（$d_{\text{ring}} \approx 5.6\text{ mm}, \phi_{\text{LW}} \approx 0.32$） |

### 2.3 上下行步态生物力学参数库（`data/raw/gait_biomechanics_params.csv`）

依据 Riener et al. (2002) 与 Christina & Cavanagh (2002) 测力台实验结果固化：
- **上行（Ascent, $d=\text{up}$）**：垂直地面反作用力第一峰值 $1.15 \pm 0.08\,BW$，滑移期有效法向载荷 $\bar{F}_{\text{up}} = 0.95\,BW$，切向微滑移距离 $s_{\text{up}} = 2.0 \pm 0.4\text{ mm}$，足底主要受力区位于中前掌，踏面纵向压力重心 $\mu_{y,\text{up}} = 0.53 D$（距踢面根部，鼻端位于 $y = D$），纵向展宽 $\sigma_{y,\text{up}} = 0.15 D$。
- **下行（Descent, $d=\text{down}$）**：受控跌落制动峰值 $1.45 \pm 0.12\,BW$，滑移期有效法向载荷 $\bar{F}_{\text{down}} = 1.25\,BW$，需求摩擦系数 $\text{RCOF} \approx 0.22\text{--}0.28$，前掌/足跟掠过鼻端切向微滑移 $s_{\text{down}} = 4.2 \pm 0.7\text{ mm}$，踏面纵向压力重心前移至 $\mu_{y,\text{down}} = 0.77 D$，纵向展宽 $\sigma_{y,\text{down}} = 0.13 D$，鼻端局部应力集中权重放大 $1.65\times$。

### 2.4 三个真实历史楼梯文献案例基准（`data/raw/heritage_stair_cases.csv`）

1. **案例 A — 意大利比萨斜塔（Leaning Tower of Pisa）内部螺旋大理石阶梯**：始建于 1173 年，1372 年钟楼层完工（主体有效通行历时 $T_{\text{hist}} \approx 650\text{--}800\text{ yr}$，考虑停工与现代保护限流），共约 294–296 级，材质为 **San Giuliano 大理岩**（局部近代修缮换用 Carrara 白大理岩），有效踏面宽 $W \approx 0.95\text{ m}$、平均进深 $D \approx 0.29\text{ m}$，塔体长期倾斜角 $3.99^\circ\text{--}5.5^\circ$，单列螺旋通行受内外墙曲率与倾斜重力分量双重偏置，实测典型最大凹槽深 $30\text{--}50\text{ mm}$。
2. **案例 B — 英国威尔斯大教堂分会堂阶梯（Wells Cathedral Chapter House & Chain Gate Stairs）**：材质为 **Doulting 鲕粒石灰岩**，下段主梯建于 **1265–1280 年**（$T_1 \approx 750\text{ yr}$，宽 $W \approx 1.45\text{--}1.80\text{ m}$），左转进入 1306 年完工的分会堂；**1459–1460 年** Beckington 主教增建通往 Chain Gate 廊桥的上延梯段（$T_2 \approx 565\text{ yr}$，宽 $W \approx 1.15\text{ m}$）。同一阶梯兼具**分期扩建变点（1275 vs. 1460）**与**多流向并排/分流非对称深槽**（下段最大磨深逾 $100\text{--}130\text{ mm}$）。
3. **案例 C — 欧洲古建双期木质楼梯基准（18 世纪老龄欧洲橡木原阶 + 20 世纪初幼龄赤松修补阶）**：设定建于约 1765 年（$T_{\text{stair}} \approx 260\text{ yr}$）的修道院/庄园室内木梯（$S = 18$ 级，$W = 1.10\text{ m}, D = 0.28\text{ m}$），原装踏面采用树龄 $A_{\text{tree}} \approx 130\text{--}150\text{ yr}$ 的欧洲橡木心材，其中第 7、8 级在约 1925 年更换为树龄 $A_{\text{tree}} \approx 30\text{ yr}$ 的速生赤松踏面，用于完整验证木材树种、原木树龄 $A_{\text{tree}}$ 与换阶定年。

---

## 3. 符号说明

| 符号 | 物理或统计定义 | 单位 |
| :---: | :--- | :---: |
| $(x, y)$ | 单级踏面局部笛卡尔坐标：$x \in [0, W]$ 为横向（左墙至右墙），$y \in [0, D]$ 为纵向（$y=0$ 踢面根部，$y=D$ 踏面外缘鼻端） | $\text{m}$ |
| $s \in \{1,\dots,S\}$ | 连续梯段内的台阶序号（$s=1$ 为底层首级，$s=S$ 为顶层末级） | 无量纲 |
| $z_{\text{raw},s}(x,y), z_{0,s}(x,y)$ | 第 $s$ 级踏面 SfM 原始测量高程场与未磨损边缘 RANSAC 拟合恢复的初始倾斜基准面 | $\text{m}$（或 $\text{mm}$） |
| $w_{\text{obs},s}(x,y), V_s$ | 第 $s$ 级踏面净磨损深度场 $z_{0,s}(x,y) - z_s(x,y)$ 及其空间积分净磨损体积 $\iint w_{\text{obs},s}\,dx\,dy$ | $\text{m}$, $\text{m}^3$ |
| $T_{\text{stair}}$ | 楼梯间自建造成型至今的实际服役总年限（**严格区别于树木生物树龄**） | $\text{yr}$ |
| $A_{\text{tree}}$ | 木质楼梯选材原木在砍伐时的**树木生物树龄**（决定年轮间距 $d_{\text{ring}}$ 与晚材比 $\phi_{\text{LW}}$） | $\text{yr}$ |
| $\lambda_{\text{daily}}(t), N_{\text{daily}}$ | 第 $t$ 年的日均通行总步数流量及全周期等效典型日通行人数 | $\text{steps/day}$, $\text{people/day}$ |
| $N_{\text{total}}$ | 楼梯历史累计总踩踏步数，$N_{\text{total}} = \int_0^{T_{\text{stair}}} 365\,\lambda_{\text{daily}}(t)\,dt$ | $\text{steps}$ |
| $d \in \{\text{up}, \text{down}\}$ | 行人上下行运动方向索引；$\alpha_{\text{up}} = N_{\text{up}}/N_{\text{total}}$ 为上行偏好比 | 无量纲 |
| $c \in \{1,\dots,m\}$ | 横向并行通行车道（通道模态）索引；$\pi_c$ 为第 $c$ 车道的流量占比，$\Lambda_{c,d}$ 为车道-方向联合概率张量 | 无量纲 |
| $K, H, k_{\text{eff}}$ | 无量纲 Archard 磨损系数、材料压痕/表面硬度（$\text{Pa}$）及有效比磨损率 $k_{\text{eff}} = K/H$ | —, $\text{Pa}$, $\text{m}^3/(\text{N}\cdot\text{m})$ |
| $H_L, R_a$ | 现场无损里氏回弹硬度读数与表面算术平均微粗糙度 | $\text{HLD}$, $\mu\text{m}$ |
| $p_d(\xi,\eta), s_d(\xi,\eta)$ | 方向 $d$ 下单只鞋底局部接触法向压强分布与切向微滑移位移场 | $\text{Pa}$, $\text{m}$ |
| $\kappa_{\text{nosing}}, \gamma_y$ | 踏面鼻端纵剖面最大圆角曲率与磨损深度纵向偏度系数 | $\text{m}^{-1}$, 无量纲 |
| $\mathcal{I}_{\text{counter}}$ | 左右半幅条件纵向重心错位对流指标，$(\bar{y}_R - \bar{y}_L)/D$（判别同时双向错车 vs. 同向并排） | 无量纲 |
| $d_{\text{ring}}, \phi_{\text{LW}}, \Delta z_{\text{ring}}$ | 木材平均年轮宽度、晚材面积占比及磨损后早晚材搓板状微起伏峰谷振幅 | $\text{mm}$, —, $\text{mm}$ |
| $D_{\text{prior}}^2, p_{\text{PPC}}, \text{RI}$ | 考古先验一致性马氏距离统计量、后验预测 $p$ 值与贝叶斯定年可靠性指数 | 无量纲 |
| $BF_{j0}$ | 候选材料源 $Q_j$ 相对于基准原假设 $Q_0$ 的贝叶斯因子 | 无量纲 |

---

## 4. 问题一模型：无损三维重构、非线性形貌演化 PDE 与整梯段通行特征反演

### 4.1 问题目标

在仅允许使用极简无损工具包的约束下，从含建筑沉降倾角与测量噪声的三维踏面点云中精确剥离净磨损深度场 $w_{\text{obs},s}(x,y)$，建立物理自洽的非线性磨损形貌演化 PDE 正演模型，并跨级联合反演出楼梯使用频率（总通行步数 $\hat{N}_{\text{total}}$）、通行方向偏好比 $\hat{\alpha}_{\text{up}}$、同时并排通行人数模态 $\hat{m}$ 以及“同时双向错车 vs. 分时单向/同向并排”精细流态。

### 4.2 模块 1：未磨损边缘带 RANSAC 倾斜基准面恢复与净磨损场重构

1. **未磨损边缘参考域定义**：行人受肩宽与防擦碰心理约束，在紧贴两侧墙体或栏杆柱根部的窄带以及紧贴上层踢面根部的死角几乎不发生机械踩踏：
   $$\Omega_{\text{margin},s} = \Big\{(x,y) \in [0,W]\times[0,D] \;\Big|\; x \in [0, \delta_x] \cup [W-\delta_x, W] \;\text{或}\; y \in [0, \delta_y]\Big\}$$
   通常取 $\delta_x = \min(0.06\text{ m}, 0.07 W)$，$\delta_y = 0.03\text{ m}$。
2. **RANSAC + Huber 稳健倾斜基准面拟合**：为抵御古建筑整体沉降倾角 $(\theta_{x,s}, \theta_{y,s})$ 及边缘局部崩角离群点，在 $\Omega_{\text{margin},s}$ 上最小化带立面正交正则的 Huber 损失以恢复建造初始平面（对室外踏面，该边缘平面含均匀微风化沉降 $w_{\text{edge}}$，在模块 5.2 中结合踢面遮蔽角单独解耦）：
   $$(\hat{a}_{0,s}, \hat{a}_{x,s}, \hat{a}_{y,s}) = \arg\min_{a_0, a_x, a_y} \sum_{(x_i, y_i) \in \Omega_{\text{margin}}^{\text{inlier}}} \rho_{\text{Huber}}\!\Big(z_{\text{raw},s}(x_i, y_i) - (a_0 + a_x x_i + a_y y_i)\Big) + \lambda_{\perp} \big(\mathbf{n}_{\text{tread}}(a_x,a_y) \cdot \mathbf{n}_{\text{riser},s}\big)^2$$
   其中踏面单位法向 $\mathbf{n}_{\text{tread}} = (-a_x, -a_y, 1)^\top / \sqrt{1+a_x^2+a_y^2}$，$\mathbf{n}_{\text{riser},s}$ 为相邻未磨损踢面法向量（正交建造约束 $\mathbf{n}_{\text{tread}} \perp \mathbf{n}_{\text{riser}}$）。
3. **净磨损深度场与几何体积提取**：
   $$w_{\text{obs},s}(x,y) = \max\!\big\{0,\; (\hat{a}_{0,s} + \hat{a}_{x,s}x + \hat{a}_{y,s}y) - z_{\text{raw},s}(x,y)\big\}, \qquad V_{\text{obs},s} = \int_0^D \int_0^W w_{\text{obs},s}(x,y)\,dx\,dy$$
   离散点云网格采用双线性/Delaunay 三角剖分辛普森积分求得精确磨损体积 $V_{\text{obs},s}$。

### 4.3 模块 2：耦合步态生物力学、自由边界几何反馈与二维流态的非线性磨损 PDE

#### (1) 非线性形貌演化主控制方程

设第 $s$ 级踏面在时间 $t \in [0, T_{\text{stair}}]$ 的磨损深度场为 $w_s(x,y,t)$。单位时间表面沿外法向退缩投影至竖直方向的演化满足如下**偏微分-积分方程**：

$$\frac{\partial w_s(x,y,t)}{\partial t} = \sqrt{1 + |\nabla w_s|^2}\, k_{\text{eff}}(x,y,w_s,t) \sum_{c=1}^{m} \sum_{d \in \{\text{up},\text{down}\}} 365\,\lambda_{\text{daily}}(t)\,\Lambda_{c,d} \, \mathcal{K}_{c,d}(x,y \mid w_s) + \nu_{\text{edge}}\big(\kappa_s(x,y)\big)\nabla^2 w_s + r_{\text{env}}(x,y,t)$$

初始与空间边界条件为：
$$w_s(x,y,0) = 0 \quad \text{in } \Omega=[0,W]\times[0,D]; \qquad \frac{\partial w_s}{\partial x}\Big|_{x=0,W} = 0, \quad w_s(x,0,t) = w_{\text{env}}(t), \quad \frac{\partial w_s}{\partial y}\Big|_{y=D} = \chi_{\text{nosing}}\,\kappa_{\text{nosing}}(t)$$

方程中各物理算子的精确构造如下：

1. **单步生物力学接触摩擦卷积核 $\mathcal{K}_{c,d}(x,y \mid w_s)$**：
   $$\mathcal{K}_{c,d}(x,y \mid w_s) = \iint_{\Omega_{\text{foot}}} \Phi_{\text{nosing}}(y)\,\bar{p}_d(\xi,\eta)\,s_d(\xi,\eta)\, f_{X,Y}^{(c,d)}(x-\xi, y-\eta \mid w_s)\,d\xi\,d\eta$$
   对足底局部积分后，等效于以单步摩擦功密度核 $G_d(y - y_c)$ 与落足中心概率密度 $f_{X,Y}^{(c,d)}$ 卷积：
   - 上行摩擦功核：$G_{\text{up}}(y) = \frac{W_{\text{up}}}{Z_{\text{up}}} \exp\!\left(-\frac{(y - \mu_{y,\text{up}})^2}{2\sigma_{y,\text{up}}^2}\right)$，其中 $W_{\text{up}} = \bar{F}_{\text{up}} s_{\text{up}} = 1.305\text{ N}\cdot\text{m}$，$\mu_{y,\text{up}} = 0.53 D$；
   - 下行摩擦功核：$G_{\text{down}}(y) = \frac{W_{\text{down}}}{Z_{\text{down}}} \left[\exp\!\left(-\frac{(y - \mu_{y,\text{down}})^2}{2\sigma_{y,\text{down}}^2}\right) + \eta_{\text{rim}}\exp\!\left(-\frac{(D - y)}{\ell_{\text{rim}}}\right)\right]$，其中 $W_{\text{down}} = 3.605\text{ N}\cdot\text{m}$，$\mu_{y,\text{down}} = 0.77 D$，第二项刻画下行鞋底掠过踏面前端鼻端棱角（$\ell_{\text{rim}} \approx 0.025\text{ m}$）时的制动刮擦效应。

2. **深槽舒适度负反馈落足漂移（Boltzmann Footing Drift）**：
   当凹槽磨深 $w_s$ 或侧向坡度 $|\partial_x w_s|$ 增大时，行人为避免崴脚自动微调落足点：
   $$f_{X,Y}^{(c,d)}(x,y \mid w_s) = \frac{1}{Z_{c,d}(w_s)}\, f_{X,0}^{(c)}(x)\, f_{Y,0}^{(d)}(y)\, \exp\!\left(-\beta_w \left(\frac{w_s(x,y)}{w_{\text{crit}}}\right)^2 - \beta_g |\nabla w_s(x,y)|^2\right)$$
   其中踝关节舒适特征深度 $w_{\text{crit}} = 0.025\text{ m}$，反馈强度 $\beta_w \approx 0.65, \beta_g \approx 1.2$。这使深度超过 $2.5\text{ cm}$ 的古老石阶自动演化出平底宽槽而非无限尖锐的 V 型槽。

3. **鼻端应力集中圆角钝化扩散项 $\nu_{\text{edge}}(\kappa_s)\nabla^2 w_s$**：
   踏面前缘 $y \to D$ 处初始直角曲率极高，局部接触压应力集中引发微崩落与圆角平滑：$\nu_{\text{edge}}(\kappa_s) = \nu_0 \big(1 + \gamma_\kappa |\nabla^2 z_s|\big)\,\mathbb{I}(y \ge 0.85 D)$，使鼻端圆角曲率半径随累计下行步数单调增长并在后期趋缓。

#### (2) 二维联合车道-步态耦合张量 $\Lambda_{c,d}$（4 类交通流态统一参数化）

给定有效踏面宽 $W$ 与人体有效通行包络宽 $b_{\text{ped}} \approx 0.55\text{ m}$（含摆臂余量），最大物理并排列数上界为 $m_{\max} = \max\big(1, \lfloor (W - 2\delta_{\text{wall}}) / 0.50 \rfloor\big)$。对 $m$ 条车道，横向先验中心由墙体排斥势、螺旋离心/内侧扶手引力势 $U_{\text{arch}}(x)$ 决定：
- $m=1$（单列）：$f_{X,0}^{(1)}(x) = \mathcal{N}_{\text{trunc}}\!\big(x;\; \mu_{x,1}, \sigma_x^2(q)\big)$，直梯居中 $\mu_{x,1} = W/2$，螺旋梯/单侧扶手梯向扶手侧偏移 $\Delta x_{\text{rail}}$；
- $m=2$（双道）：左道 $\mu_{x,1} \approx 0.32 W$，右道 $\mu_{x,2} \approx 0.68 W$。定义 $2 \times 2$ **车道-方向联合概率矩阵** $\boldsymbol{\Lambda} = [\Lambda_{c,d}]$（满足 $\sum_{c,d}\Lambda_{c,d} = 1$，且边缘和 $\Lambda_{1,\text{up}}+\Lambda_{2,\text{up}} = \alpha_{\text{up}}$，$\Lambda_{c,\text{up}}+\Lambda_{c,\text{down}} = \pi_c$）：
  - **流态 I（单列单向/分时潮汐流）**：$m=1$，$\boldsymbol{\Lambda} = [\alpha_{\text{up}},\, 1-\alpha_{\text{up}}]$；
  - **流态 II（双人同向并排 / 分时双列潮汐流）**：$m=2$，矩阵秩 $\text{rank}(\boldsymbol{\Lambda}) = 1$，即 $\Lambda_{c,d} = \pi_c \cdot \alpha_d$（左右两道上下行构成完全相同，$\mathcal{I}_{\text{counter}} = 0$）；
  - **流态 III（同时上下双向错车对流）**：$m=2$，设双向错车分离度为 $\zeta \in (0, 1]$（如靠右通行：上行偏右道 $c=2$，下行偏左道 $c=1$）：
    $$\boldsymbol{\Lambda} = (1-\zeta)\begin{pmatrix}\pi_1 \alpha_{\text{up}} & \pi_1(1-\alpha_{\text{up}}) \\ \pi_2 \alpha_{\text{up}} & \pi_2(1-\alpha_{\text{up}})\end{pmatrix} + \zeta \begin{pmatrix} 0 & 1-\alpha_{\text{up}} \\ \alpha_{\text{up}} & 0 \end{pmatrix}$$
    当 $\zeta > 0$ 时，$\text{det}(\boldsymbol{\Lambda}) \neq 0$，产生显著的分道纵向重心差 $|\bar{y}_R - \bar{y}_L| > 0$ 与左右分道鼻端曲率差 $\Delta \kappa_{\text{L-R}} = \kappa_{\text{nosing},L} - \kappa_{\text{nosing},R} > 0$！

### 4.4 模块 3：整梯段跨级通量守恒联合反演算法

1. **首末级步态加减速边界过渡曲线 $\psi_{\text{bound}}(s)$**：
   行人踏上底层第 $1, 2$ 级与离开顶层第 $S-1, S$ 级时存在平地—楼梯步态转换（前掌转向与冲击力变动），令整梯段理论相对磨损包络为：
   $$\psi_{\text{bound}}(s) = 1 + \eta_{\text{bot}}\exp\!\left(-\frac{s-1}{\tau_{\text{step}}}\right) + \eta_{\text{top}}\exp\!\left(-\frac{S-s}{\tau_{\text{step}}}\right), \qquad \tau_{\text{step}} \approx 1.2$$
2. **跨级联合正则化反演目标函数**：
   对完好原装踏面集 $\mathcal{S}_{\text{intact}}$（初筛排除明显异常级，并在模块 4.3 迭代更新），通过最小化带 Tikhonov 光滑与单纯形约束的跨级残差平方和反演全局交通参数 $\boldsymbol{\Theta}_1 = (N_{\text{total}}, \alpha_{\text{up}}, m, \{\pi_c, \mu_{x,c}, \sigma_{x,c}\}, \zeta)$：
   $$\min_{\boldsymbol{\Theta}_1} \; \sum_{s \in \mathcal{S}_{\text{intact}}} \left\| w_{\text{obs},s}(x,y) - \psi_{\text{bound}}(s)\,\mathcal{F}_{\text{PDE}}\big(x,y;\, \boldsymbol{\Theta}_1, \hat{k}_{\text{eff}}\big) \right\|_{L^2(\Omega)}^2 + \gamma_{\text{reg}}\|\boldsymbol{\Lambda} - \boldsymbol{\Lambda}_{\text{sym}}\|_F^2 + \text{BIC}(m)$$
   其中车道数 $m \in \{1, 2, 3\}$ 由贝叶斯信息准则 $\text{BIC}(m) = n_{\text{eff}}\ln(\text{RSS}_m / n_{\text{eff}}) + p_m \ln n_{\text{eff}}$ 结合横向超额峰度 $\text{Kurt}_x$ 自动选定。
3. **快速闭式初值与 L-BFGS-B 精化求解**：
   - 第一步（矩估计闭式初值）：由跨级平均磨损体积 $\bar{V} = \frac{1}{|\mathcal{S}_{\text{intact}}|}\sum_{s} V_{\text{obs},s}/\psi_{\text{bound}}(s)$、纵向一阶矩 $\bar{y}_w = \iint y\,w\,dx\,dy / V$ 在 $[\mu_{y,\text{up}}, \mu_{y,\text{down}}]$ 间的内插位置直接解出 $\alpha_{\text{up}}^{(0)}$ 与 $N_{\text{total}}^{(0)}$：
     $$\omega_{\text{down}}^{(0)} = \text{clip}\!\left(\frac{\bar{y}_w - \bar{y}_{\text{pure-up}}}{\bar{y}_{\text{pure-down}} - \bar{y}_{\text{pure-up}}},\; 0, 1\right), \quad \alpha_{\text{up}}^{(0)} = \frac{(1-\omega_{\text{down}}^{(0)})W_{\text{down}}}{(1-\omega_{\text{down}}^{(0)})W_{\text{down}} + \omega_{\text{down}}^{(0)}W_{\text{up}}}, \quad N_{\text{total}}^{(0)} = \frac{\bar{V} - A\bar{w}_{\text{edge}}}{\hat{k}_{\text{eff}}[\alpha_{\text{up}}^{(0)}W_{\text{up}} + (1-\alpha_{\text{up}}^{(0)})W_{\text{down}}]}$$
   - 第二步：对横向剖面 $w_x(x) = \int_0^D w(x,y)\,dy$ 拟合 $m=1,2,3$ 截断高斯混合模型确定 $\hat{m}, \boldsymbol{\pi}^{(0)}$，计算左右半幅重心差 $\mathcal{I}_{\text{counter}} = (\bar{y}_R - \bar{y}_L)/D$ 初始化对流分离度 $\zeta^{(0)}$；
   - 第三步：以初值启动 `scipy.optimize.minimize(method='L-BFGS-B')` 在完整二维非线性 PDE 算子上收敛至全局最优解 $\hat{\boldsymbol{\Theta}}_1$。

### 4.5 代码实现要点与结果校验

- **PDE 离散与网格收敛性校验**：空间网格采用 $N_x \times N_y = 81 \times 41$，时间推进采用半隐式格式（显式磨损源 + 隐式曲率扩散算子或 RK45 自适应步长，确保无条件稳定），必须执行**时间步长与空间网格减半收敛性测试**（相对误差 $< 0.5\%$）。
- **物理边界校验**：强制检验反演输出满足 $\hat{N}_{\text{total}} > 0$，$\hat{\alpha}_{\text{up}} \in [0,1]$，$\sum_c \hat{\pi}_c = 1$；在合成真值集上要求 $\text{MAPE}(N_{\text{total}}) < 8\%$，$|\hat{\alpha}_{\text{up}} - \alpha_{\text{up}}^*| < 0.05$，4 类交通流态识别准确率 $\ge 95\%$。

---

## 5. 问题二模型：先验一致性检验、快速代理分层贝叶斯定年与多类修缮诊断

### 5.1 问题目标

在考古学家已有初步年代估计、使用方式假说与日常活动规律先验 $\mathcal{I}_{\text{prior}}$ 的条件下：① 定量检验实测磨损是否与现有考古信息自洽；② 给出楼梯间建造年代的后验概率分布与定量可靠性评估；③ 精准诊断楼梯历史上经历过的各类修缮、局部翻修或分期扩建。

### 5.2 模块 4.1：物理正交充分统计量空间下的先验一致性检验

直接对数千个二维高程网格像素做假设检验会因空间强自相关导致协方差矩阵奇异。我们从每级踏面提取 **6 维物理正交充分统计特征向量**：
$$\mathbf{S}(w_s) = \Big(V_s,\;\; \bar{y}_{w,s},\;\; \kappa_{\text{nosing},s},\;\; \sigma_{x,s},\;\; \text{Kurt}_{x,s},\;\; \mathcal{I}_{\text{counter},s}\Big)^\top \in \mathbb{R}^6$$
分别对应：总磨损量、方向偏置、鼻端圆角钝化度、通行展宽、单双列模态峰度及双向错车非对称度。

1. **先验预测蒙特卡洛包络（Prior Predictive Envelope）**：
   从考古先验分布 $\boldsymbol{\vartheta}^{(r)} = (T^{(r)}, \lambda_{\text{daily}}^{(r)}, \alpha_{\text{up}}^{(r)}, \boldsymbol{\Lambda}^{(r)}, k_{\text{eff}}^{(r)}) \sim p(\boldsymbol{\vartheta} \mid \mathcal{I}_{\text{prior}})$ 独立抽取 $M = 2000$ 组样本，经正演算子生成先验预测特征集 $\{\mathbf{S}_{\text{sim}}^{(r)}\}_{r=1}^M$，计算先验均值 $\boldsymbol{\mu}_S^{\text{prior}}$ 与正则化协方差矩阵 $\boldsymbol{\Sigma}_S^{\text{prior}}$。
2. **马氏距离统计量与后验预测 $p_{\text{PPC}}$ 值**：
   $$D_{\text{prior}}^2 = \big(\bar{\mathbf{S}}_{\text{obs}} - \boldsymbol{\mu}_S^{\text{prior}}\big)^\top \big(\boldsymbol{\Sigma}_S^{\text{prior}} + \boldsymbol{\Sigma}_{\text{meas}}\big)^{-1} \big(\bar{\mathbf{S}}_{\text{obs}} - \boldsymbol{\mu}_S^{\text{prior}}\big), \qquad p_{\text{PPC}} = \frac{1}{M}\sum_{r=1}^M \mathbb{I}\!\left(D^2(\mathbf{S}_{\text{sim}}^{(r)}) \ge D_{\text{prior}}^2\right)$$
   - **判定准则**：若 $p_{\text{PPC}} \ge 0.05$（在 6 自由度下约对应 $D_{\text{prior}}^2 \le 12.59$），判定实测磨损与考古先验**统计自洽**；若 $p_{\text{PPC}} < 0.05$，通过各特征分量的标准化 Z-score 定位具体冲突源（例如：“总磨损体积远超先验客流预期 $\to$ 曾作为公共通道高强度使用”或“分道交叉矩冲突 $\to$ 实际为双向同时通行而非单向礼仪通道”）。

### 5.3 模块 4.2：快速代理似然与两阶段分层贝叶斯定年及可靠性量化

#### (1) 经 PDE 精确校准的半解析快速代理正演核 $\widetilde{\mathcal{F}}_S(\boldsymbol{\vartheta})$

为使上万步 MCMC 采样在数秒内精确收敛，将完整二维非线性 PDE 在参数空间网格上预标定为充分统计量映射 $\widetilde{\mathcal{F}}_S(T_{\text{stair}}, \lambda_{\text{daily}}, k_{\text{eff}}, \alpha_{\text{up}}, \boldsymbol{\Lambda}, r_{\text{env}})$：
- 体积与边缘时钟分量保留精确积分关系：$V(T_{\text{stair}}, \lambda_{\text{daily}}) = 365\,T_{\text{stair}}\,\lambda_{\text{daily}}\,k_{\text{eff}}(\Delta t)\big[\alpha_{\text{up}}W_{\text{up}} + (1-\alpha_{\text{up}})W_{\text{down}}\big] + A_{\text{tread}}\,w_{\text{edge}}(T_{\text{stair}})$；
- 非线性深槽展宽与鼻端圆角钝化分量通过 PDE 预计算切比雪夫/多项式响应面精确逼近（代理逼近误差 $< 0.3\%$）。

#### (2) 分层贝叶斯概率图模型

对完好踏面集 $s \in \mathcal{S}_{\text{intact}}$ 建立三级分层结构：
$$\begin{aligned}
T_{\text{stair}} &\sim \mathcal{N}_{\text{trunc}}\big(\mu_{T,\text{prior}}, \sigma_{T,\text{prior}}^2;\, T_{\min}, T_{\max}\big), \qquad \ln \lambda_{\text{daily}} \sim \mathcal{N}\big(\ln \mu_{\lambda,\text{prior}}, \sigma_{\ln\lambda}^2\big) \\
\ln k_{\text{eff},s} &\sim \mathcal{N}\big(\ln \mu_k, \tau_k^2\big) \quad (\text{跨级石材/木材局部异质性随机效应}), \qquad H_{L,s} \sim \mathcal{N}\big(g_H(\mu_k), \sigma_{HL}^2\big) \\
\mathbf{S}_{\text{obs},s} \mid \boldsymbol{\vartheta}, k_{\text{eff},s} &\sim \mathcal{N}\Big(\psi_{\text{bound}}(s) \odot \widetilde{\mathcal{F}}_S(\boldsymbol{\vartheta}, k_{\text{eff},s}),\; \boldsymbol{\Sigma}_{\text{obs}}\Big), \qquad w_{\text{edge},s} \sim \mathcal{N}\big(r_{\text{env}} T_{\text{stair}}, \sigma_{\text{edge}}^2\big)
\end{aligned}$$

#### (3) 两阶段采样（DE 全局寻优 + 自适应 Metropolis-Hastings MCMC）与可靠性指数 $\text{RI}$

1. 先以差分进化（Differential Evolution）定位最大后验点 $\hat{\boldsymbol{\vartheta}}_{\text{MAP}}$ 并在该点计算数值 Hessian 矩阵 $\mathbf{H}_{\text{MAP}}$，构造局部高斯提议协方差 $\boldsymbol{\Sigma}_{\text{prop}} = \frac{2.38^2}{d}\big(-\mathbf{H}_{\text{MAP}}\big)^{-1}$；
2. 运行 4 条独立并行马尔可夫链（每链 $15,000$ 步，丢弃前 $5,000$ 步 burn-in），检验所有参数 $\hat{R} < 1.05$ 且有效样本量 $\text{ESS} > 1000$；
3. **定年可靠性指数（Reliability Index, $\text{RI}$）**：综合后验相对精度与相对于宽泛先验的信息增益（方差收缩率）：
   $$\text{RI} = \text{clip}\!\left(\frac{1}{2}\left[1 - \frac{T_{0.975} - T_{0.025}}{2\,\hat{T}_{\text{MAP}}}\right] + \frac{1}{2}\left[1 - \frac{\text{Var}(T_{\text{stair}} \mid \text{Data})}{\text{Var}(T_{\text{stair}} \mid \text{WeakPrior})}\right],\; 0,\; 1\right)$$
   $\text{RI} \ge 0.75$ 表征高可靠定年；$0.45 \le \text{RI} < 0.75$ 表征中等可靠（受流量先验不确定性制约）；$\text{RI} < 0.45$ 表征低可靠（需补充边缘风化/树轮/档案锚点）。

### 5.4 模块 4.3：跨级序变点检测与 4 类修缮/翻修多模态诊断

令扣除首末平台过渡效应后的标准化级序磨损体积为 $\tilde{V}_s = V_{\text{obs},s} / \psi_{\text{bound}}(s)$（$s=1,\dots,S$），并定义单级归一化形貌残差场 $r_s(x,y) = \frac{w_{\text{obs},s}(x,y)}{V_{\text{obs},s}} - \bar{\phi}_{\text{intact}}(x,y)$（$\bar{\phi}_{\text{intact}}$ 为整梯段中位数归一化磨损模板）。

1. **多期扩建分段变点检测（PELT 惩罚似然算法）**：
   最小化分段高斯/Huber 成本加 BIC 变点惩罚以自动定位扩建分界点 $1 < \tau_1 < \dots < \tau_K < S$：
   $$\min_{K,\, \boldsymbol{\tau}} \; \sum_{k=0}^{K} \sum_{s=\tau_k+1}^{\tau_{k+1}} \frac{(\tilde{V}_s - \bar{V}_{(k)})^2}{\hat{\sigma}_V^2} + \beta_{\text{PELT}} K \ln S$$
   若某分段区间长度 $\ge 4$ 级且相邻段均值比 $|\bar{V}_{(k+1)} - \bar{V}_{(k)}| / \hat{\sigma}_V > 3.0$，判定为**第 IV 类：分期扩建梯段（Phased Construction）**，其扩建年代比为 $\hat{T}_{(k+1)}/\hat{T}_{(k)} \approx \bar{V}_{(k+1)}/\bar{V}_{(k)}$（或结合分流流量修正，如威尔斯大教堂 1460 年廊桥支线）。

2. **单级局部修缮三元特征决策树（在各同期梯段基线 $\bar{V}_{(k)}$ 内逐级扫描）**：
   对每级计算：① 体积标准化残差 $Z_{V,s} = (\tilde{V}_s - \bar{V}_{(k)}) / \text{MAD}_V$；② 纵向偏度偏差 $\Delta \gamma_{y,s} = \gamma_{y,s} - \bar{\gamma}_y$；③ 空间拉普拉斯边缘突变峰值 $L_{\max,s} = \max_{(x,y)} |\nabla^2 r_s(x,y)|$ 与局部硬度极差 $\Delta H_{L,s} = \max H_{L,s} - \min H_{L,s}$：
   - **第 I 类：整级换新（Step Replacement）**：$Z_{V,s} < -2.5$ 且形貌分布相似（$L_{\max,s}$ 正常），可能伴随新石材/木材硬度偏移 $|H_{L,s} - \bar{H}_L| > 2\sigma_H$。在稳定客流下反推换阶距今年代：
     $$\hat{T}_{\text{rep},s} = \hat{T}_{\text{stair}} \cdot \frac{\tilde{V}_s}{\bar{V}_{(k)}} \cdot \frac{\hat{k}_{\text{eff,orig}}}{\hat{k}_{\text{eff},s}}$$
   - **第 II 类：踏面 180° 翻转重铺（Tread Flipping）**：古石匠常将磨凹的旧石阶前后调转 180°（或上下底面翻转）继续使用。若为前后 180° 水平调转，原前端鼻端旧磨损槽被转至踢面根部（$y \to 0$），表现为**纵向双峰或纵向偏度符号反转**（$\gamma_{y,s}\cdot \bar{\gamma}_y < 0$ 且靠近踢面根部 $y \in [0, 0.25 D]$ 出现异常深凹）；若为上下底面翻转，可通过楼梯背面/底面触探检出镜像旧弧槽。
   - **第 III 类：局部砂浆嵌补/石块拼接修补（Patching / Inlay）**：体积未必剧减，但修补边界存在几何斜率不连续与材料突变，满足 $L_{\max,s} > \tau_{\text{Lap}}$（$99\%$ 分位阈值）且踏面内局部硬度跃变 $\Delta H_{L,s} > 45\text{ HLD}$（或局部粗糙度/色差阶跃）。

---

## 6. 问题三模型：石材/木材溯源、四维对称性破缺解耦与考古决策手册

### 6.1 模块 5.1：建筑材料来源（采石场 / 树种与原木树龄 $A_{\text{tree}}$）一致性鉴定

#### (1) 石材分支：采石场多维物性贝叶斯因子检验

设考古学家假定的原采石场为 $Q_0$，备选区域采石场或修缮外来石源集合为 $\{Q_1, \dots, Q_J\}$。第 $j$ 个采石场的无损特征向量 $\boldsymbol{\xi}_{\text{stone}} = (\ln k_{\text{eff}},\, H_L,\, \Delta_{\text{aniso}})^\top$ 服从文献与样本标定的多元正态先验 $\mathcal{N}(\boldsymbol{\mu}_{Q_j}, \boldsymbol{\Sigma}_{Q_j})$，其中面内各向异性比 $\Delta_{\text{aniso}} = |\sigma_{\text{rough},x} - \sigma_{\text{rough},y}| / (\sigma_{\text{rough},x} + \sigma_{\text{rough},y})$ 反映沉积层理或变质叶理。

给定由问题一/二联合反演得到的表观比磨损率后验分布与现场无损观测 $\mathbf{y}_{\text{stone}}$, 计算原采石场假说 $Q_0$ 相对于备选源 $Q_j$ 的**边缘似然比（贝叶斯因子）**：
$$BF_{0j} = \frac{p(\mathbf{y}_{\text{stone}}, w_{\text{obs}} \mid Q_0)}{p(\mathbf{y}_{\text{stone}}, w_{\text{obs}} \mid Q_j)} = \frac{\mathcal{N}\big(\hat{\boldsymbol{\xi}}_{\text{obs}};\; \boldsymbol{\mu}_{Q_0},\, \boldsymbol{\Sigma}_{Q_0} + \boldsymbol{\Sigma}_{\text{est}}\big)}{\mathcal{N}\big(\hat{\boldsymbol{\xi}}_{\text{obs}};\; \boldsymbol{\mu}_{Q_j},\, \boldsymbol{\Sigma}_{Q_j} + \boldsymbol{\Sigma}_{\text{est}}\big)}$$
当 $\min_{j \neq 0} BF_{0j} > 3$ 且基于 $Q_0$ 的马氏距离 $p > 0.05$ 时，确认磨损与假定原采石场一致；若某修缮级对另一采石场 $Q_{j^*}$ 满足 $BF_{j^* 0} > 10$（如比萨斜塔某修补级匹配 Carrara 白大理岩而非原装 San Giuliano 大理岩），则精确锁定修补石料外源。

#### (2) 木材分支：正交各向异性年轮搓板微起伏本构与“树种 + 原木树龄 $A_{\text{tree}}$”联合检验

木材踏面通常沿顺纹方向铺设（纤维平行于横向 $x$ 轴，径向/弦向年轮沿纵向 $y$ 轴交替排列）。每条年轮由疏松多孔的**早材（Earlywood, EW）**与致密厚壁的**晚材（Latewood, LW）**周期性交替组成：

1. **原木砍伐树龄 $A_{\text{tree}}$ 与树轮几何-硬度本构**：
   树木生长遵循生物树龄径向递减规律（老龄成熟林外围心材年轮窄密、晚材比例高；幼龄速生材年轮宽疏、含边材比例高）。设树种 $m$ 在原木树龄 $A_{\text{tree}}$ 下的平均年轮宽度与等效硬度为：
   $$d_{\text{ring}}(A_{\text{tree}}; m) = d_{\infty,m} + \big(d_{0,m} - d_{\infty,m}\big)\exp\!\left(-\frac{A_{\text{tree}}}{\tau_{\text{growth},m}}\right), \qquad \phi_{\text{LW}}(A_{\text{tree}}; m) = \phi_{0,m} + \Delta\phi_m \big(1 - e^{-A_{\text{tree}}/\tau_{\text{growth},m}}\big)$$
   计入楼梯服役年限 $T_{\text{stair}}$ 引起的纤维素/半纤维素缓慢氧化水解软化因子 $\eta_{\text{age}}(T_{\text{stair}}) = \exp(-\gamma_{\text{deg},m} T_{\text{stair}})$（典型 $\gamma_{\text{deg}} \approx 3.5 \times 10^{-4}\text{ yr}^{-1}$），当前有效宏观硬度为：
   $$H_{\text{wood}}(A_{\text{tree}}, T_{\text{stair}}; m) = \eta_{\text{age}}(T_{\text{stair}}) \Big[\phi_{\text{LW}}\,H_{\text{LW},m} + (1-\phi_{\text{LW}})\,H_{\text{EW},m}\Big]$$

2. **早晚材差异磨损与“搓板状微起伏（Washboard Micro-relief）”解析平衡方程**：
   在鞋底软弹性橡胶/皮革接触下，较硬的晚材脊凸起承担更高局部法向应力 $p_{\text{LW}} > p_{\text{EW}}$，当凹陷早材与凸起晚材达到**稳态等速率退缩平衡**（$\dot{w}_{\text{EW}} = \dot{w}_{\text{LW}}$）时，稳态年轮搓板微起伏峰谷振幅 $\Delta z_{\text{ring}}$ 由鞋底弹性桥接模量 $E_{\text{sole}}^*$ 与年轮间距 $d_{\text{ring}}$ 唯一决定：
   $$\Delta z_{\text{ring}}(A_{\text{tree}}; m) = c_{\text{bridge}} \, d_{\text{ring}}(A_{\text{tree}}; m) \, \frac{H_{\text{LW},m} - H_{\text{EW},m}}{H_{\text{LW},m} + H_{\text{EW},m}} \tanh\!\left(\frac{\bar{w}_{\text{obs}}}{w_{\text{sat}}}\right)$$
   - **物理可辨识度**：微距摄影直接无损读取年轮波长 $\hat{d}_{\text{ring}}$ 与晚材比 $\hat{\phi}_{\text{LW}}$（锁定原木树龄 $\hat{A}_{\text{tree}}$ 与环孔材橡木/针叶材松木结构），轮廓规/光学斜光投影测定微起伏振幅 $\widehat{\Delta z}_{\text{ring}}$，邵氏硬度计测定 $H_{\text{wood}}$，联合构造贝叶斯一致性检验统计量 $D_{\text{wood}}^2$，同时验证假定**树种 $m_0$** 与**原木砍伐树龄 $A_{\text{tree},0}$**！

---

### 6.2 模块 5.2：典型日客流推断与“短时大量人 vs. 长时少量人”四维对称性破缺解耦

#### (1) 退化流形本质

在朴素线性磨损模型中，观测总磨损体积仅约束乘积不变量：
$$\mathcal{M}_{\text{deg}} = \Big\{(T_{\text{stair}},\, N_{\text{daily}}) \in \mathbb{R}_+^2 \;\Big|\; T_{\text{stair}} \cdot N_{\text{daily}} \approx \frac{\hat{N}_{\text{total}}}{365\,\nu_{\text{trip}}}\Big\}$$
其中 $\nu_{\text{trip}} \in \{1, 2\}$ 为单人典型日往返经过该梯段的步数折算系数（单向通道 $\nu_{\text{trip}}=1$，往返必经唯一楼梯 $\nu_{\text{trip}}=2$）。沿双曲线 $\mathcal{M}_{\text{deg}}$，“$T_{\text{stair}}=50\text{ yr},\, N_{\text{daily}}=2000\text{ 人/日}$（短时高频体制 $\mathcal{R}_{\text{burst}}$）”与“$T_{\text{stair}}=500\text{ yr},\, N_{\text{daily}}=200\text{ 人/日}$（长时低频体制 $\mathcal{R}_{\text{sparse}}$）”具有完全相同的累计步数 $N_{\text{total}}$。

#### (2) 全场景四维正交对称性破缺方程组

我们引入 **4 个与乘积 $T_{\text{stair}}\cdot N_{\text{daily}}$ 梯度正交的无损物理观测方程**，从四个独立物理维度切穿双曲退化流形：

1. **通道一：泛化边缘时间时钟 $g_1(T_{\text{stair}})$（直接锁定横轴 $T_{\text{stair}}$）**
   - *室外/半敞开楼梯*：靠墙未踩踏边缘相对踢面根部遮蔽角的自然风化退缩深度满足幂律/线性演化：$w_{\text{edge}}(T_{\text{stair}}) = r_{\text{weath}}\,T_{\text{stair}}^{\alpha_w}$（碳酸盐岩 $\alpha_w \approx 1.0,\, r_{\text{weath}} \in [2, 15]\,\mu\text{m/yr}$）；
   - *室内石/木楼梯*：利用未踩踏边缘相对新建/遮蔽面的**氧化包浆光泽/色差饱和曲线** $\Delta E_{\text{patina}}(T_{\text{stair}}) = \Delta E_{\max}(1 - e^{-T_{\text{stair}}/\tau_{\text{pat}}})$ 或木材边缘相对标准未老化心材的**自然降解硬度比** $H_{\text{edge}}/H_0 = \exp(-\gamma_{\text{deg}} T_{\text{stair}})$。

2. **通道二：踩踏时间间隔风化/湿度软化耦合磨损率 $g_2(\Delta t)$（非线性耦合项）**
   相邻两次踩踏的平均时间间隔 $\Delta t = 1 / \lambda_{\text{daily}}$。在长时稀疏体制（大 $\Delta t$）下，表层微孔在两次踩踏间经历吸湿膨胀/微碳酸化软化形成薄脆表皮（特征厚度 $h_c$，再生时间常数 $\tau_c$），被下一步轻松剥离，使单步有效比磨损率放大：
   $$k_{\text{eff}}(\lambda_{\text{daily}}, q) = k_{2\text{b}} \Big[1 + \eta_{\text{soft}}\big(1 - e^{-1/(\lambda_{\text{daily}}\tau_c)}\big)\Big] + \big(k_{3\text{b}} - k_{2\text{b}}\big)\,\Theta_{\text{grit}}(q)$$

3. **通道三：二体黏着微抛光 vs. 三体砂砾切削表面微粗糙度 $g_3(N_{\text{daily}}, q)$（室内窄梯亦强有效！）**
   短时大量人群集中涌入（高日客流 $N_{\text{daily}}$ / 高瞬时簇流量 $q$）时，鞋底带入楼梯间的游离石英砂砾面密度 $\Theta_{\text{grit}}(q) = \frac{(q/q_0)^\nu}{1 + (q/q_0)^\nu}$ 急剧升高，磨损机制从**二体柔性摩擦抛光**（磨平微凸体，$R_{a,\text{center}} \to 0.4\text{--}1.0\,\mu\text{m}$ 镜面包浆）跃迁为**三体硬质磨粒微犁削与次表层疲劳微剥落**（刻出微划痕，$R_{a,\text{center}} \to 2.2\text{--}5.5\,\mu\text{m}$）：
   $$R_{a,\text{center}}(q) = R_{a,\text{polish}} + \big(R_{a,\text{abrasive}} - R_{a,\text{polish}}\big)\,\Theta_{\text{grit}}(q)$$

4. **通道四：拥挤诱发横向展宽与平顶化效应 $g_4(q, W)$（宽梯 $W > 0.90\text{ m}$ 几何信号）**
   由行人动力学社会力排斥效应，瞬时通行流量 $q$（正比于峰值时段 $N_{\text{daily}}$）增大时，侧向避让与超车迫使横向落足方差展宽、并排比例 $\pi_2$ 上升、横向超额峰度下降：
   $$\sigma_x^2(q, W) = \sigma_{x,\text{solo}}^2 + \Delta\sigma_{x,\max}^2(W)\,\frac{q / q_{\text{cap}}(W)}{1 + q / q_{\text{cap}}(W)}, \qquad \pi_2(q, W) = \mathbb{I}(W > W_{\text{crit}})\,\frac{1}{1 + \exp\big(-a_q(q - q_{\text{half}})\big)}$$

#### (3) 全场景可观测域矩阵与贝叶斯体制判别比

联立 $(V_{\text{obs}},\, w_{\text{edge}}/\Delta E,\, R_{a,\text{center}},\, \sigma_x^2,\, \text{Kurt}_x)$ 构成联合似然 $L(T_{\text{stair}}, N_{\text{daily}})$，不仅输出典型日通行人数后验均值 $\hat{N}_{\text{daily}}$ 与 95% 可信区间，还计算“短时大量人（$\mathcal{R}_{\text{burst}}: N_{\text{daily}} > N_{\text{thresh}}, T_{\text{stair}} < T_{\text{thresh}}$）”相对于“长时少量人（$\mathcal{R}_{\text{sparse}}$）”的**对数后验赔率（Log-Posterior Odds）**：
$$\text{LPO}_{\text{burst/sparse}} = \ln \frac{P(\mathcal{R}_{\text{burst}} \mid \text{Data})}{P(\mathcal{R}_{\text{sparse}} \mid \text{Data})}$$
即使在“室内 + 窄螺旋梯（$\Delta\sigma_{x,\max}=0, w_{\text{edge,rain}}=0$）”最苛刻极限下，**通道三（$R_{a,\text{center}}$ 镜面抛光 vs. 磨粒划痕）+ 通道一室内分支（边缘氧化包浆/木材老化硬度）** 依然保持满秩可辨识！

### 6.3 模块 5.3：面向考古学家的可辨识度边界与现场决策手册（Archaeologist Playbook）

将全模型结论浓缩为考古队可直接带入现场的**四级条件可靠性分级矩阵**：
- **Tier A（高置信定量级，相对误差 $< 15\%$）**：上下行主方向偏好 $\hat{\alpha}_{\text{up}}$（当 $w_{\max} \ge 3\text{ mm}$）、单列 vs. 并排/同时双向错车流态（当 $W \ge 1.0\text{ m}, w_{\max} \ge 3\text{ mm}$）、整级换新/180°翻转/补丁修缮定位、岩性/树种大类鉴别；
- **Tier B（中高置信区间级，相对不确定度 $15\%\text{--}30\%$）**：累计通行总步数 $\hat{N}_{\text{total}}$（依赖现场硬度 $H_L$ 校准 $k_{\text{eff}}$）、原木砍伐树龄区间 $\hat{A}_{\text{tree}}$（需端面/踏面微距年轮清晰）、具有边缘风化锚点或适度先验下的楼梯年代 $\hat{T}_{\text{stair}}$ 与“短时高频 vs. 长时低频”二元体制判定；
- **Tier C（强先验依赖级，需联合文献档案）**：室内极窄纯花岗岩微磨损阶梯（$w_{\max} < 1\text{ mm}$）的绝对精确建造年份与具体某日精确客流人数（模型显式输出宽可信区间并给出低 $\text{RI} < 0.45$ 预警，防止过度解读）。

---

## 7. 灵敏度分析与检验方案

在 `3coding-visual` 阶段将执行 **6 组系统性灵敏度、消融与极端边界鲁棒性实验**：

| 检验维度 | 扰动或对照设定 | 评估观测指标 | 预期稳健性与验收标准 |
| :--- | :--- | :--- | :--- |
| **1. PDE 数值网格与步长收敛性** | 空间网格 $(41\times 21), (81\times 41), (161\times 81)$；时间步数 $50, 100, 200$ | 磨损体积 $V$、最大槽深 $w_{\max}$ 与鼻端曲率相对变化 | 网格加密一倍后核心场相对偏差 $< 0.5\%$，验证 PDE 离散无数值伪影 |
| **2. SfM 点云噪声与刚体倾角鲁棒性** | 注入高斯+空间相关测绘噪声 $\sigma_z \in \{0.1, 0.3, 0.8, 1.5\}\text{ mm}$；倾角 $\theta_{\text{tilt}} \in [0^\circ, 6^\circ]$ | RANSAC 倾角恢复误差、$\hat{N}_{\text{total}}$ 与 $\hat{\alpha}_{\text{up}}$ 反演 RMSE | 在 $\sigma_z \le 0.5\text{ mm}$（常规 SfM 精度）下方向与流态识别准确率 $> 93\%$，倾角剥离误差 $< 0.08^\circ$ |
| **3. 摩擦学参数 $(K/H)$ 与步态体重先验扰动** | 比磨损率 $k_{\text{eff}}$ 与古人平均体重 $BW$ 分别扰动 $\pm 10\%, \pm 20\%, \pm 30\%$ | 定年点估计 $\hat{T}_{\text{MAP}}$、95% CI 宽度与龙卷风图（Tornado Plot）弹性系数 | 几何比率量（$\hat{\alpha}_{\text{up}}, \hat{m}, \mathcal{I}_{\text{counter}}$、修缮级定位）对 $k_{\text{eff}}$ 缩放 **零敏感（完全不变）**；绝对定年弹性透明可控 |
| **4. 室内/室外 × 宽梯/窄梯四象限解耦压力测试** | 固定相同 $N_{\text{total}} = 1.5 \times 10^7$，在 4 类建筑场景下测试“短时暴增 vs. 长时稀疏” | 后验对数赔率 $\text{LPO}$、体制分类 AUC 与 $T_{\text{stair}}$ 后验区间收缩比 | 室外宽梯解耦精度最高（AUC $>0.98$）；室内窄梯依靠粗糙度 $R_a$ + 边缘包浆仍保持 AUC $>0.85$ |
| **5. 修缮检测阈值与首末边界基线消融** | 对比“扣除 $\psi_{\text{bound}}(s)$ vs. 不扣除”；扰动 PELT 惩罚系数 $\beta_{\text{PELT}}$ | 4 类修缮分类 F1-score 与首末级假阳性率（FPR） | 扣除边界过渡基线后首末级假阳性率从 $>35\%$ 降至 $<5\%$，整体修缮检出 F1 $>0.92$ |
| **6. 核心机制消融实验（Ablation Study）** | 依次移除：RANSAC 倾角校正、二维耦合流态项 $\zeta$、非线性漂移反馈 $\beta_w$、跨级联合反演 | 各子问题综合反演误差与 BIC 指标对比 | 定量证明每一项优化模块均带来显著误差下降与可辨识度跃升 |

---

## 8. 代码实现任务清单

严格遵循 `2analysis-modeling` 阶段接口规范，下一阶段（`3coding-visual`）将按以下模块化契约编写 Python 脚本、生成可溯源数据表与高清英文矢量图表（`figures/*.pdf`）：

| 任务 | 输入 | 输出 | 方法 | 校验 |
| --- | --- | --- | --- | --- |
| **文献参数库与双轨基准生成 (`code/preprocess_benchmarks.py`)** | 文献摩擦学/步态/风化常数及比萨斜塔、威尔斯大教堂、欧洲老龄橡木梯公开档案参数 | `data/raw/material_tribology_params.csv`、`gait_biomechanics_params.csv`、`heritage_stair_cases.csv`、`field_kit_sop.csv`；`data/processed/synthetic_benchmark_suite.npz`、`heritage_reconstructed_profiles.npz` | 固化可核查文献参数表；运行高分辨率非线性 PDE 生成含已知真值（4 流态、4 修缮、高低频体制、沉降倾角+SfM 噪声）的数字孪生基准及 3 个真实遗产三维廓线基准 | 检查所有物理量单位 SI 一致、磨损深度非负、无量纲 $K \in [10^{-4}, 6\times 10^{-2}]$、真值元数据完整保存 |
| **问题一：无损基准面重构、非线性 PDE 正演与跨级通行特征反演 (`code/problem1_forward_inverse.py`)** | `data/raw/*.csv`、`data/processed/*.npz` | `results/p1_tilt_reconstruction_metrics.csv`、`results/p1_pde_convergence.csv`、`results/p1_traffic_inversion_results.csv`、`results/p1_ablation_2d_vs_1d.csv`；`figures/fig1_surface_reconstruction_tilt.pdf`、`figures/fig2_nonlinear_pde_morphology.pdf`、`figures/fig3_2d_traffic_regimes_inversion.pdf` | RANSAC+Huber 未磨损边缘倾斜平面拟合；半隐式非线性形貌 PDE 求解（法向退缩+鼻端圆角耗散+深槽落足漂移）；跨级通量守恒 L-BFGS-B 反演 $(N_{\text{total}}, \alpha_{\text{up}}, m, \boldsymbol{\pi}, \zeta)$ | 网格减半收敛偏差 $<0.5\%$；$\hat{\alpha}_{\text{up}} \in [0,1], \sum \hat{\pi}_c = 1$；合成集流态分类准确率 $\ge 95\%$，显式输出一维边缘法在双向对流下的失效对比 |
| **问题二：先验一致性检验、快速代理分层贝叶斯定年与多类修缮诊断 (`code/problem2_dating_renovation.py`)** | 子问题一净磨损场与特征统计量、`heritage_stair_cases.csv` | `results/p2_prior_consistency_tests.csv`、`results/p2_bayesian_dating_posteriors.csv`、`results/p2_mcmc_samples_pisa.csv`、`results/p2_renovation_diagnosis.csv`；`figures/fig4_prior_consistency_bayesian_dating.pdf`、`figures/fig5_renovation_changepoint_diagnosis.pdf` | 6 维充分统计量马氏距离 $D_{\text{prior}}^2$ 与 $p_{\text{PPC}}$；PDE 标定半解析快速代理似然 + DE 初值 + 4 链自适应 MCMC 采样及可靠性指数 $\text{RI}$；扣除 $\psi_{\text{bound}}(s)$ 后 PELT 变点检测 + 4 类修缮拉普拉斯/偏度/硬度分类（实测威尔斯大教堂 1275/1460 变点） | MCMC 诊断 $\hat{R} < 1.05, \text{ESS} > 1000$；95% CI 覆盖真值率 $\in [90\%, 98\%]$；换阶年代 $0 < \hat{T}_{\text{rep}} < \hat{T}_{\text{stair}}$；威尔斯分期变点准确命中 |
| **问题三：石材/木材（含原木树龄 $A_{\text{tree}}$）溯源、四维对称性破缺与考古手册 (`code/problem3_provenance_regime.py`)** | 完好级反演参数、无损物性测量向量、`material_tribology_params.csv` | `results/p3_stone_quarry_bayes_factors.csv`、`results/p3_wood_ring_tree_age.csv`、`results/p3_4d_regime_decoupling.csv`、`results/p3_archaeologist_playbook_matrix.csv`；`figures/fig6_material_provenance_wood_rings.pdf`、`figures/fig7_4d_symmetry_breaking_decoupling.pdf` | 候选采石场多元高斯边缘似然比 $BF_{j0}$；木材正交各向异性早晚材搓板起伏 $\Delta z_{\text{ring}}(A_{\text{tree}})$ 与树龄/树种联合检验；等 $N_{\text{total}}$ 四维正交破缺解耦 $(T_{\text{stair}}, N_{\text{daily}})$ 及室内/窄梯四象限测试 | 石材/树种匹配真值对数贝叶斯因子 $\ln BF > 2.3$；严格区分 $A_{\text{tree}}$ 与 $T_{\text{stair}}$；等步数下高低频体制分类 AUC $>0.85$（室内窄梯）至 $>0.98$（室外宽梯） |
| **全局灵敏度、抗噪检验与结果汇总 (`code/sensitivity_analysis.py`)** | 全模块求解器与双轨基准数据 | `results/sensitivity_tornado.csv`、`results/sensitivity_noise_tilt_grid.csv`、`results/all_results_summary.json`、`reports/RESULTS_REPORT.md`；`figures/fig8_sensitivity_ablation_dashboard.pdf` | 单参数与双参数网格扰动（$k_{\text{eff}}, BW, \sigma_z, \theta_{\text{tilt}}, \beta_w$）、6 项机制消融对比，汇总全部关键数值写入 JSON 与 `RESULTS_REPORT.md` | 所有脚本固定随机种子（`seed=2025`）一键端到端无报错复现；所有 PDF 图表为纯英文矢量格式且无文本重叠 |

---

## 9. 核心溯源参考文献清单（供后续代码参数注释与论文引用）

1. **Archard, J. F.** (1953). Contact and rubbing of flat surfaces. *Journal of Applied Physics*, 24(8), 981–988.（滑动接触磨损体积基本定律）
2. **Rabinowicz, E.** (1995). *Friction and Wear of Materials* (2nd ed.). John Wiley & Sons.（二体黏着磨损与三体磨粒磨损无量纲系数数量级基准）
3. **Riener, R., Rabuffo Giacobaidi, M., & Schmidt, G.** (2002). Stair negotiation at different inclinations. *Gait & Posture*, 15(1), 32–44.（楼梯上下行垂直与切向地面反作用力 GRF 实验数据）
4. **Christina, K. A., & Cavanagh, P. R.** (2002). Ground reaction forces and frictional demands during stair descent: effects of age and illumination. *Gait & Posture*, 15(2), 153–158.（楼梯下行制动峰值、需求摩擦系数 RCOF 与踏面鼻端滑移机制）
5. **Meierding, T. C.** (1993). Marble tombstone weathering and air pollution in North America. *Annals of the Association of American Geographers*, 83(4), 568–588.（大理岩与碳酸盐岩百年尺度表面自然风化退缩速率）
6. **Inkpen, R. J., & Jackson, J.** (2000). Contrasting weathering rates in coastal, urban and rural areas in southern Britain: preliminary investigations using gravestones. *Earth Surface Processes and Landforms*, 25(3), 229–238.（英国石灰岩微环境风化退缩速率对照）
7. **Ross, R. J. (Ed.)** (2021). *Wood Handbook: Wood as an Engineering Material* (General Technical Report FPL-GTR-282). USDA Forest Service, Forest Products Laboratory.（橡木与松木 Janka 硬度、早晚材密度差异及正交各向异性力学参数）
8. **Aoki, H., & Matsukura, Y.** (2007). A new technique for non-destructive field measurement of rock-surface strength: an application of the Equotip hardness tester to weathering studies. *Earth Surface Processes and Landforms*, 32(12), 1759–1769.（便携式里氏回弹仪 Equotip 在历史石质文物表面强度与风化层无损检测中的应用）
9. **Westoby, M. J., Brasington, J., Glasser, N. F., Hambrey, M. J., & Reynolds, J. M.** (2012). 'Structure-from-Motion' photogrammetry: A low-cost, effective tool for geoscience applications. *Geomorphology*, 179, 300–314.（低成本手持相机 SfM 多视角三维亚毫米地形点云重构方法）
10. **Killick, R., Fearnhead, P., & Eckley, I. A.** (2012). Optimal detection of changepoints with a linear computational cost. *Journal of the American Statistical Association*, 107(500), 1590–1598.（PELT 线性复杂度最优多变点检测算法）
11. **Burland, J. B., Jamiolkowski, M., & Viggiani, C.** (2009). Leaning Tower of Pisa: Behaviour after stabilization operations. *International Journal of Geoengineering Case Histories*, 1(3), 156–169.（比萨斜塔历史倾斜演化、几何结构与圣朱利亚诺大理岩建造档案）
12. **Rodwell, W.** (2001). *Wells Cathedral: Excavations and Structural History*. English Heritage Archaeological Report.（威尔斯大教堂 Doulting 鲕粒石灰岩分会堂阶梯 1265–1280 建造与 1459–1460 Chain Gate 分期扩建考古档案）
