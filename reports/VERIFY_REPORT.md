# 验证和验收报告

## 结论
PASS

## 检查项
| 检查项 | 结果 | 说明 |
| --- | --- | --- |
| 英文主论文入口与章节结构 (`paper/en/main.tex`) | PASS | `10` 个 `\input` 全部存在、无重复、按 `1_`–`8_` 升序排列 + `references` + `sections/A_code` |
| 中文同步版入口与章节结构 (`paper/zh/main.tex`) | PASS | `10` 个 `\input` 全部存在、无重复、按 `1_`–`8_` 升序排列 + `references` + `sections/A_code` |
| 图表存在性与全覆盖 (`figures/*.pdf`) | PASS | `13/13` 主矢量 PDF 在中英两版均 `100%` 嵌入并配 `\caption{}` + 正文 `\ref{}`（`0` 遗漏） |
| 矢量图与排版 QA (`verify_figures.py --strict`) | PASS | 全部 24 个 PDF（含 `13` 张当前主图与 `11` 张历史归档图）`0 issue(s)`；`hero_worn_stairs.png` 为嵌入式辅助素材 |
| 文本质量、占位符与内部泄露门禁 | PASS | 英文版无中文字符泄露；中英两版均无 `TODO/TBD/PLACEHOLDER` 或 `RESULTS_REPORT`/`plan.md` 等内部工作流词 |
| 参考文献与正文引用对应 (`references.tex`) | PASS | 中英两版各 `12` 条 `\bibitem`，`\cite{}` 与文献条 `100%` 双向匹配（`0` 未定义、`0` 孤立文献） |
| 关键数值与 `all_results_summary.json` 一致性 | PASS | `30/30` 组核心定量指标（PDE、RANSAC、MCMC、PELT、溯源、四象限 AUC、灵敏度）中英双轨完全一致 |
| 双语 `xelatex` 双遍编译与 COMAP 25 页上限 | PASS | 英文 `21` 正文页（+1 AI 声明=22 页）；中文 `19` 正文页（+1 AI 声明=20 页）；均 `errors=0, overfull_hbox=0` |
| PDF 全页逐页视觉检查 (`audit_paper_layout.py` + `read_file`) | PASS | 英文全部 `22/22` 页与中文全部 `20/20` 页完成 PNG 导图目视核验，无重叠、裁切、缺字或溢页 |
| Python 源码语法与可复现产物核查 (`code/*.py`) | PASS | `8/8` Python 脚本 `py_compile` 零报错；固定 `SEED=2025`；`data/` 与 `results/` 全套产物完整存在 |

---

## 章节结构

- **项目实际布局识别**：论文采用中英双版本并立结构（英文主提交版 `paper/en/` + 中文同步审阅版 `paper/zh/`），共享图像资产 `figures/`、数据 `data/`、结果汇总 `results/` 与建模报告 `reports/ANALYSIS_MODELING_REPORT.md`（覆盖题面两阶段 8 项要求与 3 个子问题章节）。
- **英文版 (`paper/en/main.tex`)**：10 个 `\input` 文件依次为 `sections/1_introduction` → `sections/2_assumptions` → `sections/3_problem1` → `sections/4_problem2` → `sections/5_problem3` → `sections/6_sensitivity` → `sections/7_strengths_weaknesses` → `sections/8_conclusions` → `references` → `sections/A_code`，末尾接不计页数的 `Report on Use of AI`（`main.tex` 内置）。各正文章节均含规范 `\section` 一级标题且列表节制（`list_heavy_sections = {}`）。
- **中文版 (`paper/zh/main.tex`)**：与英文版保持 `100%` 同构的 `10` 个 `\input` 文件顺序与标题体系，并在第 8.1 节补充表 11 全链条定量总览表，使末前页填充度达 `79.8%`，各页面结构均衡。

---

## 图表引用

- **主图形资产（`figures/*.pdf`，共 13 张，全部通过 `verify_figures.py --strict`）**：
  1. `fig0_heritage_wear_hero.pdf`（背景动机与步态三维坐标系，`fig:hero`）→ Sec. 1.1–1.2
  2. `fig_roadmap.pdf`（O 奖风格 `"Our Work"` CHRONO-WEAR 双栏技术路线图，`fig:roadmap`）→ Sec. 1.3
  3. `fig1_surface_reconstruction_tilt.pdf`（RANSAC+Huber 倾斜剥离对比，`fig:tilt`）→ Sec. 3.1
  4. `fig2_nonlinear_pde_morphology.pdf`（非线性自由边界 PDE 机制与网格收敛，`fig:pde`）→ Sec. 3.2
  5. `fig_3d_stair_depressions.pdf`（3D 雕刻阶梯实体凹陷对比图，`fig:3d_stairs`）→ Sec. 3.3
  6. `fig3_2d_traffic_regimes_inversion.pdf`（4 类二维流态、2D vs. 1D 与跨级反演，`fig:traffic2d`）→ Sec. 3.3
  7. `fig_pde_bayes_arch.pdf`（PDE–跨级贝叶斯–四维解耦方法架构图，`fig:arch`）→ Sec. 4.1
  8. `fig4_prior_consistency_bayesian_dating.pdf`（先验一致性与分层 MCMC 定年，`fig:dating`）→ Sec. 4.1–4.2
  9. `fig5_renovation_changepoint_diagnosis.pdf`（去边界 PELT 变点与 4 类修缮，`fig:renovation`）→ Sec. 4.3
  10. `fig6_material_provenance_wood_rings.pdf`（石材采石场 $BF$ 与木材年轮搓板定龄，`fig:provenance`）→ Sec. 5.1
  11. `fig7_4d_symmetry_breaking_decoupling.pdf`（等步数四象限对称性破缺解耦，`fig:decoupling`）→ Sec. 5.2
  12. `fig8_sensitivity_ablation_dashboard.pdf`（Tornado 灵敏度、SfM×倾角压力网格与消融，`fig:sensitivity`）→ Sec. 6
  13. `fig_field_sop_playbook.pdf`（\$325 现场 SOP 与 Tier A/B/C 工况矩阵，`fig:playbook`）→ Sec. 8.2
- **表格与交叉引用**：英文版 10 张表、中文版 11 张表均含 `\caption{}` 与 `\label{}`；本轮验收补齐了第 8.2 节中对 `fig:playbook` 的显式正文引用（`Figure~\ref{fig:playbook}` / `图~\ref{fig:playbook}`），当前中英两版均达成 `unreferenced_labels = []` 与 `undefined_refs = []`。
- *备注*：`figures/archive_v1/` 保留初版 11 张旧 PDF 备份、`figures/raw_assets/hero_worn_stairs.png` 为高分辨率场景插画素材，均已隔离出主目录，不参与主图统计。

---

## 数值一致性

对照唯一事实源 `results/all_results_summary.json`（及 `results/*.csv`）进行全自动与人工双核验，双轨验证（`Synthetic Ground-Truth` vs. `Heritage Literature Benchmarks`）全程严格分离，无任何数据篡改或跨表冲突：

| 指标模块 | `all_results_summary.json` 权威值 | 英文版 (`paper/en/`) | 中文版 (`paper/zh/`) | 状态 |
| --- | --- | --- | --- | --- |
| 工具包成本 | `325.0` USD | `\$325` | `\$325` | 一致 |
| PDE 网格加密最大相对偏差 | `0.1208` % | `0.1208%` | `0.1208%` | 一致 |
| 倾角误差 ($\sigma_z=0.25 / 0.50\text{ mm}$) | `0.0052`° / `0.0175`° | `0.0052^\circ` / `0.0175^\circ` | `0.0052^\circ` / `0.0175^\circ` | 一致 |
| 比萨斜塔体积偏差 (水平基准 vs. RANSAC) | `902.06` % → `0.912` % | `902.06%` / `0.912%` | `902.06%` / `0.912%` | 一致 |
| 累计步数 MAPE & $\alpha_{\text{up}}$ MAE | `1.9616` % / `0.0038` | `1.9616%` (`1.96%`) / `0.0038` | `1.9616%` (`1.96%`) / `0.0038` | 一致 |
| 四类二维流态准确率 vs. 一维双向错车 | `100.0` % vs. `0.0` % | `100.0%` vs. `0.0%` | `100.0%` vs. `0.0%` | 一致 |
| 4 链 MCMC 收敛与 95% PICP | $\hat{R}=1.00516$, $\text{ESS}=1719.56$, `96.0` % | `1.00516` / `1719.56` / `96.0%` | `1.00516` / `1719.56` / `96.0%` | 一致 |
| 比萨 / 威尔斯下上 / 橡木梯定年 | `650.72` / `761.59` / `567.16` / `260.34` yr | 完全一致 (`RI=0.9593`) | 完全一致 (`RI=0.9593`) | 一致 |
| 去边界 $\psi_{\text{bound}}$ 首末级 FPR & F1 | `50.0` % → `0.0` %, F1=`1.0` | `50.0%` → `0.0%`, `1.000` (Step 19) | `50.0%` → `0.0%`, `1.000` (第 19 级) | 一致 |
| 材料溯源 $\ln BF$ & 橡木/赤松树龄 $A_{\text{tree}}$ | $\ge 2.8469$ (卡拉拉 `11.8749`), `139.98`/`27.99` yr ($R^2=0.9682$) | 完全一致 | 完全一致 | 一致 |
| 四象限高低频 AUC & $k_{\text{eff}}$ 弹性 | 全部 `1.0` / $\alpha_{\text{up}}=0.0$, $T_{\text{MAP}}=-0.0473$ | `1.0000` / `0.0%` / `-0.0473` | `1.0000` / `0.0%` / `-0.0473` | 一致 |

---

## 文本质量门禁

- **匿名与防泄露**：全文不含队伍姓名、学校、真实个人身份或工作流内部文件字样（`RESULTS_REPORT`、`ANALYSIS_MODELING_REPORT`、`DRAWIO_REPORT`、`all_results_summary`、`plan.md`、`todo.md`、`SEED=2025`、`Worker`/`Wave` 等检索结果为 `0` 命中）。Team Control Number 统一标定为 `2500001`。
- **占位符与语言纯度**：`TODO/TBD/XXX/PLACEHOLDER/待补充` 均为 `0` 命中；英文版 `.tex` 源码中 CJK 字符检测为 `0` 命中；中英双版本文、表题、图题语言规范统一（英文版配英文题注，中文版配中文题注并共享纯英文高频矢量 PDF 图）。
- **代码可复现性轻量校验**：8 个 Python 脚本（`code/*.py`）通过 `python -m py_compile` 语法检查，`code/common_physics.py` 锁定全局种子 `SEED = 2025`，`data/raw/*.csv`（4 份）、`data/processed/*.npz`（2 份）、`results/*.csv`（17 份）与 `results/all_results_summary.json` 均完好就绪；本次验收未重新触发全量长耗时 MCMC 与原始脚本覆盖写入，以保护经过 O 奖视觉升级与 `pdfcrop` 优化的 `figures/*.pdf` 最终资产。

---

## 编译

- **英文主论文 (`paper/en/main.tex` → `paper/en/main.pdf`)**：
  - 双遍 `xelatex -interaction=nonstopmode main.tex` 退出码 `0`。
  - 日志审计：`errors=0, missing_char=0, overfull_hbox=0, overfull_vbox=0, undefined=0, warnings=0`。
  - 页数与尺寸：`22` 页总计，正文截止页 `LastMainPage = 21`（严格满足 COMAP $\le 25$ 页上限），第 22 页为不计页数 `Report on Use of AI`；全部页面统一 A4 尺寸 `(595.3 × 841.9 pt)`，文件大小 `4,162 KB`。
- **中文同步翻译版 (`paper/zh/main.tex` → `paper/zh/main.pdf`)**：
  - 双遍 `xelatex -interaction=nonstopmode main.tex` 退出码 `0`。
  - 日志审计：`errors=0, missing_char=0, overfull_hbox=0, overfull_vbox=0, undefined=0, warnings=0`。
  - 页数与尺寸：`20` 页总计，正文截止页 `LastMainPage = 19`，第 20 页为不计页数生成式 AI 使用声明；全部页面统一 A4 尺寸 `(595.3 × 841.9 pt)`。

---

## PDF 视觉检查

使用 `audit_paper_layout.py`（基于 PyMuPDF 以 150 DPI 渲染并拼接接触表）对 **英文版全部 22/22 页** 与 **中文版全部 20/20 页** 执行了逐页直接目视审查：
1. **关键模板页（p.1–p.2）**：Summary Sheet 页眉、比赛控制号、三段子问题定量摘要填充均衡（EN `96.2%`, ZH `83.8%`）；Contents 目录点线对齐、页码精确匹配真实章节页。
2. **主体图文与公式（EN p.3–p.19 / ZH p.3–p.17）**：13 张高分辨率图与 10/11 张三线表无越界、无文字重叠、无图例遮挡、无异常跨页大空白，数学公式（偏微分算子、条件概率与贝叶斯公式）及中英混排字体清晰。
3. **结论、现场备忘录与附录尾页**：独立成页的现场作业备忘录与新版瑞士网格 Figure 13（EN p.20 `89.4%`、ZH p.18 `77.3%`）排布紧凑和谐；References 与 Appendix A 代码节选（EN p.21 `97.7%`、ZH p.19 `97.4%`）无代码行截断；末尾 AI 使用声明独立成页且清零页码计数。

---

## 仍需处理的问题

- **无阻塞性硬错误（提交就绪状态：Ready）**。
- **可选人工提交前动作（非硬错误）**：
  1. 在 COMAP 竞赛官方报名系统确认实际队号后，将 `paper/en/main.tex`（及 `paper/zh/main.tex`）导言区的占位控制号 `2500001` 替换为官方分配的 7 位控制号并重编一遍。
  2. 如需单独生成中文 `.docx` 审阅稿或再次全量重跑物理仿真，请注意先备份 `figures/*.pdf` 中的 v3 优化示意图与 `fig0`/`fig_3d_stair_depressions` 升级资产，避免旧脚本默认绘图输出覆盖当前终稿图形。
