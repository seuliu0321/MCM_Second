# MCM_Second — 2025 MCM Problem A: Testing Time: The Constant Wear On Stairs

本仓库为 **2025 年美国大学生数学建模竞赛（MCM）A 题（Testing Time: The Constant Wear On Stairs）** 全流程建模与双语论文工作区，沿用 `MCM_FirstTest`（2025C）文件管理架构与 `1start-mathmodel` 工作流规范组织。

## 目录结构

- `2025_MCM_Problem_A.pdf`：2025 MCM Problem A 官方英文题面原文
- `plan.md` / `todo.md`：整体流程方案、赛题逐步拆解、建模蓝图、风险控制与阶段待办清单
- `data/raw/`：文献溯源物理/摩擦学/步态生物力学参数表及公开考古楼梯基准廓线数据
- `data/processed/`：正演仿真三维高度场、含噪验证基准与重构净磨损深度场等中间数据
- `code/`：可复现的三维表面重构、正演/反演求解、贝叶斯定年、翻修检测、溯源解耦与绘图脚本
- `results/`：模型反演数值结果、后验分布统计、诊断指标与灵敏度分析导出表
- `figures/`：所有论文图表（英文标注 PDF 矢量图及 `.drawio` 源文件，中英文论文共用）
- `reports/`：各阶段沉淀文档（赛题分析与建模报告、结果报告、图示说明、验收报告）
- `paper/en/`：英文主论文（LaTeX 源码，总页数严格 ≤ 25 页含 Summary Sheet/TOC/References，AI Use Report 附于文末不计入，所有格式与图表调整以此版本为最终标准）
- `paper/zh/`：中文翻译版（LaTeX 源码，仅作对应中文翻译，直接引用 `../../figures/*.pdf`）

## 论文编译说明（LaTeX / XeLaTeX）

项目采用 `xelatex` 编译（需连续运行两遍以确保目录与交叉引用正确解析）：

### PowerShell (Windows)

```powershell
# 英文主论文
Set-Location paper/en; xelatex main.tex; xelatex main.tex

# 中文翻译版
Set-Location paper/zh; xelatex main.tex; xelatex main.tex
```

### Bash

```bash
# 英文主论文
cd paper/en && xelatex main.tex && xelatex main.tex

# 中文翻译版
cd paper/zh && xelatex main.tex && xelatex main.tex
```
