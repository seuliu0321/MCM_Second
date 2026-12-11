# Non-Data Diagrams & Multi-Tool Generation Report (`DRAWIO_REPORT.md`)

**Stage**: Stage 3 (`4drawio` / Wave 1 Worker 4)  
**Target Workspace**: `d:\Desktop\美赛\MCM_Second`  
**Color & Typography System**: Morandi Pastel Palette + `#222222` Charcoal Ink + Times / `newtxtext` Serif Vector Typography (`pdf.fonttype=42` / Type 1 embedded, zero Type 3 fonts, 100% pure English)

---

## 1. Primary Deliverables Inventory (`figures/`)

| Deliverable PDF | Draw.io Editable Source | Diagram Type | Modeling Report Source | Paper Placement | QA Status (`verify_figures.py --strict`) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `figures/fig_roadmap.pdf` | `figures/fig_roadmap.drawio` | Overall Technical Roadmap ("Our Work") | `ANALYSIS_MODELING_REPORT.md` §1 | Section 1 / Overview (after Introduction & Problem Restatement) | **PASS** (`8.93 x 3.60 in`, Vector PDF, 11 fonts, 0 issues, 0 warnings) |
| `figures/fig_field_sop_playbook.pdf` | `figures/fig_field_sop_playbook.drawio` | Low-Cost Field SOP, Reconstruction & Playbook Flowchart | `ANALYSIS_MODELING_REPORT.md` §2.1, §4.2, §6.3 | Section 2 / Section 6.3 (Field Protocol & Archaeologist Playbook) | **PASS** (`8.53 x 4.43 in`, Vector PDF, 10 fonts, 0 issues, 0 warnings) |
| `figures/fig_pde_bayes_arch.pdf` | `figures/fig_pde_bayes_arch.drawio` | Nonlinear PDE – Cross-Step Bayes – 4D Symmetry-Breaking Architecture | `ANALYSIS_MODELING_REPORT.md` §4.3, §5.2–5.4, §6.2 | Section 3 / Section 4 (Mathematical Coupling Architecture) | **PASS** (`8.14 x 5.03 in`, Vector PDF, 12 fonts, 0 issues, 0 warnings) |

> **Cleanliness Note**: Per `SPEC.md` §2, `figures/` contains **only** the 3 primary non-data `.drawio` source files and 3 promoted primary `.pdf` files (alongside the 8 primary data PDFs). All intermediate candidate sources, scripts, LaTeX logs, and alternative PDFs are isolated under `reports/diagram_candidates/`.

---

## 2. Multi-Tool Candidate Archive & Selection Rationale (`reports/diagram_candidates/`)

Because `draw.io.exe` is not installed on the host PATH, three independent representations were maintained for each diagram to guarantee both **interactive human editability** (`.drawio` XML) and **publication-grade cropped vector PDF output**:

1. **Tool A — LaTeX TikZ (`standalone` + `newtxtext`/`newtxmath`, compiled via `pdflatex` + `pdfcrop`)** *(Promoted to `figures/fig_*.pdf`)*
   - **Strengths**: Native TeX mathematical typesetting ($\sqrt{1+|\nabla w_s|^2}$, $\nu_{\text{edge}}(\kappa_s)\nabla^2 w_s$, $\Lambda_{c,d}$, $\psi_{\text{bound}}(s)$, $\widetilde{\mathcal{F}}_S(\boldsymbol{\vartheta})$, $\mathcal{S}_{\text{intact}}$), tight automated bounding-box cropping via `pdfcrop`, zero text wrapping glitches, exact Times typography matching `mcmthesis`.
   - **Files**:
     - `reports/diagram_candidates/roadmap/fig_roadmap_tikz.{tex,pdf}`
     - `reports/diagram_candidates/field_sop_playbook/fig_field_sop_playbook_tikz.{tex,pdf}`
     - `reports/diagram_candidates/pde_bayes_arch/fig_pde_bayes_arch_tikz.{tex,pdf}`

2. **Tool B — Python Vector Matplotlib (`FancyBboxPatch` + `FancyArrowPatch`, `pdf.fonttype=42`, STIX/Times)**
   - **Strengths**: Pure programmatic geometry with exact canvas aspect ratios (`6.92–7.09 in` width), easy parameter/text scripting without a TeX compiler.
   - **Files**:
     - `reports/diagram_candidates/roadmap/{py_roadmap.py,fig_roadmap_py.pdf}`
     - `reports/diagram_candidates/field_sop_playbook/{py_field_sop_playbook.py,fig_field_sop_playbook_py.pdf}`
     - `reports/diagram_candidates/pde_bayes_arch/{py_pde_bayes_arch.py,fig_pde_bayes_arch_py.pdf}`

3. **Tool C — Editable Draw.io XML (`figures/fig_*.drawio`)**
   - **Strengths**: Interactive drag-and-drop visual editing in Draw.io Desktop or `app.diagrams.net` with identical Morandi hex tokens (`#E8F1F8/#4A7EB3`, `#E9F5EE/#3B8E6C`, `#FDF0E6/#D47A3A`, `#FBEAEA/#C24B4B`, `#F1ECF7/#7A5EA8`, `#F7F8FA/#8D99AE`) and orthogonal rounded edge routing.
   - **DrawIO CLI Export Commands** (if Draw.io Desktop is installed locally later and `.drawio` edits need re-exporting):
     ```powershell
     # Windows Draw.io Desktop CLI export + pdfcrop
     & "C:\Program Files\draw.io\draw.io.exe" --export --format pdf --crop --output figures/fig_roadmap.pdf figures/fig_roadmap.drawio
     & "C:\Program Files\draw.io\draw.io.exe" --export --format pdf --crop --output figures/fig_field_sop_playbook.pdf figures/fig_field_sop_playbook.drawio
     & "C:\Program Files\draw.io\draw.io.exe" --export --format pdf --crop --output figures/fig_pde_bayes_arch.pdf figures/fig_pde_bayes_arch.drawio
     ```

### Tool Comparison Matrix

| Criterion | Tool A: LaTeX TikZ + `pdfcrop` *(Promoted)* | Tool B: Python Vector Matplotlib | Tool C: Draw.io XML |
| :--- | :--- | :--- | :--- |
| Mathematical Formula Fidelity | **Best** (native `newtxmath` PDEs, integrals, hats/tildes) | Good (`mathtext` STIX subset) | Limited (plain HTML/MathJax) |
| Typography & Kerning | **Best** (identical to `mcmthesis` Times body) | Good (Times/STIX serif) | Dependent on local font |
| Arrow Routing & Container Margins | **Best** (exact `calc`/`fit` coordinates, zero crossing) | Good (explicit polyline routing) | Interactive GUI adjustment |
| Interactive Human Editing | Code edit (`.tex`) | Code edit (`.py`) | **Best** (GUI drag-and-drop) |

---

## 3. Excluded Diagrams & Rationale

Per `4drawio/SKILL.md` and `SPEC.md` §5.3, **no data charts** (histograms, error curves, convergence curves, heatmaps, MCMC corner plots, sensitivity tornado charts) were generated in Stage 3; those 8 quantitative data figures (`fig1`–`fig8`) belong exclusively to Stage 2 (`3coding-visual`).

---

## 4. Automated QA & Visual Inspection Record (`G_VIS`)

## 5. O-Award Visual Storytelling Upgrade (v2 TikZ + Icon & Mini-Thumbnail Redesign)

To eliminate dense engineering text boxes and deliver immediate 5-second visual storytelling on par with Outstanding Winner papers, all three primary diagrams were redesigned under `code/diagrams/`:
- Shared pure-TikZ vector icon kit (`code/diagrams/stair_icons.tex`) providing 15 custom icons (`\iconStairs`, `\iconFootUp`, `\iconFootDown`, `\iconClock`, `\iconRunner`, `\iconHammer`, `\iconCamera`, `\iconLaser`, `\iconGauge`, `\iconHardness`, `\iconRoughness`, `\iconTreeRing`, `\iconRock`, `\iconShield`, `\iconBulb`).
- `figures/fig_roadmap.pdf` (`8.15 x 4.17 in`): Top section navigation bar, left `Stage I` physics column with embedded tilt & PDE cross-section mini-sketches, right `Stage II` paired hollow-arrow archaeological inference cards, and full-width dual-track validation banner.
- `figures/fig_field_sop_playbook.pdf` (`7.00 x 4.89 in`): 6 illustrated `$325` field-kit cards, 3-panel visual RANSAC reconstruction strip, and zero-crossing decision tree feeding traffic-light `Tier A / B / C` reliability cards.
- `figures/fig_pde_bayes_arch.pdf` (`7.07 x 3.36 in`): 3-column mathematical flow with embedded TikZ mini-plots (carved stone cross-section, 2D Bayesian contour ellipse, PELT step-change profile, and log-log hyperbola intersected by 4 orthogonal bands).
- All 3 v2 TikZ renders were compiled via `pdflatex` + `pdfcrop`, archived to `reports/diagram_candidates/*_tikz_v2.pdf`, and passed `verify_figures.py --strict` (`0 issue(s) | 0 warning(s)`) plus direct PNG visual inspection.

## 6. O-Award Clean-Grid Alignment (v3 Redesign for Fig. 2 & Fig. 13)

To match the Swiss-grid visual clarity and 3-color semantic restraint of 2025 MCM Problem A O-award papers:
- `figures/fig_roadmap.pdf` (`6.01 x 3.56 in`, archived as `reports/diagram_candidates/fig_roadmap_tikz_v3.pdf`): Re-architected with strict twin-column (`Core Physics Model` $\Rightarrow$ `Further Archaeological Problems`) symmetry, vertical `Field Measurements ($325)` strip, crisp 2D bottom-up tensor foundation, 5 equal-height `Method -> Problem` rows with hollow directional arrows, zero numeric clutter, and twin Sage-Teal synthesis banners (`Dual-Track Validation` and `Sensitivity -> Strengths -> Conclusion`).
- `figures/fig_field_sop_playbook.pdf` (`6.01 x 3.85 in`, archived as `reports/diagram_candidates/fig_field_sop_playbook_tikz_v3.pdf`): Unified to three equal-width Swiss-grid dashed containers (`Stage 1` 6 uniform field-kit cards $\rightarrow$ `Stage 2` 3 savebox-isolated surface-reconstruction cards $\rightarrow$ `Stage 3` 3×3 zero-crossing diagnostic matrix linking site condition, active 4D channels, and Tier A/B/C action tiers).
- Both v3 PDFs passed `verify_figures.py --strict` (`0 issue(s) | 0 warning(s)`) and direct PNG visual inspection.


All 6 candidate PDFs and all 3 promoted `figures/fig_*.pdf` files were audited using `verify_figures.py --strict` and visually inspected via rendered 200 DPI PNG previews (`read_file`):

- **Automated Audit (`verify_figures.py --strict`)**:
  - `reports/diagram_candidates`: **6 inspected | 0 issue(s) | 0 warning(s)**
  - `figures/fig_roadmap.pdf`: **PASS** (`8.93 x 3.60 in`, Vector PDF, 0 issues, 0 warnings)
  - `figures/fig_field_sop_playbook.pdf`: **PASS** (`8.53 x 4.43 in`, Vector PDF, 0 issues, 0 warnings)
  - `figures/fig_pde_bayes_arch.pdf`: **PASS** (`8.14 x 5.03 in`, Vector PDF, 0 issues, 0 warnings)
- **Visual Inspection Defect Fixes Completed**:
  1. Switched TikZ font setup from XeLaTeX `mathptmx` (which lacked `TU/ptm/b/n` bold shape and stretched math spacing) to `pdflatex` + `newtxtext,newtxmath` for crisp bold Times headers and standard math spacing.
  2. In `fig_roadmap_tikz`: lowered Stage III and widened horizontal stage gaps so the distribution bus arrow from Module 2 routes cleanly between Stage I/II and Stage III without touching `Literature & Dual-Track Benchmarks`.
  3. In `fig_field_sop_playbook_tikz`: shifted Tier A/B/C cards rightward (`x=15.15`) and dedicated an unobstructed routing corridor (`x=8.45`) so the `Indoor / Narrow` and `w_max < 1 mm` decision branches never cross the `4-Quadrant` summary box or overlap card borders.
  4. In `fig_pde_bayes_arch_tikz`: expanded the vertical corridor between top blocks (A/B) and bottom blocks (C/D) so the `B -> C` arrow clears container headers cleanly.

---

## 5. Paper Integration & LaTeX Caption Recommendations (`5writing`)

1. **`figures/fig_roadmap.pdf`** $\to$ **Section 1 (Introduction / Model Overview, `"Our Work"`)**
   - Suggested width: `\includegraphics[width=0.98\textwidth]{figures/fig_roadmap.pdf}`
   - Suggested caption focus: End-to-end closed-loop architecture linking the `<$350` 6-tool nondestructive field kit and dual-track benchmarks through RANSAC+Huber tilt stripping (Module 1), the nonlinear free-boundary wear PDE with 2D lane-gait tensor $\Lambda_{c,d}$ (Module 2), and the three coupled subproblem inference engines (SP1–SP3) with intact-step refinement $\mathcal{S}_{\text{intact}} = \{1,\dots,S\} \setminus \hat{\mathcal{S}}_{\text{rep}}$ and archaeologist reliability grading.
2. **`figures/fig_field_sop_playbook.pdf`** $\to$ **Section 2 (Data & Field Protocol) or Section 6.3 (Archaeologist Field Playbook)**
   - Suggested width: `\includegraphics[width=0.98\textwidth]{figures/fig_field_sop_playbook.pdf}`
   - Suggested caption focus: Two-person, ~45-minute, `$325` 6-tool nondestructive acquisition SOP, four-step unworn-margin RANSAC+Huber baseline reconstruction, and the conditional Tier A/B/C reliability decision tree across wear depth, stair width, environmental exposure, and prior strength.
3. **`figures/fig_pde_bayes_arch.pdf`** $\to$ **Section 3 / Section 4 (Mathematical Coupling & Symmetry-Breaking Architecture)**
   - Suggested width: `\includegraphics[width=0.98\textwidth]{figures/fig_pde_bayes_arch.pdf}`
   - Suggested caption focus: Mathematical coupling across the four core operators: (A) forward nonlinear PDE with normal recession, nosing fillet diffusion, and Boltzmann deep-groove drift; (B) 6D orthogonal sufficient statistics and `<0.2 ms` calibrated surrogate for prior consistency checking; (C) two-stage DE + 4-chain adaptive MCMC dating coupled with $\psi_{\text{bound}}(s)$ PELT renovation filtering; and (D) the four orthogonal channels ($g_1$–$g_4$) breaking the $N_{\text{daily}} \cdot T_{\text{stair}} = \text{const}$ hyperbola across all four building quadrants.
