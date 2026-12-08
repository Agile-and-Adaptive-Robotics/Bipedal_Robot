# Unresolved dissertation proposals

76 open items, ordered by manuscript appearance. Stable review IDs identify each issue even when its display number changes. Proposed manuscript changes remain pending unless an explicit author ruling says otherwise.

**Three recurring advisor questions**

Often, the advisor wants to know whether a passage addresses at least one of these three concerns:

> Q1. “did you have to do anything to correct after testing? If not, why call it out?”

> Q2. “why is this important? what did you do about it?”

> Q3. “There is a lot of emphases in this section on 'checking'. One assumes you are checking all your work... Additionally/alternatively you can show with data that things are what they should be.”

Each Chapter 6 entry now identifies the applicable question(s), what the proposal answers, and what remains unresolved. Grammar, typography, or credit issues need not fit all three questions; any exception is stated.

**How to read the evidence**

Highlighted text is the exact selection attached to a comment. Comment scope states whether the criticism concerns that word, a sentence, the paragraph, a table, or a section. A word used to attach a comment is not automatically its subject. The full original passage is retained, with adjacent context where the reference or flow requires it.

Printed pages refer to the saved 360-page working proof. The official submission PDFs, manuscript, and model files are preserved. Ben has not reviewed the pending November proposals. The unsupported justification for re-enabling 19 muscles is withdrawn in stable items 70–71.

Remote reports: the full ZCode review, November 25 checkpoint, bibliography findings, and MATLAB/spiking summaries were copied through Remote Desktop and read. No further SSH attempts were made. Evidence limits and remaining missing supporting records are in REMOTE_REVIEW_ACCESS.md.

## 1. Original review item 43

**Problem description — ZCode’s full original entry**

> Eq. (3.5) hard-codes the 10 mm offset 0.0075 m while quoting 20 mm coefficients (offset 0.013 m); figure axis labels use φ vs ⌀ in prose. [ME reader]

**(a) Original text**

`chapters/20-muscles.tex:73`

```latex
\begin{equation}
    F_{max}(l_{0},P_\text{max}) = a_1 \cdot P \cdot \arctan{(a_2 \cdot P \cdot (l_{0}-0.0075))} \label{eq:Fmax_3D}
\end{equation}
```

`chapters/20-muscles.tex:114`

```latex
\begin{align}
    F_{620_{10}} &= \qty{303.5}{\N}\cdot \arctan{( \qty{19.03}{\per\metre} \cdot (l_0-0.0075))}  \label{eq:Fmax10} \\[10pt]
    F_{620_{20}} &= \qty{922.4}{\N} \cdot \arctan{(\qty{15.37}{\per\m} \cdot (l_0-0.013))} \label{eq:Fmax20}
\end{align}
```

**(b) Codex proposed changes**

Do not change 0.0075 to 0.013 inside the pressure-dependent expression without confirming which diameter and offset were used to fit its coefficients. The two verified diameter-specific force-length equations print different offsets; the corresponding original fit record is required to resolve the general expression. If Ben authorizes artwork notation changes separately, replace diameter glyph φ with the engineering diameter symbol only where φ actually denotes diameter; do not alter a joint-angle φ. No protected equation or figure is changed by this proposal.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: none (published-chapter erratum item; Ben's ruling preserves Chapter 3 scientific content and artwork). Codex's proposal passes: it makes no edit to the protected equations or figures and keeps the 0.0075 vs 0.013 m offset and diameter-glyph erratum pending Ben's authorization and the original fit record. No change is warranted.


ZCode placed this item under **“Protected Chapter 3 (no edits proposed; for Ben’s erratum list)”**. It did not propose an applied manuscript change or provide replacement text. The complete discrepancy and numbers are preserved in its original entry above.

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

The diameter-specific offset changes the equation’s meaning. An erratum should distinguish the two offsets from a purely graphical diameter-symbol correction. Keep the published content unchanged until authorized.

---



## 2. Original review item 49

**Problem description — incoming review**

ZCode recommends dropping a lone Results subsection (3.2.1), while preserving all five Discussion subsections. This is separate from the earlier question about flat printed Discussion heading levels.

**(a) Original text**

Current working source: `Final/chapters/20-muscles.tex:104`

```latex
\section{Results}
```

**(b) Codex proposed changes**

Treat this as a structural author decision. If approved, remove only the lone Results subsection heading after verifying its full title, retain its content and four unnumbered headings, and retain the five Discussion subsections. Do not expand or rewrite the published scientific text.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: none (structural heading-level choice in protected Chapter 3). Codex's proposal passes: it treats removing the lone 3.2.1 heading as an author decision while preserving all published scientific text and the five Discussion subsections. No change is warranted unless Ben approves dropping the heading.


Forwarded ZCode recommendation: “drop the lone 3.2.1 heading and keep the five Discussion subsections.”

**(d) Approval state**

Pending author approval; published chapter remains protected.

---

## 3. Original review item 42

**Problem description — ZCode’s full original entry**

> Table 3.1 likely transposed column pair: Eq. (3.5) at 620 kPa is numerically Eq. (3.7), yet the "Our Model" statistics differ, and Eq. (3.5)'s Festo block coincides with Eq. (3.7)'s model block to three digits. [ME reader]

**(a) Original text**

`chapters/20-muscles.tex:142`

```latex
\begin{sidewaystable}[p]
\centering
\begingroup
\singlespacing
\fontsize{10}{12}\selectfont
\setlength{\tabcolsep}{3pt}
\renewcommand{\arraystretch}{1.15}
\caption{Maximum force equation coefficient values with confidence intervals (CI) and goodness-of-fit measures. Equation~(\ref{eq:Fmax_3D}) is compared to data taken at \qty{620}{\kPa}. Equations~(\ref{eq:Fmax10}) and (\ref{eq:Fmax20}) are compared against maximum force from using the Festo tool. It was not necessary to fit an adjusted $\text{R}^2$ in \mbox{these cases.}} 
\label{tab:Fmax}
\begin{tabular}{@{}cllrrrrrr@{}}
\toprule
\multirow{2}{*}{\textbf{Equation}} &
  \multirow{2}{*}{\textbf{Coefficient}} &
  \multirow{2}{*}{\textbf{CI (95\%)}} &
  \multicolumn{3}{c}{\textbf{Our Model}} &
  \multicolumn{3}{c}{\textbf{Festo Tool}} \\  
 &
   &
   &
  \multicolumn{1}{l}{\textbf{Adj. $\text{R}^2$}} &
  \multicolumn{1}{l}{\textbf{RMSE}} &
  \textbf{Max. Error} &
  \multicolumn{1}{l}{\textbf{Adj. $\text{R}^2$}} &
  \multicolumn{1}{l}{\textbf{RMSE}} &
  \textbf{Max. Error} \\ \midrule 
\multirow{2}{*}{\eqref{eq:Fmax_3D}} &
  $a_1 =   \qty{0.4895}{\N\per\kPa}$ &
  (0.4822, 0.4968) &
  \multicolumn{1}{l}{\multirow{2}{*}{0.9945}} &
  \multicolumn{1}{l}{\multirow{2}{*}{11.61 N}} &
  \multirow{2}{*}{55.3 N} &
  \multicolumn{1}{l}{\multirow{2}{*}{0.9854}} &
  \multicolumn{1}{l}{\multirow{2}{*}{14.7 N}} &
  \multirow{2}{*}{30.9 N} \\ 
 &
  $a_2 =   \qty{0.03068}{\per\kPa\per\m}$ &
  (0.0282, 0.03317) &
  \multicolumn{1}{l}{} &
  \multicolumn{1}{l}{} &
   &
  \multicolumn{1}{l}{} &
  \multicolumn{1}{l}{} &
   \\ \midrule
\multirow{2}{*}{\eqref{eq:Fmax10}} &
  $b_1   =\qty{303.5}{\N}$ &
  (300, 308) &
  \multicolumn{1}{l}{\multirow{2}{*}{0.9854}} &
  \multicolumn{1}{l}{\multirow{2}{*}{14.72 N}} &
  \multirow{2}{*}{30.9 N} &
  \multicolumn{1}{c}{\multirow{2}{*}{--}} &
  \multicolumn{1}{l}{\multirow{2}{*}{189.9 N}} &
  \multirow{2}{*}{375.6 N} \\ 
 &
  $b_2 =   \qty{19.03}{\per\m}$ &
  (17.48, 20.57) &
  \multicolumn{1}{l}{} &
  \multicolumn{1}{l}{} &
   &
  \multicolumn{1}{l}{} &
  \multicolumn{1}{l}{} &
   \\ \midrule
\multirow{2}{*}{\eqref{eq:Fmax20}} &
  $b_1 =   \qty{922.4}{\N}$ &
  (914.2, 930.7) &
  \multicolumn{1}{l}{\multirow{2}{*}{0.9945}} &
  \multicolumn{1}{l}{\multirow{2}{*}{23.83 N}} &
  \multirow{2}{*}{62.1 N} &
  \multicolumn{1}{c}{\multirow{2}{*}{--}} &
  \multicolumn{1}{l}{\multirow{2}{*}{668.4 N}} &
  \multirow{2}{*}{1590.1 N} \\ 
 &
  $b_2=\qty{15.37}{\per\m}$ &
  (14.75, 15.98) &
  \multicolumn{1}{l}{} &
  \multicolumn{1}{l}{} &
   &
  \multicolumn{1}{l}{} &
  \multicolumn{1}{l}{} &
   \\ \bottomrule
\end{tabular}

\vspace{1.5em}
\caption{Normalized isometric BPA force equation (Equation~(\ref{eq:Fstar})) coefficient values and goodness-of-fit measures.}
\label{tab:Fstar}
\begin{tabular}{@{}cllrrrrrr@{}}
\toprule
\multirow{2}{*}{\textbf{BPA}} &
  \multirow{2}{*}{\textbf{Coefficient}} &
  \multirow{2}{*}{\textbf{CI (95\%)}} &
  \multicolumn{3}{c}{\textbf{Model}} &
  \multicolumn{3}{c}{\textbf{Validation}} \\ 
& & &
  \multicolumn{1}{l}{\textbf{Adj. $\text{R}^2$}} &
  \multicolumn{1}{l}{\textbf{RMSE}} &
  \textbf{Max. Error} &
  \multicolumn{1}{l}{\textbf{Adj. $\text{R}^2$}} &
  \multicolumn{1}{l}{\textbf{RMSE}} &
  \textbf{Max. Error} \\ \midrule
\multirow{3}{*}{$\diameter$\qty{10}{\mm}} &
  $c_0 = 0.5682$ & (0.5584, 0.578) &
  \multicolumn{1}{l}{\multirow{3}{*}{0.9998}} &
  \multicolumn{1}{l}{\multirow{3}{*}{0.005118}} &
  \multirow{3}{*}{10.3\%} &
  \multicolumn{1}{l}{\multirow{3}{*}{0.9994}} &
  \multicolumn{1}{l}{\multirow{3}{*}{0.0245409}} &
  \multirow{3}{*}{10.6\%} \\ \cmidrule{2-3}
& $c_1 = 4.254$ & (4.126, 4.383) &
  \multicolumn{1}{l}{} & \multicolumn{1}{l}{} & &
  \multicolumn{1}{l}{} & \multicolumn{1}{l}{} & \\ \cmidrule{2-3}
& $c_2 = 0.5597$ & (0.5429, 0.5766) &
  \multicolumn{1}{l}{} & \multicolumn{1}{l}{} & &
  \multicolumn{1}{l}{} & \multicolumn{1}{l}{} & \\ \midrule
\multirow{3}{*}{$\diameter$\qty{20}{\mm}} &
  $c_0 = 0.2579$ & (0.2401, 0.2756) &
  \multicolumn{1}{l}{\multirow{3}{*}{0.992}} &
  \multicolumn{1}{l}{\multirow{3}{*}{0.02294}} &
  \multirow{3}{*}{6.8\%} &
  \multicolumn{1}{l}{\multirow{3}{*}{0.9943}} &
  \multicolumn{1}{l}{\multirow{3}{*}{0.0231303}} &
  \multirow{3}{*}{5.7\%} \\ \cmidrule{2-3}
& $c_1 = 6.477$ & (5.558, 7.396) &
  \multicolumn{1}{l}{} & \multicolumn{1}{l}{} & &
  \multicolumn{1}{l}{} & \multicolumn{1}{l}{} & \\ \cmidrule{2-3}
& $c_2 = 1.321$ & (1.239, 1.403) &
\multicolumn{1}{l}{} & \multicolumn{1}{l}{} & &
\multicolumn{1}{l}{} & \multicolumn{1}{l}{} & \\ \bottomrule
\end{tabular}

\endgroup
\end{sidewaystable}
```

**(b) Codex proposed changes**

Do not swap the Table 3.1 blocks based only on their similar displayed statistics. Recompute every displayed RMSE, maximum residual, and adjusted R² for Eq. (3.5) and the diameter-specific Eq. (3.7)/(3.8) against their stated comparison datasets, then map each resulting block back to its current heading. Exact replacement cells are not yet verified. The complete live table is reproduced below, preserving the evidence for the suspected transposition.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q3 (reconciling Table 3.1 statistics with data rather than guessing from rounded values). Codex's proposal passes: it refuses to swap columns without recomputing against the original datasets and preserves protected Chapter 3. No manuscript change is warranted under Ben's ruling.

**Ben's ruling (December 3), after the re-run.** Change Table 3.1 so that the three "Festo Tool" cells of the Eq. (3.5) row are dashes: row 1, columns 7, 8, and 9, now 0.9854, 14.7 N, and 30.9 N (Ben: "it should be all dashes"). The re-run of `Testing_Data/Fmax_CurveFit.m`, `Fmax_fitTool.sfit`, `Fmax_20mm.sfit`, and `Fmax_Festo.m` showed that those three cells repeat the "Our Model" numbers of the Eq. (3.7) row (row 2, columns 4, 5, and 6), and that every other cell of the table matches the saved fits. The "Festo Tool" columns hold the difference between the equation's curve and the Festo tool's curve (the saved sessions use the Festo tables as validation data for the fitted curves); no such comparison was computed for Eq. (3.5). Figure 3.2 comes from `Testing_Data/2022_02_Festo/MaxForce10.fig` and `MaxForce20.fig`, which each hold three lines: experimental data, Festo data, and model fit. Not yet applied to the chapter.


ZCode placed this item under **“Protected Chapter 3 (no edits proposed; for Ben’s erratum list)”**. It did not propose an applied manuscript change or provide replacement text. The complete discrepancy and numbers are preserved in its original entry above.

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

An apparent swapped table block needs its generating results, not just matching rounded values. Keep the transposition hypothesis pending until the original table data establish it. Do not rerun model fitting to resolve a possible layout error.

---



## 4. Original review item 39

**Problem description — ZCode’s full original entry**

> Prose RMSE 0.004537/10.6 % matches neither Table 3.2 column (Model 0.005118/10.3 %; Validation 0.0245/10.6 %). [ME reader + prior review + mine]

**(a) Original text**

`chapters/20-muscles.tex:316`

```latex
We therefore derived our own equation for isometric force in the BPA as a function of pressure and contraction. Visual analysis of the experimental data shows an exponential relationship between $\epsilon^*$ and $F^*$, and a linear relationship between $P^*$ and $F$. We fit a surface to the data using Nonlinear Least Squares and a Least Absolute Residual robustness such that it is described by 
Equation~\eqref{eq:Fstar}.
For the $\diameter$\qty{10}{\mm} BPAs, the result of the improved fit can be seen in Figure \ref{fig:GenForceFit}\textbf{(a)}. The adjusted $\text{R}^2=0.9998$, a $\text{RMSE}=0.004537$, and a maximum absolute residual of $10.6\%$. Solving (\ref{eq:Fstar}) for the $\diameter$\qty{20}{\mm} BPA, yields different coefficients, and results are seen in \mbox{Figure~\ref{fig:GenForceFit}\textbf{(b)}.} Coefficient values and goodness-of-fit statistics are found in Table \ref{tab:Fstar}.
```

`chapters/20-muscles.tex:142`

```latex
\begin{sidewaystable}[p]
\centering
\begingroup
\singlespacing
\fontsize{10}{12}\selectfont
\setlength{\tabcolsep}{3pt}
\renewcommand{\arraystretch}{1.15}
\caption{Maximum force equation coefficient values with confidence intervals (CI) and goodness-of-fit measures. Equation~(\ref{eq:Fmax_3D}) is compared to data taken at \qty{620}{\kPa}. Equations~(\ref{eq:Fmax10}) and (\ref{eq:Fmax20}) are compared against maximum force from using the Festo tool. It was not necessary to fit an adjusted $\text{R}^2$ in \mbox{these cases.}} 
\label{tab:Fmax}
\begin{tabular}{@{}cllrrrrrr@{}}
\toprule
\multirow{2}{*}{\textbf{Equation}} &
  \multirow{2}{*}{\textbf{Coefficient}} &
  \multirow{2}{*}{\textbf{CI (95\%)}} &
  \multicolumn{3}{c}{\textbf{Our Model}} &
  \multicolumn{3}{c}{\textbf{Festo Tool}} \\  
 &
   &
   &
  \multicolumn{1}{l}{\textbf{Adj. $\text{R}^2$}} &
  \multicolumn{1}{l}{\textbf{RMSE}} &
  \textbf{Max. Error} &
  \multicolumn{1}{l}{\textbf{Adj. $\text{R}^2$}} &
  \multicolumn{1}{l}{\textbf{RMSE}} &
  \textbf{Max. Error} \\ \midrule 
\multirow{2}{*}{\eqref{eq:Fmax_3D}} &
  $a_1 =   \qty{0.4895}{\N\per\kPa}$ &
  (0.4822, 0.4968) &
  \multicolumn{1}{l}{\multirow{2}{*}{0.9945}} &
  \multicolumn{1}{l}{\multirow{2}{*}{11.61 N}} &
  \multirow{2}{*}{55.3 N} &
  \multicolumn{1}{l}{\multirow{2}{*}{0.9854}} &
  \multicolumn{1}{l}{\multirow{2}{*}{14.7 N}} &
  \multirow{2}{*}{30.9 N} \\ 
 &
  $a_2 =   \qty{0.03068}{\per\kPa\per\m}$ &
  (0.0282, 0.03317) &
  \multicolumn{1}{l}{} &
  \multicolumn{1}{l}{} &
   &
  \multicolumn{1}{l}{} &
  \multicolumn{1}{l}{} &
   \\ \midrule
\multirow{2}{*}{\eqref{eq:Fmax10}} &
  $b_1   =\qty{303.5}{\N}$ &
  (300, 308) &
  \multicolumn{1}{l}{\multirow{2}{*}{0.9854}} &
  \multicolumn{1}{l}{\multirow{2}{*}{14.72 N}} &
  \multirow{2}{*}{30.9 N} &
  \multicolumn{1}{c}{\multirow{2}{*}{--}} &
  \multicolumn{1}{l}{\multirow{2}{*}{189.9 N}} &
  \multirow{2}{*}{375.6 N} \\ 
 &
  $b_2 =   \qty{19.03}{\per\m}$ &
  (17.48, 20.57) &
  \multicolumn{1}{l}{} &
  \multicolumn{1}{l}{} &
   &
  \multicolumn{1}{l}{} &
  \multicolumn{1}{l}{} &
   \\ \midrule
\multirow{2}{*}{\eqref{eq:Fmax20}} &
  $b_1 =   \qty{922.4}{\N}$ &
  (914.2, 930.7) &
  \multicolumn{1}{l}{\multirow{2}{*}{0.9945}} &
  \multicolumn{1}{l}{\multirow{2}{*}{23.83 N}} &
  \multirow{2}{*}{62.1 N} &
  \multicolumn{1}{c}{\multirow{2}{*}{--}} &
  \multicolumn{1}{l}{\multirow{2}{*}{668.4 N}} &
  \multirow{2}{*}{1590.1 N} \\ 
 &
  $b_2=\qty{15.37}{\per\m}$ &
  (14.75, 15.98) &
  \multicolumn{1}{l}{} &
  \multicolumn{1}{l}{} &
   &
  \multicolumn{1}{l}{} &
  \multicolumn{1}{l}{} &
   \\ \bottomrule
\end{tabular}

\vspace{1.5em}
\caption{Normalized isometric BPA force equation (Equation~(\ref{eq:Fstar})) coefficient values and goodness-of-fit measures.}
\label{tab:Fstar}
\begin{tabular}{@{}cllrrrrrr@{}}
\toprule
\multirow{2}{*}{\textbf{BPA}} &
  \multirow{2}{*}{\textbf{Coefficient}} &
  \multirow{2}{*}{\textbf{CI (95\%)}} &
  \multicolumn{3}{c}{\textbf{Model}} &
  \multicolumn{3}{c}{\textbf{Validation}} \\ 
& & &
  \multicolumn{1}{l}{\textbf{Adj. $\text{R}^2$}} &
  \multicolumn{1}{l}{\textbf{RMSE}} &
  \textbf{Max. Error} &
  \multicolumn{1}{l}{\textbf{Adj. $\text{R}^2$}} &
  \multicolumn{1}{l}{\textbf{RMSE}} &
  \textbf{Max. Error} \\ \midrule
\multirow{3}{*}{$\diameter$\qty{10}{\mm}} &
  $c_0 = 0.5682$ & (0.5584, 0.578) &
  \multicolumn{1}{l}{\multirow{3}{*}{0.9998}} &
  \multicolumn{1}{l}{\multirow{3}{*}{0.005118}} &
  \multirow{3}{*}{10.3\%} &
  \multicolumn{1}{l}{\multirow{3}{*}{0.9994}} &
  \multicolumn{1}{l}{\multirow{3}{*}{0.0245409}} &
  \multirow{3}{*}{10.6\%} \\ \cmidrule{2-3}
& $c_1 = 4.254$ & (4.126, 4.383) &
  \multicolumn{1}{l}{} & \multicolumn{1}{l}{} & &
  \multicolumn{1}{l}{} & \multicolumn{1}{l}{} & \\ \cmidrule{2-3}
& $c_2 = 0.5597$ & (0.5429, 0.5766) &
  \multicolumn{1}{l}{} & \multicolumn{1}{l}{} & &
  \multicolumn{1}{l}{} & \multicolumn{1}{l}{} & \\ \midrule
\multirow{3}{*}{$\diameter$\qty{20}{\mm}} &
  $c_0 = 0.2579$ & (0.2401, 0.2756) &
  \multicolumn{1}{l}{\multirow{3}{*}{0.992}} &
  \multicolumn{1}{l}{\multirow{3}{*}{0.02294}} &
  \multirow{3}{*}{6.8\%} &
  \multicolumn{1}{l}{\multirow{3}{*}{0.9943}} &
  \multicolumn{1}{l}{\multirow{3}{*}{0.0231303}} &
  \multirow{3}{*}{5.7\%} \\ \cmidrule{2-3}
& $c_1 = 6.477$ & (5.558, 7.396) &
  \multicolumn{1}{l}{} & \multicolumn{1}{l}{} & &
  \multicolumn{1}{l}{} & \multicolumn{1}{l}{} & \\ \cmidrule{2-3}
& $c_2 = 1.321$ & (1.239, 1.403) &
\multicolumn{1}{l}{} & \multicolumn{1}{l}{} & &
\multicolumn{1}{l}{} & \multicolumn{1}{l}{} & \\ \bottomrule
\end{tabular}

\endgroup
\end{sidewaystable}
```

**(b) Codex proposed changes**

Do not replace 0.004537 with 0.005118 merely because the latter appears in the model column. Recompute the fit and validation residuals using the original normalization, masks, and split behind Table 3.2. Proposed author note pending that check: “The prose and Table 3.2 report different RMSE values for the 10 mm normalized fit; the original fit output is required to identify which value should be corrected.” Keep all three printed RMSE values visible in this errata record.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q3 (reconciling prose RMSE 0.004537/10.6 % with Table 3.2 using data). Codex's proposal passes: it keeps protected Chapter 3 unchanged and logs the erratum pending the original fit output rather than silently substituting 0.005118. No manuscript change is warranted under Ben's ruling.

**Ben's ruling (December 3), after the re-run.** In the prose of Chapter 3 (line 316), say 10.3 % for the maximum absolute residual; the prose now says 10.6 %. The re-run of `Testing_Data/bpaFits.m` reproduces the Model column of Table 3.2 for 10 mm (adjusted R-squared 0.9998, RMSE 0.005118, 10.3 %), so the prose will match that column. The RMSE printed in the prose sentence (0.004537) was not part of the ruling and stays as printed. Not yet applied to the chapter.


ZCode placed this item under **“Protected Chapter 3 (no edits proposed; for Ben’s erratum list)”**. It did not propose an applied manuscript change or provide replacement text. The complete discrepancy and numbers are preserved in its original entry above.

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

This published-chapter discrepancy remains an erratum proposal. Identify the exact quantity and evaluation population before choosing prose or table values; do not average or silently replace them.

---



## 5. Original review item 40

**Problem description — ZCode’s full original entry**

> §3.3.1 asymptotes 470/1460 N vs Eq. limits 476.7/1449.1 N — within-10 %-of-Festo conclusions unaffected either way. [ME reader + mine]

**(a) Original text**

`chapters/20-muscles.tex:332`

```latex
\subsection{Effects of Resting Length}\label{sec:disc_effects}
We have developed new $F_{620}$ equations for \qtylist{10;20}{\mm} diameter Festo BPAs that capture the change in maximum force produced by the actuators at  \qty{620}{\kPa} as a function of their resting length. When examining Equation~(\ref{eq:Fmax10}) and measured data in Figure~\ref{fig:Fmax_fit}\textbf{(a)}, it can be seen that as $l_0$ goes to infinity, $F_{620_{10}}$ goes to \qty{470}{\N}. When the Festo tool \citep{lang_robert_musclesim_2005} was queried at $l_0=\qty{1}{m}$ as an approximation of infinity, it predicts the $\diameter$\qty{10}{\mm} BPA can produce $F=\qty{490}{\N}$ at $P_{620}$. This is within the 10\% variability that Festo states may occur in manufacturing tolerances. Similarly, the Festo data predict a $\diameter$\qty{20}{\mm} BPA will produce $F=\qty{1570}{\N}$. Our results for Equation~(\ref{eq:Fmax20}) show that  $F_{620_{20}}$ goes to \qty{1460}{\N} as $l_0$ approaches infinity. Although the difference is much larger, it is also within the \mbox{10\% manufacturing tolerance. }
```

**(b) Codex proposed changes**

Proposed note outside the reproduced article: “Using the rounded coefficients printed in Equations (3.7) and (3.8), the asymptotic forces are 303.5π/2 = 476.7 N and 922.4π/2 = 1448.9 N, respectively. These replace the prose approximations of 470 N and 1460 N when those printed coefficients are used; the stated within-10% comparison is unchanged.” Explicit disagreement: ZCode’s suggested 1449.1 N is not the result of 922.4π/2, which is 1448.9025318 N. Its original finding is preserved verbatim above. Do not edit the reproduced paragraph without Ben/coauthor approval.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q3 (checking printed equation limits against arithmetic). Codex's proposal passes: it verifies 303.5*pi/2 = 476.7 N and 922.4*pi/2 = 1448.9 N (correcting ZCode's 1449.1 N), preserves the within-10 % conclusion, and leaves protected Chapter 3 unchanged. No manuscript change is warranted under Ben's ruling.

**Ben's ruling (December 3), after the re-run.** No change. The prose keeps 470 N and 1460 N. For the record, the re-run of `Code/Matlab/Functions/maxBPAforce.m` and `Fmax20.m` and of the printed equations gives limits of 476.7 N and 1448.9 N, and the within-10 % comparison with the Festo tool holds. Closed with no edit.


ZCode placed this item under **“Protected Chapter 3 (no edits proposed; for Ben’s erratum list)”**. It did not propose an applied manuscript change or provide replacement text. The complete discrepancy and numbers are preserved in its original entry above.

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

This published-chapter discrepancy remains an erratum proposal. Codex’s recomputation gives 1448.9 N, while ZCode’s original entry says 1449.1 N. Preserve that disagreement explicitly and use the equation’s actual limit if an erratum is authorized.

---



## 6. Original review item 41

**Problem description — ZCode’s full original entry**

> §3.3.2 l0 = 54 mm, 300 kPa example: Eq. chain evaluates to ≈106 N (~3 % error), not the stated 112 N (8 %) — the stated error is conservative; 54 mm is also below the tested 112–518 mm range without an extrapolation note. [ME reader]

**(a) Original text**

`chapters/20-muscles.tex:349`

```latex
For example, given $l_0=\qty{54}{\mm}$ and $P=\qty{300}{\kPa}$, the measured force was \mbox{$F_{actual} = \qty{103}{\N}$.} Force prediction using only the Festo tool predicts the force to be \mbox{$F_{predict} = \qty{270}{\N}$.} This is $161\%$ greater than the measured force. Using Equations~(\ref{eq:Fmax10}) and~(\ref{eq:Fstar}) with Equation~(\ref{eq:force}) gives $F_{predict} = F^*(0, 0.48) \cdot F_{620}(0.054) = 0.49 \cdot \qty{230}{\N} = \qty{112}{\N}$. This is an error of $8\%$, which is much more accurate than using the Festo tool only.
```

**(b) Codex proposed changes**

Proposed note outside the reproduced article: “At l0=54 mm, zero contraction, and P=300 kPa, the printed equations give F620=219.8575 N and F*=300/620, hence F=106.3826 N. Relative to the stated 103 N measurement, the error is 3.28%, rather than the prose values of 112 N and 8%. The 54 mm resting length is below the 112–518 mm range reported for the 10 mm characterization experiments.” Confirm the separate 54 mm measurement record before calling that example an independent validation.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2, Q3 (why the 54 mm example matters if it extrapolates below the 112-518 mm tested range, and what the printed equations actually give). Codex's proposal passes: it computes 106.38 N (3.28 % error vs 103 N), flags the extrapolation below 112 mm, and leaves protected Chapter 3 unchanged. No manuscript change is warranted under Ben's ruling.

**Ben's ruling (December 3), after the re-run.** In the prose of Chapter 3 (line 349), change the worked example to a predicted force of 106.3 N and an error of 3.3 %; the prose now says 112 N and 8 %. The re-run of the printed equations and of `bpaForce10(0.054, 0, 300)` gives 106.3 N, a 3.3 % error against the stated 103 N. Not yet applied to the chapter.


ZCode placed this item under **“Protected Chapter 3 (no edits proposed; for Ben’s erratum list)”**. It did not propose an applied manuscript change or provide replacement text. The complete discrepancy and numbers are preserved in its original entry above.

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

This published example requires an erratum decision: distinguish numerical correction from extrapolation below the tested resting lengths. It does not establish performance at 54 mm. Preserve the paper pending authorization.

---



## 7. Original review item 32

**Problem description — ZCode’s full original entry**

> Duplicated equipment paragraph §4.1.2 vs §3.1.2; C.1 double intro. [ME reader F16]

**(a) Original text**

`chapters/30-torque.tex:69`

```latex
Force data was collected using one of two different sensors. The first is a MODERN STEP $\qty{300}{\kilo\gram}$ digital crane scale. The second force sensor is a CALT DYLY-103 $\qty{100}{\kilo\gram}$ S shaped load cell. The load cell is used in conjunction with a HX711 Load Cell Amplifier. Pressure is measured with a Freescale MPX5700 GP $\qty{5}{\volt}$ pressure sensor. Building air supply pressure is controlled with two pressure regulators in series. The first is a Parker model 20R113GC \qtyrange{0}{120}{\pressurepsi} pressure regulator. The second is a Husky \qty[parse-numbers=false]{3/8}{\inch} High Performance Air Regulator HDA72200. A Festo VTUG-10-MRCR-S1T-26V20-T516LA-UL-T532S-8K valve manifold was used to supply air to the actuator. Pressure and load cell amplifier data are sent to MATLAB via an Arduino Uno style Sparkfun BlackBoard C microcontroller.
```

`chapters/94-AppendixC.tex:15`

```latex
Table~\ref{tab:app_flxpin_tests} lists the five pinned-knee flexor tests, each with a two-point route. In test~1 the femur-frame origin was $\mathbf{p}_{1}=[-75.0,\,100.0,\,32.8]\,\unit{\mm}$ and the tibia-frame insertion was $\mathbf{p}_{2}=[-50.1,\,-45.0,\,32.3]\,\unit{\mm}$ (\nolinkurl{FlxPinBPASet.mat}, kf(1), frame~1).
```

**(b) Codex proposed changes**

Retain the complete Chapter 4 apparatus paragraph because it identifies the knee-test sensors and loading fixture. Do not delete it merely because Chapter 3 names some shared instruments. In C.1, combine the two introductions to Table C1: retain the paragraph giving the full constants, encoder correction, and trial-role bookkeeping; remove only the earlier sentence “Table~\ref{tab:app_flxpin_tests} lists the five pinned-knee flexor tests, each with a two-point route.” Retain the origin/insertion coordinates in the next sentence. No equipment specifications or geometry numbers are deleted.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q1, Q2 (if Chapter 4 repeats Chapter 3's equipment list unchanged, why call it out again instead of naming only what is specific to the knee rig?). Codex's proposal fails Q1/Q2 for section 4.1.2 by keeping the duplicated sensor, regulator, and valve paragraph verbatim. Repair: in `30-torque.tex:69`, cross-reference Section 3.1.2 for the shared pressure, load-cell, regulator, and valve hardware and list only equipment specific to the knee-test fixture; in `94-AppendixC.tex:15`, remove the duplicate Table C1 intro sentence as Codex proposes.


ZCode did not supply an exact replacement sentence for this numbered item. Its complete proposed action or flag, without abbreviation, is:

> Duplicated equipment paragraph §4.1.2 vs §3.1.2; C.1 double intro. [ME reader F16]

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

Repeated equipment details and repeated introductions lengthen the methods without adding a decision or result. Retain details once and cross-reference them. Any deletion must preserve the published chapter and receive author approval.

---



## 8. Original review item 28

**Problem description — ZCode’s full original entry**

> Dangling l620 in the hybrid-method paragraph (printed 76; `30-torque.tex:89`). [ME reader F11]

**(a) Original text**

`chapters/30-torque.tex:89`

```latex
where $r$ is the scalar moment arm of Eq.~\eqref{eq:momentarm_def}, here measured directly with a tape measure as the perpendicular distance from the knee axis to the actuator's line of action, and $l_{620}$ is the BPA length at \qty{620}{\kPa}. The scalar force magnitude $F$ is calculated by measuring the BPA's $P$, $l_{0}$, $l_{620}$ and $l_\text{m}$ values and using the model fit equations determined in the previous chapter. The hybrid method therefore replaces the model-predicted moment arm $r_{\mathbf{k}}$ of Eq.~\eqref{eq:project_ma} and the model-predicted muscle length with their measured counterparts, leaving the force model as the only predicted quantity. The flexor and extensor signs are then assigned using the adopted knee convention.
```

**(b) Codex proposed changes**

Retain the existing definition and use of l620 quoted below. It explicitly identifies the measured BPA length at 620 kPa and includes it among the hybrid-method inputs. The full ZCode finding supplies no specific missing operation involving this defined quantity; deleting it would remove a measured input.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2 (why is `l_620` listed as a measured input in the hybrid method, and how does it enter the calculation?). Codex's proposal fails Q2 by retaining `30-torque.tex:89` unchanged: `l_620` is defined as length at 620 kPa but never appears in the hybrid torque equation, leaving the reader unable to see why it is measured. Repair: state explicitly how `l_620` enters the Chapter 3 force model (for example, to compute normalized contraction), or delete `l_620` from both sentences if the force equations use only `P`, `l_0`, and `l_m`.


ZCode did not supply an exact replacement sentence for this numbered item. Its complete proposed action or flag, without abbreviation, is:

> Dangling l620 in the hybrid-method paragraph (printed 76; `30-torque.tex:89`). [ME reader F11]

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

The undefined symbol prevents the reader from reconstructing the hybrid calculation. Define its physical meaning and units locally using the actual equation, or replace it with the already-defined equivalent. Avoid a detached glossary-only repair.

---



## 9. Original review item 24

**Problem description — ZCode’s full original entry**

> Self-referencing "Section 4.1.4" (printed 77; `30-torque.tex:95/:253`). [mine + ME reader F10]

**(a) Original text**

`chapters/30-torque.tex:95`

```latex
The design factors represent the combined effects of the attachment brackets, fixtures, artificial tendons, and test-stand loading path. They are identified from measured torque because the torque prediction requires their aggregate effect on actuator length, rather than a separate structural model of every component. The design factor $\chi_0$ represents the length offset at zero load, $\chi_1$ and $\chi_2$ describe effective stiffness in the local bracket frame, and $\chi_3$ scales the wrapping-length loss. The compliance calculation couples force and displacement: force deflects the attachments, and the resulting change in muscle length changes force. The multiobjective procedure of Section~\ref{sec:identification} evaluates candidate terms on fitting and validation tests.
```

**(b) Codex proposed changes**

At the methods introduction use the current “The multiobjective identification procedure below evaluates candidate terms on training and validation trials.” At the second same-parent reference in the methods before the identification procedure, replace “Section~\ref{sec:identification}” with “the identification procedure below.” Retain the numbered reference in the Discussion, where it is not a self-reference.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: none (self-referencing cross-reference error). Codex's proposal passes: it replaces both same-section self-references (`30-torque.tex:95` and `:253`) with 'below' while keeping the Discussion reference and using Ben's 'training and validation trials' wording.


ZCode did not supply an exact replacement sentence for this numbered item. Its complete proposed action or flag, without abbreviation, is:

> Self-referencing "Section 4.1.4" (printed 77; `30-torque.tex:95/:253`). [mine + ME reader F10]

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

A self-reference sends the reader nowhere. Point to the subsection that actually contains the characterization method; no verification narrative belongs in the prose.

---



## 10. Original review item 2

**Problem description — ZCode’s full original entry**

> **Tables 4.5 and 4.6 share the column label "Improved BPA" with different values for the same tests** (printed 102 vs 104; `30-torque.tex:496-513` vs `:527-551`; e.g., 48.5 cm RMSE 4.871 vs 7.617). The text never reconciles why Figure 4.7's "unoptimized" prediction is much closer to measurement than the Table 4.6 baseline the headline 81 % reduction is measured against. Repair: one sentence stating what differs (evaluator kinematics version or inputs), or rename Table 4.5's column. [ME reader F2]

**(a) Original text**

`chapters/30-torque.tex:495`

```latex
\begin{table}[H]
\caption{Lengths $l_0$ (resting BPA) and $l_{\mathrm{ten}}$ (artificial tendon) are both in cm. Pre-optimization pinned-knee flexor torque-prediction goodness of fit per test, comparing the three pre-optimization torque predictions of Figure~\ref{fig:FlxPin_preopt}: the Hunt-equation rigid-body prediction, the unoptimized prediction of the improved BPA characterization, and the back-calculated (hybrid) torque. RMSE and maximum absolute residual (Max.) are in $\mathrm{N\,m}$, and FVU denotes the fraction of variance unexplained.}
\label{tab:FlxPinPreGof}
\begingroup
\renewcommand{\arraystretch}{1}%
\fontsize{10pt}{12pt}\selectfont
\begin{tabular}{@{}cc ccccccccc@{}}
\toprule
& & \multicolumn{3}{c}{\textbf{Hunt equation}} & \multicolumn{3}{c}{\textbf{Improved BPA}} & \multicolumn{3}{c}{\textbf{Back-calculated (hybrid)}} \\
\cmidrule(lr){3-5} \cmidrule(lr){6-8} \cmidrule(l){9-11}
$\boldsymbol{l_{0}}$ (\unit{\cm}) & $\boldsymbol{l_{\text{ten}}}$ (\unit{\cm}) & \textbf{RMSE} & \textbf{FVU} & \textbf{Max.} & \textbf{RMSE} & \textbf{FVU} & \textbf{Max.} & \textbf{RMSE} & \textbf{FVU} & \textbf{Max.} \\
\midrule
48.5 & -- & 5.779 & 1.1761 & 9.798 & 4.871 & 0.8354 & 9.865 & 1.635 & 0.0991 & 3.842 \\
41.0 & -- & 6.633 & 3.2313 & 11.409 & 6.074 & 2.7090 & 9.262 & 2.187 & 0.1184 & 4.243 \\
45.7 & -- & 5.315 & 0.9408 & 9.991 & 4.465 & 0.6640 & 9.536 & 1.246 & 0.0409 & 2.275 \\
40.6 & 3.5 & 3.945 & 0.6750 & 7.527 & 3.226 & 0.4512 & 7.376 & 2.085 & 0.0755 & 3.073 \\
\bottomrule
\end{tabular}
\endgroup
\end{table}
```

`chapters/30-torque.tex:527`

```latex
\begin{table}[H]
\caption{Lengths $l_0$ (resting BPA) and $l_{\mathrm{ten}}$ (artificial tendon) are both in cm. Pinned-knee flexor goodness of fit with and without the identified design factors. RMSE and maximum absolute residual (Max.) are in $\mathrm{N\,m}$; FVU is dimensionless.}
\label{tab:FlxPinGof}
\begingroup
\renewcommand{\arraystretch}{1.4}%
\fontsize{10pt}{12pt}\selectfont
\begin{tabular}{@{}cc cccccc@{}}
\toprule
& & \multicolumn{3}{c}{\textbf{Improved BPA}} & \multicolumn{3}{c}{\textbf{Optimized model}} \\
\cmidrule(lr){3-5} \cmidrule(l){6-8}
$\boldsymbol{l_{0}}$ (\unit{\cm}) & $\boldsymbol{l_{\text{ten}}}$ (\unit{\cm}) & \textbf{RMSE} & \textbf{FVU} & \textbf{Max.} & \textbf{RMSE} & \textbf{FVU} & \textbf{Max.} \\
\midrule
\multicolumn{8}{@{}l}{\textbf{Training}} \\
48.5 & -- & 7.617 & 2.1278 & 25.531 & 2.165 & 0.1718 & 5.467 \\
41.0 & -- & 9.694 & 2.1149 & 21.076 & 1.084 & 0.0277 & 1.766 \\
\multicolumn{2}{@{}l}{\hspace*{1em}Mean} & 8.656 & 2.1213 & 23.303 & 1.624 & 0.0998 & 3.617 \\
\midrule
\multicolumn{8}{@{}l}{\textbf{Validation}} \\
45.7 & -- & 8.803 & 1.9380 & 26.264 & 1.368 & 0.0468 & 3.614 \\
40.6 & 3.5 & 6.373 & 0.5935 & 16.859 & 1.611 & 0.0427 & 5.891 \\
\multicolumn{2}{@{}l}{\hspace*{1em}Mean} & 7.588 & 1.2657 & 21.562 & 1.490 & 0.0447 & 4.752 \\
\bottomrule
\end{tabular}
\endgroup
\end{table}
```

**(b) Codex proposed changes**

Retain RMSE 4.871 and 7.617 and the original 81%/80% reductions. The exact missing evidence is the generating evaluation and sample mask for Table 4.5’s 4.871 cell versus Table 4.6’s 7.617 cell. Check gen_FlexorCampaign.m’s common-finite/Hunt mask against the all-sample baseline, without assuming that explains the original numbers. Do not add an unverified claim that the kinematics differed.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2, Q3 (why Tables 4.5 and 4.6 report different RMSEs—4.871 vs 7.617 N m—under the same 'Improved BPA' label, and whether data support the 81 %/80 % reductions). Codex's (b) proposal fails Q2/Q3 because it omits a concrete column-label or caption fix, though the note below says the common-range explanation was applied. Evidence (`D:/temp/zcode_dissertation_review/session_20261122/matlab_replay/SUMMARY.md:13-14`) confirms Table 4.6's 81.24 % training and 80.37 % validation RMSE reductions. Repair: rename Table 4.5's column to 'Improved BPA (common range)' or state in its caption that Table 4.5 evaluates only the Hunt-model common range whereas Table 4.6 evaluates the full range.


ZCode’s exact proposed repair:

> one sentence stating what differs (evaluator kinematics version or inputs), or rename Table 4.5's column. [ME reader F2]

**Remaining numerical decision**

The common-range explanation is resolved. The remaining decision is whether to correct the legacy pressure grid and which Hunt force-model basis to preserve. Correcting the grid alone changes RMSE by at most 0.022 N·m. Preserve the measured arrays, training/validation assignments, and identification reductions. Regenerate the Hunt figure and table together only after approval. Full numerical alternatives and provenance are in `HUNT_INTERPOLATION_AUDIT.md`.

**(d) Approval state**

Partly resolved: domain explanation applied. Numerical comparator replacement awaits author approval.

---



## 11. Original review item 33

**Problem description — ZCode’s full original entry**

> 21 mm text vs 11.0 mm effective (Table C5) biomimetic flexor tendon — mapping unstated. [ME reader F17]

**(a) Original text**

`chapters/30-torque.tex:616`

```latex
The shared design factors improved the torque predictions for both biomimetic-knee flexors (Table~\ref{tab:BioTorqueGof}). Even so, the single $\diameter$\qty{20}{\mm} BPA fell short of the human flexion target in deep knee flexion. Panels \textbf{(C)} and \textbf{(D)} of Figure~\ref{fig:bktFrame} show the bracket frames for the $\diameter$\qty{10}{\mm} and $\diameter$\qty{20}{\mm} actuators, respectively. In Figure~\ref{fig:FlxGrp}\textbf{(A)}, the $\diameter$\qty{10}{\mm} actuator had a resting length of \qty{41.5}{\cm} and a \qty{21}{\mm} artificial tendon made from $\diameter$\qty{1.5}{\mm} Shimano bicycle brake cable wrapped four times. The test pressure was \qty{604}{\kPa}. The $\diameter$\qty{20}{\mm} actuator in Figure~\ref{fig:FlxGrp}\textbf{(B)} had the same resting length and a \qty{14}{\mm} tendon made from the same cable. Three wraps provided six cable segments to share the load. The test pressure for this configuration was \qty{620}{\kPa}.
```

`chapters/94-AppendixC.tex:105`

```latex
\begin{table}[htbp]
\centering\small
\caption{Biomimetic-knee flexor inputs loaded by \texttt{minimizeFlx}. Tendon length is the effective value stored in the saved actuator model.}
\label{tab:app_flxbio_tests}
\begin{tabular}{lrrrrr}
\toprule
Model & Diameter (\unit{\meter}) & $l_0$ (\unit{\meter}) & Tendon (\unit{\meter}) & $P$ (\unit{\kPa}) & $F_m$ (\unit{\newton}) \\
\midrule
\qty{10}{\mm} & 0.010 & 0.4150 & 0.0110 & 603.5 & 437.8 \\
\qty{20}{\mm}, full pressure & 0.020 & 0.4150 & 0.0140 & 620.0 & 1302.9 \\
\qty{20}{\mm}, reduced pressure & 0.020 & 0.4150 & 0.0140 & 325.0 & 1302.9 \\
\bottomrule
\end{tabular}
\end{table}
```

**(b) Codex proposed changes**

Keep the physical 21 mm tendon and Table C5’s 0.0110 m effective model input separately labeled. Proposed table note: “Effective tendon-length input used for prediction (m); 0.0110 m corresponds to 11.0 mm. This is not a direct transcription of the physical cable length.” Preserve the meter units on the unchanged table cells. Confirm the original caliper/assembly record and evaluator convention before adding an offset explanation or changing either value.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q1, Q2 (why does the model use 11.0 mm when the hardware tendon is 21 mm, and was that adjusted after testing?). Codex's proposal fails Q1/Q2: its Table C5 note says 0.0110 m is 'not a direct transcription of the physical cable length' without explaining why the 10 mm difference exists or whether it reflects an assembly offset or post-test adjustment. Repair: state the physical reason for the 10 mm mapping between the 21 mm cable (`30-torque.tex:616`) and the 0.0110 m effective model input (`94-AppendixC.tex:105`), or explicitly note if it was adjusted during setup.


ZCode did not supply an exact replacement sentence for this numbered item. Its complete proposed action or flag, without abbreviation, is:

> 21 mm text vs 11.0 mm effective (Table C5) biomimetic flexor tendon — mapping unstated. [ME reader F17]

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

Hardware tendon length and an effective model input need an explicit mapping if they differ. The table’s 0.0110 m equals 11 mm. Explain the recorded model convention; do not silently substitute a measured hardware length or relabel meters as millimeters.

---



## 12. Original review item 1

**Problem description — ZCode’s full original entry**

> **§4.2.4 shortfall intervals mutually inconsistent as stated** (printed 109; `30-torque.tex:618`): "did not exceed… maximum human isometric flexion torque between 60° and 100°… within a ±20 % band about the human mean it still fell short… between 78° and 103°." If max ≥ mean pointwise from one reference, the band interval must lie inside [60°, 100°]; 103° > 100° is impossible unless the two references differ, which is unstated. Repair: recheck against the Figure 4.11(B) data; fix the bound or name the two references. [ME reader F1]

**(a) Original text**

`chapters/30-torque.tex:618`

```latex
The torque of the single $\diameter$\qty{20}{\mm} flexor actuator shown in Figure~\ref{fig:FlxGrp}\textbf{(B)} did not exceed the magnitude of the maximum human isometric flexion torque between \ang{60} and \ang{100} of knee flexion, and within a $\pm 20\%$ band about the human mean it still fell short of human-level torque between \ang{78} and \ang{103} of flexion. Because operating at \qty{620}{\kPa} across the full desired range of motion would load the printed femur beyond its ultimate strength, single points were also recorded at the reduced pressures \qtylist{560;421;325;281}{\kPa}, which show that the desired range of motion is achievable at reduced pressure. This shortfall in flexion torque defines the target that the attachment-route redesign of Section~\ref{sec:mesh_opt} addresses.
```

**(b) Codex proposed changes**

Retain the two existing angle intervals until their comparison definitions are recovered. Specifically, compare the single-20-mm flexor data in Figure 4.11(B) against its saved “Human model (max)” series, identify the curve meant by “human mean,” construct the stated ±20% band, and calculate both crossings on the same angle grid. No replacement endpoint is verified. Do not substitute 100° for 103° merely to make the intervals nest.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q3 (show with data that the stated shortfall intervals match Figure 4.11(B)). Codex's current proposal passes: it keeps the first 60 to 100 degree interval per Ben's ruling and removes only the unsupported +/-20 % band and 78 to 103 degree clause unless Ben supplies a separate source. Evidence (`D:/temp/zcode_dissertation_review/session_20261122/matlab_replay/SUMMARY.md:65-79`) confirms from Figure 4.11(B) vector paths that predicted torque never falls below 80 % of the plotted short-head biceps femoris reference (minimum ratio ~0.83 near 90 degrees).


ZCode’s exact proposed repair:

> recheck against the Figure 4.11(B) data; fix the bound or name the two references. [ME reader F1]

**(d) Approval state**

First interval: no change, by author ruling. Second 20%-band/78–103 degree clause: reopened for author decision in light of the new forwarded evidence.


**Recovered ZCode source and current decision**

Read from matlab_replay/SUMMARY.md, not rerun here: the plotted short-head reference has a minimum ratio near 0.83 and no below-80% interval. ZCode proposes “fell below the magnitude of the human reference between about 61° and 107° of knee flexion, by at most 17 % near 90°”. Its table gives 61–108°, and it states roughly one-degree figure-path precision. This conflicts with changing Ben’s preserved first interval; the no-change ruling still controls. Only the separate second clause remains open.

---


**New evidence and scope of the author ruling**

Ben retained the first 60–100 degree interval as rounded; this ruling stands. It did not resolve the separate ±20% band or 78–103 degree claim. ZCode now reports from the figure paths: the predicted curve is below its reference at about 61–108 degrees, never falls below 80% of the reference, and reaches a minimum ratio near 0.83. These results are now read from the recovered MATLAB summary; no new local replay was performed.

**Current Codex proposal**

Retain the first interval exactly as ruled. Pending Ben’s decision, remove only the clause beginning “and within a $\pm 20\%$ band” through the 78–103 degree interval, unless the original band analysis is supplied. Do not silently replace the first interval with 61–107 degrees or rerun this analysis.

**Current approval state:** reopened for the second clause only; first interval remains no change.

## 13. Original review item 19

**Problem description — ZCode’s full original entry**

> **"Maximum usable contraction of 0.255" has no in-document source** (printed 113; `30-torque.tex:677`; Fig. 3.3(b) covers 10 mm only). [ME reader F12]

**(a) Original text**

`chapters/30-torque.tex:677`

```latex
The redesigned routes combine the existing biomimetic robot geometry with human-muscle torque references. The surrogate-plus-pattern-search procedure of Section~\ref{sec:constrained_redesign} uses the design factors in Table~\ref{tab:AdoptedXi}, two \qty{20}{\mm} BPAs per route, a \qty{620}{\kPa} pressure ceiling, and a maximum usable contraction of 0.255. Both direct routes meet the required torque envelope (Table~\ref{tab:redesigned_route_capacity}).
```

**(b) Codex proposed changes**

Replace “a maximum usable contraction of 0.255” with “an assumed maximum usable contraction fraction of 0.255 in the design search.” This identifies a design input rather than an experimentally established limit. Retain the separate final flexor prediction setting of 0.235; do not cite the 10 mm-only Figure 3.3(b) as a 20 mm measurement.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2, Q3 (why 0.255 is the contraction limit and what supports it instead of the 10 mm-only Figure 3.3(b)). Codex's proposal passes: replacing 'a maximum usable contraction of 0.255' with 'an assumed maximum usable contraction fraction of 0.255 in the design search' (`30-torque.tex:677`) identifies it as an adopted design input, avoids mis-citing Figure 3.3(b), and keeps the 0.235 final-prediction setting distinct.


ZCode did not supply an exact replacement sentence for this numbered item. Its complete proposed action or flag, without abbreviation, is:

> **"Maximum usable contraction of 0.255" has no in-document source** (printed 113; `30-torque.tex:677`; Fig. 3.3(b) covers 10 mm only). [ME reader F12]

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

The contraction limit determines when the redesigned route ceases to produce usable force. Cite its 20 mm characterization source or identify it as the adopted design limit. Do not cite the 10 mm plot as evidence for a 20 mm limit.

---



## 14. Original review item 45

**Problem description — incoming review**

ZCode’s route replay reports that 269–507 kPa reaches the plain human target. The 1.05× human required envelope instead needs 275–518 kPa.

**(a) Original text**

Current working source: `Final/chapters/30-torque.tex:724`

```latex
\begin{table}[htbp]
\centering
\caption{Predicted cam-extensor capacity and routing geometry for the biomimetic robot model. The torque summaries are defined in Equation~\eqref{eq:cam_summary_definitions}.}
\label{tab:cam_route_summary}
\begin{tabular}{@{}lr@{}}
\toprule
\textbf{Quantity} & \textbf{Value}\\
\midrule
Minimum surplus / peak human torque, $s_{\mathrm{req}}$ & $+30.83\,\%$\\
Minimum pointwise margin above human, $m_h$ & $+39.77\,\%$\\
Pressure to meet required envelope & \qtyrange{269}{507}{\kPa}\\
Pressure floor used in model & \qty{150}{\kPa}\\
Tibial bend radius & \qty{96.9}{\mm}\\
Femoral-condyle clearance at \ang{10} & \qty{43.1}{\mm}\\
Moment-arm range & \qtyrange{59.4}{102.8}{\mm}\\
Mean moment arm & \qty{72.4}{\mm}\\
\bottomrule
\end{tabular}
\end{table}
```

**(b) Codex proposed changes**

Preferred minimal repair, with the recovered summary now read: replace only the row label with “Pressure to meet human-reference torque” and retain 269–507 kPa. If the row is intended to report the required envelope, retain its label and replace the range with 275–518 kPa. Do not mix the old numbers with the required-envelope label.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q3 (show with data that Table 4.11's row label and pressure range match). Codex's proposal passes: grounded in `D:/temp/zcode_dissertation_review/session_20261122/matlab_replay/SUMMARY.md:54,61` (268.54-507.24 kPa reaches the plain human target; 275-518 kPa reaches the 1.05x required envelope), it gives Ben the exact minimal choice—relabel the row 'Pressure to meet human-reference torque' and keep 269-507 kPa, or keep the required-envelope label and update the range to 275-518 kPa.


Forwarded ZCode result: “those numbers are the pressure that reaches the plain human target. The required envelope (1.05 times human) takes 275 to 518 kPa.”

**(d) Approval state**

Pending author choice. The full matlab_replay/SUMMARY.md has now been read. No pressure value or label changed.


**Recovered ZCode source and current decision**

Read from matlab_replay/SUMMARY.md: “the replayed 269 to 507 kPa is the pressure that reaches the plain human target. Reaching the required envelope (1.05 times human) takes 275 to 518 kPa.” The missing-summary condition is satisfied. Approval is still pending on relabeling the existing row versus changing its range; neither action was applied. The same replay explicitly did not evaluate the 96.9 mm bend radius.

---

## 15. Advisor review item 50 — Name the earlier simulation program

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 24 Nov, 10:29 am, 2026; Overleaf message 6b05d77e8c963b50dd7444f4:

> unclear

The opening identifies an earlier software limitation without naming the program. The advisor cannot identify which implementation was slow.

**(a) Original text**

**Highlighted text:** `With the software we initially used`

**Comment scope:** Phrase-level software identity; the surrounding opening paragraph supplies the purpose.

**Section context:** Chapter 6 opening.

Exact live passage, also present in the current local source. Working printed page(s): 134. Source: `chapters/60-sns.tex:4`.

```latex
The robot's joint geometry and artificial muscle routes determine how a neural controller moves its body and what sensory feedback it receives. Testing that interaction requires models of the robot's mechanics and a human musculoskeletal model for comparison. With the software we initially used, slow simulations and manual tuning made a systematic search for controller settings impractical. I developed tools to construct circuits graphically, couple them to these mechanical models, and automate tuning. A researcher can change a sensory connection or an actuator attachment, repeat the trial under the same conditions, and measure the effect on muscle force and joint motion.
```

**(b) Codex proposed changes**

Replace "With the software we initially used" with "In the initial AnimatLab implementation". Keep the remainder of that sentence. This identifies the implementation discussed in the next section without adding another explanation of the pipeline.

Reader question this revision must answer: Which implementation required slow simulation and manual tuning?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: AD-T3, NOV20-12, INTRO-T14. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

Q2. Identifying AnimatLab tells the reader which implementation made systematic comparison impractical. The proposal supplies that missing identity.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2 — naming AnimatLab identifies which earlier software made systematic tuning impractical and why new tools were needed. The Codex proposal ("In the initial AnimatLab implementation") lets the advisor get that answer; no change beyond it is warranted.


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf.

Scoring: observed-message deduction -1 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 16. Advisor review item 51 — Identify the circuits as neural models

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 24 Nov, 10:29 am, 2026; Overleaf message 6b05d798fcef1eea59c57834:

> neural models?

The word "circuits" does not tell this reader whether the author means neural models, electronic circuits, or software diagrams.

**(a) Original text**

**Highlighted text:** `circuits`

**Comment scope:** Word-level meaning: circuits must be identified as neural circuits.

**Section context:** Chapter 6 opening.

Exact live passage, also present in the current local source. Working printed page(s): 134. Source: `chapters/60-sns.tex:4`.

```latex
The robot's joint geometry and artificial muscle routes determine how a neural controller moves its body and what sensory feedback it receives. Testing that interaction requires models of the robot's mechanics and a human musculoskeletal model for comparison. With the software we initially used, slow simulations and manual tuning made a systematic search for controller settings impractical. I developed tools to construct circuits graphically, couple them to these mechanical models, and automate tuning. A researcher can change a sensory connection or an actuator attachment, repeat the trial under the same conditions, and measure the effect on muscle force and joint motion.
```

**(b) Codex proposed changes**

Replace "tools to construct circuits graphically" with "tools to construct neural circuits graphically". Do not introduce a new controller family or change the claimed contribution.

Reader question this revision must answer: What kind of circuit do these tools construct?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: AD-T3, NOV20-12, INTRO-T14. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

Q2. The proposed neural-circuit qualifier identifies what the graphical tools construct. This is a definition repair, not a new test.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: none — terminology disambiguation, not a testing or justification claim. The Codex proposal ("tools to construct neural circuits graphically") directly answers the advisor's question; no change beyond it is warranted.


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf.

Scoring: observed-message deduction -1 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 17. Advisor review item 76 — Review the advisor’s tracked transition before the fall

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 1 Dec, 8:28 am, 2026; tracked edit fingerprint DEC01-T-1072c0955f551dc1:

> Tracked replacement: "T" → "However, t".

The advisor has added a contrast between suspended stepping-like motion and the fall after ground contact. The live tracked change is still pending; its replacement text is not present in the local source.

**(a) Original text**

**Highlighted text:** `T`

**Comment scope:** The tracked replacement adds a contrast before the fall; the full original paragraph is retained.

**Section context:** Chapter 6 > The Limits of Hand Tuning in AnimatLab (source line 6).

Original local wording before the pending live tracked change. Working printed page(s): 134. Source: `chapters/60-sns.tex:8`.

```latex
In the ME610 Neuromechanical Modeling course, Connor Morrow and I coupled the spinal circuit of \citet{deng_neuromechanical_2019} to the sagittal-plane biped of \citet{li_bipedal_2017} in AnimatLab, a graphical program that links neurons, muscles, and sensory feedback \citep{cofer_animatlab_2010}. We tuned neural currents, synaptic weights, and muscle parameters by hand. The legs made stepping-like movements with the feet off the ground. The model fell over when we lowered it onto its feet and released it (Figure~\ref{fig:animatlab_model_architecture}). Hunt and I reported this experiment at the NIH BRAIN Initiative Investigators Meeting \citep{bolenTorqueValuesArtificialKnee2021June15-17}.
```

**(b) Codex proposed changes**

Propose the same complete-sentence replacement: "However, the model fell over when we lowered it onto its feet and released it (Figure~\ref{fig:animatlab_model_architecture})." Replace only the sentence beginning "The model fell over"; preserve all surrounding attribution, observations, and citations. Coordinate with the pending relocation of the RG/PF description in item 52. Do not accept the live tracked change or copy it into the manuscript until Ben approves.

Reader question this revision must answer: How did behavior change when the supported model contacted the ground?

Evidence: Live tracked-change card dated 1 Dec, 8:28 am, author ajh26, original T and replacement However, t; exact source context captured. No platform change UUID is exposed by this card; the ledger uses a deterministic fingerprint of author, time, operation, and original context, not its movable character offset.

Earlier examples: OCT-C-6adb9e48e5979f005bd4c876, OCT-C-6adb9e886de7708b7b6c3530, OCT-T-371e671eb4ba34ac (pre-December-1 retrieval; no additional scoring events).

**Three-question check**

Q2. However makes the observed contrast explicit: suspended movements did not transfer to ground support. It does not establish which mechanism caused the fall.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: none — transition wording proposed directly by the advisor. The Codex proposal adopts the advisor's exact replacement ("However, the model fell over..."); no change beyond it is warranted.


No ZCode response to this December 1 item is available in the verified handoff. Pending.

**(d) Approval state**

Pending Ben’s approval. The advisor proposed this wording in Overleaf; that is not author acceptance. No live tracked change has been accepted or rejected.

Observed-event deduction: -1 (Codex rubric classification). Proposed wording remains unassessed.

---

## 18. Advisor review item 52 — Move the isolated RG/PF description beside its introduction

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 24 Nov, 10:31 am, 2026; Overleaf message 6b05d7f92a433d83988198a5:

> Non seq. this paragraph probably just raises questions.

The standalone description of the rhythm generator, pattern-formation layer, muscles, and passive toe arrives after the figure without explaining how it advances the failed-transfer experiment.

**(a) Original text**

**Highlighted text:** `A shared rhythm generator (RG) set the timing for both legs,`

**Comment scope:** Paragraph-level placement and relevance of the RG/PF description; the opening clause is its attachment point.

**Section context:** Chapter 6 > The Limits of Hand Tuning in AnimatLab (source line 6).

Exact live passage, also present in the current local source. Working printed page(s): 134. Source: `chapters/60-sns.tex:24`.

```latex
A shared rhythm generator (RG) set the timing for both legs, and the pattern-formation (PF) layer distributed that rhythm to motor neurons on each side. Opposing muscles acted at the hip, knee, and ankle, and the toe joint moved passively.
```

**(b) Codex proposed changes**

Move the existing two sentences beginning "A shared rhythm generator (RG)" into the first AnimatLab paragraph, immediately after the sentence naming the Li and Deng sources. Retain both sentences and their scientific content; then describe hand tuning, suspended motion, and the fall together. This is a relocation, not a new mechanistic claim.

Reader question this revision must answer: What was coupled in the original experiment, and what happened when it was released?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: OCT-C-6adb9e2ae78e0c132e6f0884, OCT-C-6adb9e42dd1a807d276c01ab, OCT-T-371e671eb4ba34ac. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

Q2. The circuit architecture is relevant only when it explains the original coupled model and the transfer failure. Relocation ties it to that model rather than adding an isolated description.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2 — explains why the RG/PF architecture detail is present by tying it to the coupled model that was hand-tuned and fell. Moving the two sentences immediately after the Li--Deng introduction lets the advisor see what was coupled; no change beyond the Codex proposal is warranted.


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf.

Scoring: observed-message deduction -2 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 19. Advisor review item 53 — Remove an untested causal list from the fall transition

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 24 Nov, 10:31 am, 2026; Overleaf message 6b05d80c2a433d83988198a9:

> huh?

The phrase "A late extensor command" introduces a possible cause of the fall without showing that timing was measured or that it caused this failure. The surrounding paragraph lists other possible causes in the same way.

**(a) Original text**

**Highlighted text:** `A late extensor command`

**Comment scope:** Meaning of the opening causal example, read with the whole fall-transition paragraph.

**Section context:** Chapter 6 > The Limits of Hand Tuning in AnimatLab (source line 6).

Exact live passage, also present in the current local source. Working printed page(s): 135. Source: `chapters/60-sns.tex:26`.

```latex
A late extensor command, insufficient muscle force, or a small moment arm could each contribute to the fall. Moving a muscle attachment can change both the moment arm and the muscle stretch sensed by the circuit. Distinguishing these effects requires changing one part of the model and recording neural commands, muscle force, joint motion, and sensory feedback on the same clock.
```

**(b) Codex proposed changes**

Replace the entire paragraph beginning "A late extensor command" with: "The fall did not identify whether neural recruitment or the mechanical model limited the movement. To distinguish them, I needed to vary neural connections and actuator geometry separately while recording the resulting forces and motion." This replaces speculation with the question motivating the next section. Use this single replacement for review items 53–55, rather than applying three overlapping edits.

Reader question this revision must answer: What did the failed experiment establish, and what remained unknown?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: NOV20-12, NOV20-16, NOV20-38. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

Q2. The cause of the fall was not established. The proposal replaces an untested cause list with the unresolved neural-versus-mechanical question that motivates the tools.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2 — removes an untested causal list and states what the fall left unresolved and what the next section does about it. The Codex two-sentence replacement lets the advisor get that answer; no change beyond it is warranted.


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf.

Scoring: observed-message deduction -2 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 20. Advisor review item 54 — Repair the awkward causal sentence without retaining the speculation

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 24 Nov, 10:32 am, 2026; Overleaf message 6b05d82216530b6df2d136a4:

> awkward

The advisor marks "could each contribute to the fall" as awkward. Merely changing the word order would leave the unsupported causal list in place.

**(a) Original text**

**Highlighted text:** `could each contribute to the fall`

**Comment scope:** Phrase-level wording in the causal sentence; its underlying unsupported causal list is handled by item 53.

**Section context:** Chapter 6 > The Limits of Hand Tuning in AnimatLab (source line 6).

Exact live passage, also present in the current local source. Working printed page(s): 135. Source: `chapters/60-sns.tex:26`.

```latex
A late extensor command, insufficient muscle force, or a small moment arm could each contribute to the fall. Moving a muscle attachment can change both the moment arm and the muscle stretch sensed by the circuit. Distinguishing these effects requires changing one part of the model and recording neural commands, muscle force, joint motion, and sensory feedback on the same clock.
```

**(b) Codex proposed changes**

Use the complete two-sentence replacement in review item 53. If the causal list is retained by author choice, the smaller wording repair is "Each could have contributed to the fall," but that still needs evidence or explicit hypothetical framing. Codex recommends the item 53 replacement.

Reader question this revision must answer: Does the transition identify a demonstrated cause or an unresolved research question?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: NOV20-12, NOV20-16, NOV20-38. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

No direct application; see the stated exception. This is directly a wording issue. Q2 applies to the surrounding causal explanation through item 53; grammar alone does not establish a cause of the fall.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: none — wording issue superseded by Entry 19's paragraph replacement (Q2 applies through Entry 19). Adopting the Entry 19 replacement removes the awkward clause; no separate change is warranted.


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf.

Scoring: observed-message deduction -1 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 21. Advisor review item 55 — Replace the unexplained common-clock phrase

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 24 Nov, 10:32 am, 2026; Overleaf message 6b05d83af6d52f777e6380f5:

> huh?

"On the same clock" can refer to solver synchronization, logging timestamps, or simultaneous physiological measurement. None is defined here.

**(a) Original text**

**Highlighted text:** `recording neural commands, muscle force, joint motion, and sensory feedback on the same clock`

**Comment scope:** Meaning of the selected synchronization phrase, within the proposed experimental comparison.

**Section context:** Chapter 6 > The Limits of Hand Tuning in AnimatLab (source line 6).

Exact live passage, also present in the current local source. Working printed page(s): 135. Source: `chapters/60-sns.tex:26`.

```latex
A late extensor command, insufficient muscle force, or a small moment arm could each contribute to the fall. Moving a muscle attachment can change both the moment arm and the muscle stretch sensed by the circuit. Distinguishing these effects requires changing one part of the model and recording neural commands, muscle force, joint motion, and sensory feedback on the same clock.
```

**(b) Codex proposed changes**

Use the item 53 replacement, which says "while recording the resulting forces and motion." Keep synchronization details with the actual interface methods where the time step and exchanged signals are defined. Do not add a new performance or synchronization claim to this transition.

Reader question this revision must answer: What measurements are needed to compare neural and mechanical changes?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: NOV20-12, NOV20-16, NOV20-38. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

Q2, Q3. The reader needs the compared quantities and recorded outputs. The proposal states forces and motion without adding an unsupported claim about synchronization accuracy.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2 — removes the undefined "on the same clock" phrase and states only the recorded outputs needed (forces and motion). Adopting the Entry 19 replacement answers the advisor's question; no separate change is warranted.


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf.

Scoring: observed-message deduction -1 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 22. Advisor review item 56 — Lead the coupled-model section with the models and their purpose

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 25 Nov, 1:51 pm, 2026; Overleaf message 6b075873b2151f514f92a677:

> You should start this off with saying what models were developed and why. It is difficult to wade through this text to figure this out. The Table gives a nice overview, but that comes after quite a number of paragraphs that don't have context. 

> In this chapter, I detail the development of  7 neuromechanical models, 5 of which are whole leg models and 2 that are single joint models. These models can be used to test how different assumptions and modeling choices can alter the behavior of systems with similar underlying neural control. These models are as follows:

The advisor says the section provides several paragraphs of technical detail before readers know which models were developed or why. The comment supplies a proposed seven-model overview and asks that it precede the details.

**(a) Original text**

**Highlighted text:** Entire quoted paragraph below (the exact selection).

**Comment scope:** Section-level organization: identify the model configurations and their purpose before the details.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28).

Exact live passage, also present in the current local source. Working printed page(s): 135. Source: `chapters/60-sns.tex:28`.

```latex
\section{Moving the Neural and Mechanical Models into MuJoCo}\label{sec:preliminary_sim_methods}\label{sec:sns_existing_tools}\label{sec:sns_gait_comparison_main}
```

**(b) Codex proposed changes**

After the renamed section heading in item 57, insert: "This chapter uses seven neuromechanical model configurations to examine how neural control, muscle equations, and robot geometry affect movement. Five use legged bodies, and two isolate a single joint (Table~\ref{tab:sns_model_configurations})." Move the existing overview table immediately after these sentences and before the software/interface paragraphs. Keep the AnimatLab failure in the preceding section. The seven are configurations in the table, not seven independently validated robot designs. Revise the table purposes as proposed in item 64. This coordinated reordering addresses items 56, 61, and 64 without three separate introductions.

Reader question this revision must answer: Which model configurations are used, and why does this chapter need more than one?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: OCT-C-6adba755e5979f005bd4caa0, OCT-T-d62f396937043d80, AD-T3. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

Q2. The model-first overview must explain what each configuration contributes before software and interface details. The proposed table relocation serves that purpose.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2 — tells the reader which seven model configurations were developed and why before software details. The Codex proposal's model-first opening and relocated Table `tab:sns_model_configurations` answer the advisor's request; no change beyond it is warranted.


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf.

Scoring: observed-message deduction -2 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 23. Advisor review item 57 — Correct the section heading about where the neural model runs

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 25 Nov, 1:17 pm, 2026; Overleaf message 6b0750798c963b50dd749c3e:

> There neural model is not in MuJoCo

The heading says both neural and mechanical models move into MuJoCo, whereas the immediately following paragraph places the neural equations in SNS-Toolbox. The advisor explicitly identifies that factual distinction.

**(a) Original text**

**Highlighted text:** `Neural`

**Comment scope:** The word Neural in the section heading: which simulator advances the neural model.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28).

Exact live passage, also present in the current local source. Working printed page(s): 135. Source: `chapters/60-sns.tex:28`.

```latex
\section{Moving the Neural and Mechanical Models into MuJoCo}\label{sec:preliminary_sim_methods}\label{sec:sns_existing_tools}\label{sec:sns_gait_comparison_main}
```

**(b) Codex proposed changes**

Replace only the heading text with "Coupling Neural Controllers to Mechanical Models". Preserve all three existing \label commands. Keep the paragraph explaining that SNS-Toolbox advances the neural model and MuJoCo advances the mechanics; do not describe the SNS equations as executing in MuJoCo.

Reader question this revision must answer: Which program calculates neural activity, and which calculates body motion?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: OCT-C-6adba755e5979f005bd4caa0, OCT-T-d62f396937043d80, AD-T3. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

No direct application; see the stated exception. This is a factual heading correction: SNS-Toolbox advances the neural model and MuJoCo advances mechanics. The three questions do not replace that factual check.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: none — factual heading correction (SNS-Toolbox advances the neural model, not MuJoCo). The Codex heading ("Coupling Neural Controllers to Mechanical Models") fixes the error while preserving all three labels; no change beyond it is warranted.


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf.

Scoring: observed-message deduction -3 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 24. Advisor review item 58 — State why MuJoCo and SNS-Toolbox were coupled

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 24 Nov, 10:33 am, 2026; Overleaf message 6b05d86ff6d52f777e638106:

> It would be good to start this sentence with a goal/reason. 'In order to...'

The paragraph begins with a software coupling action before telling readers what research comparison that action enables.

**(a) Original text**

**Highlighted text:** `I`

**Comment scope:** The purpose of the paragraph’s opening action, rather than the pronoun I itself.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28).

Exact live passage, also present in the current local source. Working printed page(s): 135. Source: `chapters/60-sns.tex:30`.

```latex
I coupled MuJoCo, a physics engine that calculates joint motion and contact forces \citep{todorov_mujoco_2012}, with SNS-Toolbox, a Python simulator for the neurons and synapses of a synthetic nervous system (SNS) \citep{nourse_sns_2023}. The controller sends motor commands to the mechanical model. The resulting muscle forces move the joints, and changes in muscle length, force, and foot contact return to the controller as sensory signals. A researcher can change a pathway and repeat the trial with the same body, neural drive, and mechanical restraints.
```

**(b) Codex proposed changes**

Replace "I coupled MuJoCo" with "To vary neural control and body mechanics separately, I coupled MuJoCo". Retain the definitions, citations, and signal exchange in the existing paragraph. Coordinate this with the overview relocation in item 56 so the purpose is not restated in another new paragraph.

Reader question this revision must answer: What experiment becomes possible by coupling the two simulators?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: OCT-T-4a300cd73cc51dfc, OCT-T-d62f396937043d80, OCT-C-6adba5bcdd1a807d276c0371. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

Q2. The proposed opening states why the simulators were coupled: to vary neural control and mechanics separately.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2 — states the goal for coupling MuJoCo and SNS-Toolbox at the start of the sentence. The Codex proposal ("To vary neural control and body mechanics separately, I coupled MuJoCo...") answers the advisor's request; no change beyond it is warranted.


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf.

Scoring: observed-message deduction -2 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 25. Advisor review item 59 — Name the SNS controller at the signal exchange

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 24 Nov, 10:33 am, 2026; Overleaf message 6b05d89216530b6df2d136cb:

> do you mean SNS?

The first signal-exchange sentence calls the neural model "The controller" directly after defining SNS-Toolbox, leaving the relationship between the simulator, the SNS, and the controller implicit.

**(a) Original text**

**Highlighted text:** `controller`

**Comment scope:** The selected controller term and its relationship to the SNS.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28).

Exact live passage, also present in the current local source. Working printed page(s): 135. Source: `chapters/60-sns.tex:30`.

```latex
I coupled MuJoCo, a physics engine that calculates joint motion and contact forces \citep{todorov_mujoco_2012}, with SNS-Toolbox, a Python simulator for the neurons and synapses of a synthetic nervous system (SNS) \citep{nourse_sns_2023}. The controller sends motor commands to the mechanical model. The resulting muscle forces move the joints, and changes in muscle length, force, and foot contact return to the controller as sensory signals. A researcher can change a pathway and repeat the trial with the same body, neural drive, and mechanical restraints.
```

**(b) Codex proposed changes**

Replace "The controller sends motor commands to the mechanical model" with "The SNS controller sends motor commands to the mechanical model". Retain the following description of force, motion, and sensory feedback.

Reader question this revision must answer: What sends commands, and what receives the returned sensory signals?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: OCT-T-4a300cd73cc51dfc, OCT-T-d62f396937043d80, OCT-C-6adba5bcdd1a807d276c0371. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

Q2. Naming the SNS controller clarifies what sends the motor commands in the described loop. No additional verification paragraph is needed.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: none — antecedent clarification. The Codex proposal ("The SNS controller") directly answers "do you mean SNS?"; no change beyond it is warranted.


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf.

Scoring: observed-message deduction -1 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 26. Advisor review item 60 — Remove unexplained emphasis from virtual harness

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 25 Nov, 1:18 pm, 2026; Overleaf message 6b0750b516530b6df2d18db0:

> why is this in italics?

The advisor asks why the term is italicized. The definition already explains the virtual harness without needing special emphasis.

**(a) Original text**

**Highlighted text:** `virtual harness`

**Comment scope:** Typography of the selected defined term.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28).

Exact live passage, also present in the current local source. Working printed page(s): 136. Source: `chapters/60-sns.tex:32`.

```latex
A \emph{virtual harness} applies simulated spring and damper forces to the pelvis. It can hold the feet off the ground or steady the body while the feet bear part of its weight. Measuring the forces at the pelvis and at each foot shows how the harness and legs share the load.
```

**(b) Codex proposed changes**

Replace "A \emph{virtual harness}" with "A virtual harness". Keep all three defining sentences and their load-sharing distinction.

Reader question this revision must answer: What forces does the virtual harness apply?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: NOV20-18, NOV20-20, OCT-C-6adb9e2ae78e0c132e6f0884. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

No direct application; see the stated exception. This is a typography question. The term is already defined; remove the unexplained emphasis if approved rather than invent a scientific rationale for italics.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: none — typography only. Removing `\emph{}` from "virtual harness" directly answers the advisor's question; no change beyond the Codex proposal is warranted.


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf.

Scoring: observed-message deduction -1 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 27. Advisor review item 61 — Separate the overview from W2L controller architecture

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 25 Nov, 1:19 pm, 2026; Overleaf message 6b0750defcef1eea59c5d0ca:

> Why are we jumping back and forth between the neural model and the physical model? What is this section ultimately supposed to be about?

The section alternates between software, pelvic support, W2L circuit architecture, the human model, and CAD geometry. The advisor cannot identify its organizing purpose.

**(a) Original text**

**Highlighted text:** `I`

**Comment scope:** Paragraph and section sequence; I is only an attachment point for the concern about switching between neural and mechanical models.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28).

Exact live passage, also present in the current local source. Working printed page(s): 136. Source: `chapters/60-sns.tex:34`.

```latex
I developed the Walker Two-Layer (W2L) controller from the Li--Deng walker to test how contact feedback contributes to alternation (Appendix~\ref{sec:app_w2l_perturbations}). Its central pattern generator (CPG) has one RG per leg. Connections between them set relative timing. Flexor and extensor PF populations distribute the rhythm to hip and knee motor neurons, and knee populations also contribute to ankle recruitment. Heel and toe contact signals return to the circuit.
```

**(b) Codex proposed changes**

Apply the model-first overview in item 56. Move the existing W2L paragraph, unchanged, to immediately before the W2L-specific contact-feedback results subsection. Keep the MuJoCo/SNS-Toolbox signal exchange together, then introduce the human reference, rerouted robot counterpart, and CAD-derived model in the same order as the table. Keep the harness definition immediately before the first experiment that uses it. Do not add duplicate W2L architecture summaries.

Reader question this revision must answer: Why does this paragraph follow the preceding one, and which model is being introduced?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: OCT-C-6adb9e2ae78e0c132e6f0884, OCT-C-6adb9e42dd1a807d276c01ab, OCT-T-371e671eb4ba34ac. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

Q2. The organization must let the reader identify each model and its purpose. Keep the interface explanation together and place W2L architecture with its own experiment.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2 — clarifies the section's organizing purpose so the prose stops jumping between neural and mechanical models. Pairing Entry 22's overview with moving the W2L architecture paragraph to the W2L subsection answers the advisor; no change beyond the Codex proposal is warranted.


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf.

Scoring: observed-message deduction -2 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 28. Advisor review item 62 — Replace anthropomorphic OpenSim attribution

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 25 Nov, 1:20 pm, 2026; Overleaf message 6b075116b2151f514f92a4f3:

> Odd choice of word. This implies OpenSim actively did something.

The verb "supplied" makes OpenSim sound like an actor that selected or provided the reference model, rather than identifying the model the author used.

**(a) Original text**

**Highlighted text:** `supplied`

**Comment scope:** The selected verb supplied and attribution of the reference model.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28).

Exact live passage, also present in the current local source. Working printed page(s): 136. Source: `chapters/60-sns.tex:36`.

```latex
OpenSim, software for simulating muscles and skeletons \citep{delp_opensim_2007}, supplied the Gait2392 human reference model. It has 23 degrees of freedom and 92 musculotendon actuators (Chapter~\ref{ch:background}). I created a robot counterpart by relocating muscle paths for braided pneumatic actuators (BPAs), artificial muscles that shorten under pressure. Figure~\ref{fig:simulation_workflow} shows how the OpenSim and SOLIDWORKS models are prepared for controller tests.
```

**(b) Codex proposed changes**

Replace the first sentence with "I used the Gait2392 human musculoskeletal model in OpenSim, software for simulating muscles and skeletons \citep{delp_opensim_2007}." Keep the following sentence about 23 degrees of freedom and 92 musculotendon actuators, and retain the distinction from the rerouted robot counterpart.

Reader question this revision must answer: Which reference model did the author use, and in which software?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: OCT-C-6adb9ed7dd1a807d276c01e2, OCT-T-8472cce44f103fe4, INTRO-T04. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

No direct application; see the stated exception. The direct issue is wording and attribution. Q2 is addressed by the broader reference-model paragraph; changing supplied alone adds no scientific evidence.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: none — verb choice and attribution only. Replacing "supplied" with "I used the Gait2392 human musculoskeletal model in OpenSim" directly fixes the anthropomorphic wording; no change beyond the Codex proposal is warranted.


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf.

Scoring: observed-message deduction -1 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 29. Advisor review item 63 — Replace the same source-attribution wording for SOLIDWORKS

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 25 Nov, 1:20 pm, 2026; Overleaf message 6b075139fcef1eea59c5d0e5:

> again

The advisor repeats the verb-choice criticism at "supplies" in the SOLIDWORKS paragraph. This is a second attributable comment, linked to the same editorial issue rather than deduplicated away.

**(a) Original text**

**Highlighted text:** `supplies`

**Comment scope:** The selected verb supplies and attribution of the CAD geometry.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28).

Exact live passage, also present in the current local source. Working printed page(s): 136. Source: `chapters/60-sns.tex:38`.

```latex
The SOLIDWORKS assembly supplies the geometry of the AARL robot's joints and actuator attachments. I adapted the MuJoCo--Simulink blockset from MathWorks Robotics to send actuator commands from Simulink, MATLAB's block-diagram simulator, to MuJoCo and return muscle and joint measurements \citep{mathworks_mujoco_blockset} (Section~\ref{sec:sns_bridge_methods}). Table~\ref{tab:sns_model_configurations} identifies the body and actuation used in each experiment.
```

**(b) Codex proposed changes**

Replace the first sentence with "I used the AARL robot assembly in SOLIDWORKS to define the robot model's joint geometry and actuator attachments." Keep the following blockset adaptation and citation. This identifies the assembly as geometry and the author as performing the import.

Reader question this revision must answer: What geometry came from the assembly, and what did the author do with it?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: NOV20-33, NOV20-36, OCT-T-5d6f233fbdef6382. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

No direct application; see the stated exception. The direct issue is wording and attribution. The revised subject identifies the author’s use of the CAD assembly; it does not add another check.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: none — verb choice and attribution only. Replacing "supplies" with "I used the AARL robot assembly in SOLIDWORKS to define..." directly fixes the repeated wording issue; no change beyond the Codex proposal is warranted.


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf.

Scoring: observed-message deduction -1 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 30. Advisor review item 64 — Replace procedural table uses with the question each model addresses

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 25 Nov, 1:53 pm, 2026; Overleaf message 6b0758de2a433d839881f1bf:

> I find your list of experimental uses here confusing. They don't really say why there are so many models. They are hyperspecific.

The advisor finds the Experimental use column too specific to explain why seven configurations are needed. The requested change is about the purpose of each model, not merely shorter row text.

**(a) Original text**

**Highlighted text:** `Experimental use`

**Comment scope:** The entire Experimental use column and the model-overview table’s purpose.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28).

Exact live passage, also present in the current local source. Working printed page(s): 137. Source: `chapters/60-sns.tex:47`.

```latex
\begin{table}[!htbp]
\centering\small
\caption[Mechanical models and actuators]{Mechanical models in order of introduction, with the actuator and observation used in each experiment.}
\label{tab:sns_model_configurations}
\begin{tabularx}{\textwidth}{@{}>{\raggedright\arraybackslash}p{0.23\textwidth}>{\raggedright\arraybackslash}p{0.31\textwidth}>{\raggedright\arraybackslash}X@{}}
\toprule
Mechanical model & Actuation and controller & Experimental use \\
\midrule
Li--Deng walker in AnimatLab & Opposing muscle models with contractile and elastic elements (Hill-type) and a shared RG & Compare stepping-like motion with the feet off the ground to the fall on release. \\
W2L walker in MuJoCo & Leg muscle actuators and bilateral circuits with contact feedback & Test footfall coordination on fixed ground and, with a later controller, on a moving treadmill. \\
Gait2392 human & Biological muscles with prescribed activations for the force test and neural drive for movement & Compare muscle forces at matched poses and test recruitment with continuously varying neural signals or discrete spikes. \\
Gait2392 robot counterpart & Rerouted muscles or pressure-driven BPAs with neural control & Measure the effect of pressure at one site, then test ground loading and clearance with both legs actuated. \\
CAD robot & A neural rhythm sets step timing. An engineering controller converts torque requests to forces for 54 ideal actuators. & Test whether one foot can accept load while the other clears the ground with a virtual pelvic harness. \\
Single-joint knee & Graphical reflex circuit and two Gait2392 biological muscles with elastic tendons & Stimulate the extensor Ia pathway and test whether the extensor is recruited, the flexor is inhibited, and the knee extends. \\
Single-joint arm & Graphical reflex circuit and two nominal \qty{20}{\milli\meter} diameter BPAs & Increase the cup load and test whether feedback reduces elbow sag. \\
\bottomrule
\end{tabularx}
\end{table}
```

**(b) Codex proposed changes**

Change the column heading to "Question addressed". Replace the third-column cells, in existing row order, with: (1) "What limits transfer of the published neural circuit to another legged model?" (2) "How does foot-contact feedback affect coordination between the legs?" (3) "How do muscle equations and neural recruitment affect predicted human-model motion?" (4) "How do robot muscle routes and pneumatic actuator forces affect the movement?" (5) "Can a controller produce stepping with the robot's designed joint and attachment geometry?" (6) "Can a graphical reflex circuit coordinate an opposing biological muscle pair?" (7) "Can pressure-driven reflex control reduce sag as an external load increases?" Keep the model and actuation columns, all seven rows, and the detailed experiment conditions in their methods/results. Replace the long caption with "Mechanical model configurations, their actuation, and the question addressed by each." These are questions, not assertions that every model achieved its goal.

Reader question this revision must answer: What distinct comparison does each model contribute?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: NOV20-36, NOV20-32, OCT-T-ec078fca35f8cc76. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

Q2. The table must explain why there are several configurations, not inventory test steps. Proposed question-oriented cells state the distinct comparison each model supports.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2 — explains why seven model configurations are needed instead of listing hyperspecific test steps. Changing the column to "Question addressed" with the seven Codex cells answers the advisor's concern; no change beyond it is warranted.


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf.

Scoring: observed-message deduction -2 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 31. Advisor review item 65 — Define MyoConverter at its first appearance

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 25 Nov, 1:24 pm, 2026; Overleaf message 6b0751f02a433d839881f044:

> What is MyoConverter? A program? A website? A person?

The text uses MyoConverter as an actor before identifying it as software. The advisor asks whether it is a program, website, or person.

**(a) Original text**

**Highlighted text:** `MyoConverter`

**Comment scope:** The first-use identity and purpose of the selected program name.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Converting the Human Model and Comparing Muscle Force (line 66).

Exact live passage, also present in the current local source. Working printed page(s): 138. Source: `chapters/60-sns.tex:68`.

```latex
MyoConverter translated the OpenSim joints and muscle paths into MJCF, the XML format MuJoCo uses to describe a mechanical model \citep{caggiano_myosuite_2022,wang_myosim_2022}. The conversion reversed two hip actions and assigned eight muscles a maximum active force of only \qty{1}{\newton}. I corrected the hip axes and restored the force scales from OpenSim.
```

**(b) Codex proposed changes**

Replace the first sentence with "To run the OpenSim human model in MuJoCo, I used MyoConverter, a program that translates joint geometry and muscle paths into MuJoCo's MJCF format \citep{caggiano_myosuite_2022,wang_myosim_2022}." This states the goal, identifies the program, and then describes its output. Coordinate the following repair explanation with item 66. The source manuscript is unchanged; this replacement remains pending.

Reader question this revision must answer: What is MyoConverter, and what did it convert?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: NOV20-14, NOV20-13, NOV20-16. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

Q2. The reader must know what MyoConverter is and why it is used. The revised pending topic sentence gives the conversion goal before the program, format, and repairs. The saved November 20 revision record explicitly defined the program, but the current finalized-source checkpoint does not. This is a recurring context regression that Codex failed to catch; the pending repair is not evidence that the manuscript was already fixed. See CONTEXT_AND_TOPIC_SENTENCES.md for the evidence and its limits.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2. The current proposal defines MyoConverter as a program and states the conversion goal, which answers the advisor's question. Keep it concise and parallel with entry 32: "To run the OpenSim human model in MuJoCo, I used MyoConverter, a software tool that translates OpenSim joints and muscle paths into MuJoCo's MJCF XML format \citep{caggiano_myosuite_2022,wang_myosim_2022}." No other change is needed for this sentence.


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf.

Scoring: observed-message deduction -1 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 32. Advisor review item 66 — Introduce the conversion errors as the reason for repairs

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 25 Nov, 1:27 pm, 2026; Overleaf message 6b0752d72a433d839881f07c:

> You need more sentences that give context. A great sentence to set up the next stuff would be "However, this [program,website,person] does not work perfectly, and several errors had to be corrected." Then provide details of the errors and corrections.

The paragraph jumps from the converter to two numerical errors without explaining that the converted output required correction. The advisor supplies an explicit bridge and requests the actual corrections.

**(a) Original text**

**Highlighted text:** `The`

**Comment scope:** Paragraph-level context for conversion errors; The only locates the transition being questioned.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Converting the Human Model and Comparing Muscle Force (line 66).

Exact live passage, also present in the current local source. Working printed page(s): 138. Source: `chapters/60-sns.tex:68`.

```latex
MyoConverter translated the OpenSim joints and muscle paths into MJCF, the XML format MuJoCo uses to describe a mechanical model \citep{caggiano_myosuite_2022,wang_myosim_2022}. The conversion reversed two hip actions and assigned eight muscles a maximum active force of only \qty{1}{\newton}. I corrected the hip axes and restored the force scales from OpenSim.
```

**(b) Codex proposed changes**

After the tool-definition sentence in item 65, replace the remaining two sentences with "The converted model required corrections: two hip actions were reversed, and eight muscles had maximum active forces of only \qty{1}{\newton}. I corrected the hip axes and restored the force scales from OpenSim." This incorporates the context into the existing error sentence rather than adding a generic paragraph that the program does not work perfectly.

Reader question this revision must answer: What was wrong after conversion, and what did the author correct?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: NOV20-14, NOV20-13, NOV20-16. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

Q1, Q2. The paragraph names the actual corrections: reversed hip actions and missing force scales. Introduce why the converted output needed repair instead of saying only that it was checked.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q1, Q2. The current proposal omits which hip actions were reversed, which four bilateral muscle pairs were capped at 1 N, and why those errors mattered. Repair chapters/60-sns.tex:68 sentences 2-3 to name the exact errors from chapters/95-AppendixD.tex:13,26-29 and their impact: "The converted model contained errors that would corrupt joint torques and trunk or toe-extensor forces: hip flexion and hip adduction were reversed, and four bilateral muscle pairs (erector spinae, internal oblique, external oblique, and extensor hallucis longus) were capped at \qty{1}{\newton} maximum active force. I reversed those hip axes and restored the four bilateral force scales from OpenSim (Appendix~\ref{sec:app_conversion_repairs})."


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf.

Scoring: observed-message deduction -2 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 33. Advisor review item 67 — Resolve the scientific justification for the rectus femoris path substitution

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 25 Nov, 1:29 pm, 2026; Overleaf message 6b075326fcef1eea59c5d15e:

> I have questions about the scientific merit of this approach. Why wouldn't you just move the misplaced path point to the correct spot?

The advisor questions whether borrowing a vastus medialis point is a scientifically justified rectus femoris repair. The current text explains the intended patella tracking, but neither it nor Appendix D establishes equivalence to the original rectus femoris path.

**(a) Original text**

**Highlighted text:** `I replaced a misplaced rectus femoris path point with one from the vastus medialis so the muscle followed the patella during extension`

**Comment scope:** The selected repair sentence and the scientific justification for substituting another muscle’s path point.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Converting the Human Model and Comparing Muscle Force (line 66).

Exact live passage, also present in the current local source. Working printed page(s): 138. Source: `chapters/60-sns.tex:70`.

```latex
At the knee, I replaced a misplaced rectus femoris path point with one from the vastus medialis so the muscle followed the patella during extension. The path sets the moment arm, which determines the torque a given muscle force produces. Figure~\ref{fig:gait2392_human_models} shows the human model in both programs at their initial poses; the MuJoCo panel is a native rendering of the conversion at its saved default pose. The six foot--ground contact pairs remained active for trials with ground loading and were disabled for tests with the feet clear (Appendix~\ref{sec:app_conversion_repairs}).
```

**(b) Codex proposed changes**

Pending the source-geometry comparison, replace the first sentence with the narrower record: "The converted rectus femoris path failed to follow the patella during extension. I substituted a patella-tracking point from vastus medialis (Appendix~\ref{sec:app_conversion_repairs})." This reports the intervention and does not certify it as anatomically correct. Before approving a scientific justification, compare the original OpenSim rectus femoris moving point and its knee-angle dependence with the converted and substituted paths, and report the resulting moment arm over the tested range. If the substitution cannot be justified, propose restoring the source rectus femoris mapping and rerunning affected comparisons as a separate scientific change. Do not silently change geometry, reuse the existing force agreement as proof of anatomical equivalence, or launch new simulations in this editorial pass.

Reader question this revision must answer: Why was another muscle's point appropriate, and what evidence distinguishes a repair from an approximation?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: NOV20-16, OCT-C-6ada5cf77a7809a62f7cf239, NOV20-18. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

Q1, Q3. A substitution is reported, but its anatomical justification remains unresolved. Force agreement does not by itself validate borrowing a different muscle’s path point. The proposal keeps that limitation pending.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q1, Q2, Q3 — a post-conversion repair was made, the advisor asks why another muscle's point was substituted instead of moving the misplaced point to the right spot, and data is needed to show the path is valid. The Codex proposal fails because its narrower wording still does not explain why the OpenSim moving path point could not be placed directly or show the resulting moment-arm error. Repair: state explicitly why direct placement was not used (or label the substitution an unvalidated workaround) and add the OpenSim-versus-substituted rectus femoris moment-arm comparison over the tested knee range from source geometry before finalizing, or restore the original OpenSim path mapping.


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf. Source verification is also required before the scientific wording can be finalized.

Scoring: observed-message deduction -3 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 34. Advisor review item 68 — Remove the detached moment-arm tutorial sentence

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 25 Nov, 1:29 pm, 2026; Overleaf message 6b07534516530b6df2d18e30:

> We spent a whole chapter on this already, seems like a random tidbit to throw in here.

The advisor says the generic moment-arm sentence repeats material from an earlier chapter and interrupts this description of a specific conversion repair.

**(a) Original text**

**Highlighted text:** `The path sets the moment arm, which determines the torque a given muscle force produces.`

**Comment scope:** The relevance of the whole selected moment-arm sentence at this location.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Converting the Human Model and Comparing Muscle Force (line 66).

Exact live passage, also present in the current local source. Working printed page(s): 138. Source: `chapters/60-sns.tex:70`.

```latex
At the knee, I replaced a misplaced rectus femoris path point with one from the vastus medialis so the muscle followed the patella during extension. The path sets the moment arm, which determines the torque a given muscle force produces. Figure~\ref{fig:gait2392_human_models} shows the human model in both programs at their initial poses; the MuJoCo panel is a native rendering of the conversion at its saved default pose. The six foot--ground contact pairs remained active for trials with ground loading and were disabled for tests with the feet clear (Appendix~\ref{sec:app_conversion_repairs}).
```

**(b) Codex proposed changes**

Delete only "The path sets the moment arm, which determines the torque a given muscle force produces." Keep the proposed specific repair statement in item 67 and its Appendix D reference. If a mechanical explanation is retained, it should give the measured effect of this repair, after that effect is established, rather than repeat the general torque definition.

Reader question this revision must answer: What did this particular repair change?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: NOV20-16, OCT-C-6ada5cf77a7809a62f7cf239, NOV20-18. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

Q2. A general torque definition does not explain what this particular repair changed. The proposed removal avoids repeating earlier mechanics while the specific repair remains under review.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2 — removes a generic moment-arm definition already covered in an earlier chapter. Deleting that sentence directly answers the advisor; no change beyond the Codex proposal is warranted.


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf.

Scoring: observed-message deduction -2 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 35. Advisor review item 77 — Remove unexplained pose/contact detail from the main narrative

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 1 Dec, 8:36 am, 2026; Overleaf message 6b0ef78d9cc39ad820bfa46e:

> random details that aren't explained well enough, and probably aren't important to the story. Why would it matter to the reader that it is the saved default pose? I feel like that is almost implied. You never mention foot-ground contact pairs before. It is unclear how they work. One would assume that your model has ground contact, so it is unclear why you would specifically mention them.

The advisor questions why the body text stresses the saved default pose and introduces six foot–ground contact pairs without explanation. The facts identify rendering and simulation configurations, but their appearance here interrupts the account of the path repair.

**(a) Original text**

**Highlighted text:** `the MuJoCo panel is a native rendering of the conversion at its saved default pose. The six foot--ground contact pairs remained active for trials with ground loading and were disabled for tests with the feet clear`

**Comment scope:** The selected pose/rendering and contact sentences, and whether these details belong in this paragraph.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Converting the Human Model and Comparing Muscle Force (line 66).

Exact live passage, also present in the current local source. Working printed page(s): 138. Source: `chapters/60-sns.tex:70`.

```latex
At the knee, I replaced a misplaced rectus femoris path point with one from the vastus medialis so the muscle followed the patella during extension. The path sets the moment arm, which determines the torque a given muscle force produces. Figure~\ref{fig:gait2392_human_models} shows the human model in both programs at their initial poses; the MuJoCo panel is a native rendering of the conversion at its saved default pose. The six foot--ground contact pairs remained active for trials with ground loading and were disabled for tests with the feet clear (Appendix~\ref{sec:app_conversion_repairs}).
```

**(b) Codex proposed changes**

Replace the last two sentences of this paragraph with "Figure~\ref{fig:gait2392_human_models} shows the Gait2392 human model in OpenSim and MuJoCo." Keep the native-MuJoCo identity and pose description in the existing Figure 6.3 caption and alt text, where they identify the artwork. Keep the contact settings and their consequences in Appendix~\ref{sec:app_conversion_repairs}, rather than adding a collision tutorial here. Coordinate this with pending items 67–68: the scientific justification for the path substitution remains unresolved, and this shorter figure sentence does not resolve it. No figure, caption, or alt-text edit is proposed in this item.

Reader question this revision must answer: Why does the reader need each detail at this point in the account?

Evidence: Figure 6.3 caption; Appendix D Contact and virtual geometry paragraph; Ben’s earlier ruling that Figure 6.3B is a verified native MuJoCo render. This is a proposed relocation of explanation, not a finding that the render or contact count was wrong.

Earlier examples: NOV25-C-6b07534516530b6df2d18e30, NOV25-C-6b0754a0fcef1eea59c5d1ad, NOV20-16 (pre-December-1 retrieval; no additional scoring events).

**Three-question check**

Q1, Q2. The body text introduces contact settings without tying them to a repair or a result. Keep the render identity in its caption and the contact implementation in Appendix D; do not expand an incidental detail into another main-text explanation.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q1, Q2 — removes incidental pose-render and contact-pair details that are not tied to a correction or result in this paragraph. Replacing the last two sentences with a concise figure pointer while keeping artwork provenance in the caption and contact settings in Appendix D answers the advisor; no change beyond the Codex proposal is warranted.


No ZCode response to this December 1 item is available in the verified handoff. Pending.

**(d) Approval state**

Awaiting Ben’s approval. Not applied; the live comment remains open. Earlier proposals remain pending.

Observed-event deduction: -2 (Codex rubric classification). Proposed wording remains unassessed.

---

## 36. Advisor review item 78 — Name the model and outcome in the force comparison

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 1 Dec, 8:37 am, 2026; Overleaf message 6b0ef7e316530b6df2d3074d:

> On what?

"To isolate the effects of the muscle equations" does not say effects on what, or identify the body to which the prescribed motion and activation were applied.

**(a) Original text**

**Highlighted text:** `To isolate the effects of the muscle equations, I prescribed the joint motion and muscle activations from a reference walk.`

**Comment scope:** The selected topic sentence needs an explicit outcome, model, and comparison.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Converting the Human Model and Comparing Muscle Force (line 66).

Exact live passage, also present in the current local source. Working printed page(s): 139. Source: `chapters/60-sns.tex:79`.

```latex
To isolate the effects of the muscle equations, I prescribed the joint motion and muscle activations from a reference walk. OpenSim static optimization supplied the activations and corresponding active forces \citep{opensim_static_optimization_docs}. The comparison matched joint positions and speeds and mapped the hip rotations to the same physical directions. The MuJoCo calculations used the same converted muscle paths when comparing the native and OpenSim active-force equations.
```

**(b) Codex proposed changes**

Replace the complete paragraph with: "I compared active muscle force calculated with MuJoCo's native equations and with OpenSim's active-force equations on the same converted Gait2392 human muscle paths. I prescribed joint positions, speeds, and activations from a reference walk; static optimization in the subject-scaled OpenSim model estimated the muscle activations and reference forces needed to produce the recorded joint moments \citep{opensim_static_optimization_docs}. Both calculations used the same prescribed inputs after converting joint-angle and angular-speed signs to the MuJoCo conventions (Appendix~\ref{sec:muscle-models-compare})." This is the single coordinated replacement for items 78–83. It identifies the compared quantity, model, input source, and fixed conditions without inserting six explanations.

Reader question this revision must answer: What force is being predicted, on which model, with which inputs?

Evidence: Code/MuJoCo_SNS/spinal/_muscle_force_compare.py: archived_motion, SourceModel.replay, and ConvertedModel.replay; Appendix D, Matched-Pose Force Comparison. The script reads saved static-optimization activation/force files and replays positions and speeds; no neural controller supplies those activations. Source inspection only; no new replay was run.

Earlier examples: NOV20-18, NOV20-20, NOV25-C-6b0751f02a433d839881f044 (pre-December-1 retrieval; no additional scoring events).

**Three-question check**

Q2, Q3. The replacement identifies active muscle force as the outcome, the human conversion as the model, the two equations, and their fixed prescribed inputs.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2, Q3 — identifies the compared outcome (active muscle force), the model (converted Gait2392 human paths), and the fixed inputs. The coordinated Codex paragraph for items 78--83 lets the advisor get that answer; no change beyond it is warranted.


No ZCode response to this December 1 item is available in the verified handoff. Pending.

**(d) Approval state**

Awaiting Ben’s approval. Not applied; the live comment remains open. Earlier proposals remain pending.

Observed-event deduction: -1 (Codex rubric classification). Proposed wording remains unassessed.

---

## 37. Advisor review item 79 — Explain static optimization and remove supplied

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 1 Dec, 8:38 am, 2026; Overleaf message 6b0ef823945fc0552a5c9cc9:

> static optimization of what? Using that supplied word again

The advisor asks what was optimized and repeats the earlier objection to treating software as an actor that supplied the result. The passage does not distinguish estimating muscle recruitment from evaluating a muscle equation.

**(a) Original text**

**Highlighted text:** `static optimization supplied the activations and corresponding active forces`

**Comment scope:** The selected static-optimization statement must identify what was estimated and avoid supplied.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Converting the Human Model and Comparing Muscle Force (line 66).

Exact live passage, also present in the current local source. Working printed page(s): 139. Source: `chapters/60-sns.tex:79`.

```latex
To isolate the effects of the muscle equations, I prescribed the joint motion and muscle activations from a reference walk. OpenSim static optimization supplied the activations and corresponding active forces \citep{opensim_static_optimization_docs}. The comparison matched joint positions and speeds and mapped the hip rotations to the same physical directions. The MuJoCo calculations used the same converted muscle paths when comparing the native and OpenSim active-force equations.
```

**(b) Codex proposed changes**

Replace the complete paragraph with: "I compared active muscle force calculated with MuJoCo's native equations and with OpenSim's active-force equations on the same converted Gait2392 human muscle paths. I prescribed joint positions, speeds, and activations from a reference walk; static optimization in the subject-scaled OpenSim model estimated the muscle activations and reference forces needed to produce the recorded joint moments \citep{opensim_static_optimization_docs}. Both calculations used the same prescribed inputs after converting joint-angle and angular-speed signs to the MuJoCo conventions (Appendix~\ref{sec:muscle-models-compare})." This is the single coordinated replacement for items 78–83. It identifies the compared quantity, model, input source, and fixed conditions without inserting six explanations.

Reader question this revision must answer: What did the static optimization estimate, and how were those estimates used?

Evidence: Code/MuJoCo_SNS/spinal/_muscle_force_compare.py: archived_motion, SourceModel.replay, and ConvertedModel.replay; Appendix D, Matched-Pose Force Comparison. The script reads saved static-optimization activation/force files and replays positions and speeds; no neural controller supplies those activations. Source inspection only; no new replay was run.

Earlier examples: NOV20-18, NOV20-20, NOV25-C-6b0751f02a433d839881f044 (pre-December-1 retrieval; no additional scoring events).

**Three-question check**

Q2, Q3. Explain that static optimization estimates activations and reference forces for the recorded motion. Distinguish these estimates from measured forces or neural-controller output.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2 — explains what static optimization estimated (muscle activations and reference forces for recorded joint moments) and removes "supplied". The coordinated Codex paragraph for items 78--83 answers the advisor; no change beyond it is warranted.


No ZCode response to this December 1 item is available in the verified handoff. Pending.

**(d) Approval state**

Awaiting Ben’s approval. Not applied; the live comment remains open. Earlier proposals remain pending.

Observed-event deduction: -2 (Codex rubric classification). Proposed wording remains unassessed.

---

## 38. Advisor review item 80 — Identify both sides of the active-force comparison

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 1 Dec, 8:39 am, 2026; Overleaf message 6b0ef8589cc39ad820bfa49f:

> what was compared?

"The comparison" arrives without an explicit statement of the two force calculations and their reference. A reader cannot tell whether the paragraph compares simulators, body geometry, measured forces, or controllers.

**(a) Original text**

**Highlighted text:** `The comparison`

**Comment scope:** The selected comparison reference lacks its two compared calculations.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Converting the Human Model and Comparing Muscle Force (line 66).

Exact live passage, also present in the current local source. Working printed page(s): 139. Source: `chapters/60-sns.tex:79`.

```latex
To isolate the effects of the muscle equations, I prescribed the joint motion and muscle activations from a reference walk. OpenSim static optimization supplied the activations and corresponding active forces \citep{opensim_static_optimization_docs}. The comparison matched joint positions and speeds and mapped the hip rotations to the same physical directions. The MuJoCo calculations used the same converted muscle paths when comparing the native and OpenSim active-force equations.
```

**(b) Codex proposed changes**

Replace the complete paragraph with: "I compared active muscle force calculated with MuJoCo's native equations and with OpenSim's active-force equations on the same converted Gait2392 human muscle paths. I prescribed joint positions, speeds, and activations from a reference walk; static optimization in the subject-scaled OpenSim model estimated the muscle activations and reference forces needed to produce the recorded joint moments \citep{opensim_static_optimization_docs}. Both calculations used the same prescribed inputs after converting joint-angle and angular-speed signs to the MuJoCo conventions (Appendix~\ref{sec:muscle-models-compare})." This is the single coordinated replacement for items 78–83. It identifies the compared quantity, model, input source, and fixed conditions without inserting six explanations.

Reader question this revision must answer: Which two calculations and which reference are compared?

Evidence: Code/MuJoCo_SNS/spinal/_muscle_force_compare.py: archived_motion, SourceModel.replay, and ConvertedModel.replay; Appendix D, Matched-Pose Force Comparison. The script reads saved static-optimization activation/force files and replays positions and speeds; no neural controller supplies those activations. Source inspection only; no new replay was run.

Earlier examples: NOV20-18, NOV20-20, NOV25-C-6b0751f02a433d839881f044 (pre-December-1 retrieval; no additional scoring events).

**Three-question check**

Q3. The comparison is interpretable only after both force calculations and their reference are named. The common paragraph replacement states them explicitly.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q3 — names both force calculations (MuJoCo native vs. OpenSim active-force equations) and their reference. The coordinated Codex paragraph for items 78--83 answers the advisor; no change beyond it is warranted.


No ZCode response to this December 1 item is available in the verified handoff. Pending.

**(d) Approval state**

Awaiting Ben’s approval. Not applied; the live comment remains open. Earlier proposals remain pending.

Observed-event deduction: -2 (Codex rubric classification). Proposed wording remains unassessed.

---

## 39. Advisor review item 81 — Make the author hold the inputs fixed

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 1 Dec, 8:40 am, 2026; Overleaf message 6b0ef8739cc39ad820bfa4a6:

> how does a comparison match something? 

The sentence gives the comparison the action of matching positions and speeds. The actual controlled action is prescribing the same inputs to each calculation.

**(a) Original text**

**Highlighted text:** `matched`

**Comment scope:** The verb matched assigns the action to a comparison rather than to the experimental procedure.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Converting the Human Model and Comparing Muscle Force (line 66).

Exact live passage, also present in the current local source. Working printed page(s): 139. Source: `chapters/60-sns.tex:79`.

```latex
To isolate the effects of the muscle equations, I prescribed the joint motion and muscle activations from a reference walk. OpenSim static optimization supplied the activations and corresponding active forces \citep{opensim_static_optimization_docs}. The comparison matched joint positions and speeds and mapped the hip rotations to the same physical directions. The MuJoCo calculations used the same converted muscle paths when comparing the native and OpenSim active-force equations.
```

**(b) Codex proposed changes**

Replace the complete paragraph with: "I compared active muscle force calculated with MuJoCo's native equations and with OpenSim's active-force equations on the same converted Gait2392 human muscle paths. I prescribed joint positions, speeds, and activations from a reference walk; static optimization in the subject-scaled OpenSim model estimated the muscle activations and reference forces needed to produce the recorded joint moments \citep{opensim_static_optimization_docs}. Both calculations used the same prescribed inputs after converting joint-angle and angular-speed signs to the MuJoCo conventions (Appendix~\ref{sec:muscle-models-compare})." This is the single coordinated replacement for items 78–83. It identifies the compared quantity, model, input source, and fixed conditions without inserting six explanations.

Reader question this revision must answer: What quantities were held fixed between the two calculations?

Evidence: Code/MuJoCo_SNS/spinal/_muscle_force_compare.py: archived_motion, SourceModel.replay, and ConvertedModel.replay; Appendix D, Matched-Pose Force Comparison. The script reads saved static-optimization activation/force files and replays positions and speeds; no neural controller supplies those activations. Source inspection only; no new replay was run.

Earlier examples: NOV20-18, NOV20-20, NOV25-C-6b0751f02a433d839881f044 (pre-December-1 retrieval; no additional scoring events).

**Three-question check**

Q3. The procedure prescribes common positions, speeds, and activations. That controlled input, not a comparison that matches something, establishes what the calculation tests.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: none — verb agency wording (Q3 context handled by Entry 36). The coordinated Codex paragraph makes the author prescribe the inputs; no separate change is warranted.


No ZCode response to this December 1 item is available in the verified handoff. Pending.

**(d) Approval state**

Awaiting Ben’s approval. Not applied; the live comment remains open. Earlier proposals remain pending.

Observed-event deduction: -1 (Codex rubric classification). Proposed wording remains unassessed.

---

## 40. Advisor review item 82 — Replace same physical directions with a defined coordinate mapping

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 1 Dec, 8:39 am, 2026; Overleaf message 6b0ef84dfcef1eea59c74a64:

> huh?

The phrase "same physical directions" does not identify whether it refers to rotation signs, coordinate frames, path directions, or force directions.

**(a) Original text**

**Highlighted text:** `same physical directions`

**Comment scope:** The selected direction phrase needs a concrete coordinate-convention meaning.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Converting the Human Model and Comparing Muscle Force (line 66).

Exact live passage, also present in the current local source. Working printed page(s): 139. Source: `chapters/60-sns.tex:79`.

```latex
To isolate the effects of the muscle equations, I prescribed the joint motion and muscle activations from a reference walk. OpenSim static optimization supplied the activations and corresponding active forces \citep{opensim_static_optimization_docs}. The comparison matched joint positions and speeds and mapped the hip rotations to the same physical directions. The MuJoCo calculations used the same converted muscle paths when comparing the native and OpenSim active-force equations.
```

**(b) Codex proposed changes**

Replace the complete paragraph with: "I compared active muscle force calculated with MuJoCo's native equations and with OpenSim's active-force equations on the same converted Gait2392 human muscle paths. I prescribed joint positions, speeds, and activations from a reference walk; static optimization in the subject-scaled OpenSim model estimated the muscle activations and reference forces needed to produce the recorded joint moments \citep{opensim_static_optimization_docs}. Both calculations used the same prescribed inputs after converting joint-angle and angular-speed signs to the MuJoCo conventions (Appendix~\ref{sec:muscle-models-compare})." This is the single coordinated replacement for items 78–83. It identifies the compared quantity, model, input source, and fixed conditions without inserting six explanations. The script multiplies both positions and speeds by saved coordinate signs. Its referenced sign-map file is absent from this checkout, so those signs have not been reverified; no sign change is proposed. The exact missing path is recorded in the scoring update.

Reader question this revision must answer: Which coordinates were mapped before applying the prescribed motion?

Evidence: Code/MuJoCo_SNS/spinal/_muscle_force_compare.py: archived_motion, SourceModel.replay, and ConvertedModel.replay; Appendix D, Matched-Pose Force Comparison. The script reads saved static-optimization activation/force files and replays positions and speeds; no neural controller supplies those activations. Source inspection only; no new replay was run.

Earlier examples: NOV20-18, NOV20-20, NOV25-C-6b0751f02a433d839881f044 (pre-December-1 retrieval; no additional scoring events).

**Three-question check**

Q1, Q3. The code maps coordinate signs before replay. Its missing saved sign-map file prevents a fresh sign-by-sign verification; no mapping change is proposed or silently treated as verified.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q1, Q3 — calls out a coordinate sign-conversion step whose sign-map file Codex notes is missing from this checkout and unverified. The Codex proposal fails Q1/Q3 by keeping an unverified sign-conversion detail in the main narrative when no post-test sign correction is claimed. Repair: trim the main-text clause to "after aligning joint-angle conventions (Appendix~\ref{sec:muscle-models-compare})" and either recover and verify the sign-map file in Appendix D or drop the unverified sign-conversion claim.


No ZCode response to this December 1 item is available in the verified handoff. Pending.

**(d) Approval state**

Awaiting Ben’s approval. Not applied; the live comment remains open. Earlier proposals remain pending.

Observed-event deduction: -1 (Codex rubric classification). Proposed wording remains unassessed.

---

## 41. Advisor review item 83 — Replace the whole unclear force-method paragraph once

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 1 Dec, 8:40 am, 2026; Overleaf message 6b0ef88fe9bb702bb2b06371:

> I have no idea what is going on in this paragraph

The advisor says the whole paragraph is unintelligible. Patching the individual nouns without restating the experimental comparison would leave the same structural problem.

**(a) Original text**

**Highlighted text:** `The MuJoCo calculations used the same converted muscle paths when comparing the native and OpenSim active-force equations.`

**Comment scope:** The whole force-method paragraph is unclear; the final selected sentence is its attachment point.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Converting the Human Model and Comparing Muscle Force (line 66).

Exact live passage, also present in the current local source. Working printed page(s): 139. Source: `chapters/60-sns.tex:79`.

```latex
To isolate the effects of the muscle equations, I prescribed the joint motion and muscle activations from a reference walk. OpenSim static optimization supplied the activations and corresponding active forces \citep{opensim_static_optimization_docs}. The comparison matched joint positions and speeds and mapped the hip rotations to the same physical directions. The MuJoCo calculations used the same converted muscle paths when comparing the native and OpenSim active-force equations.
```

**(b) Codex proposed changes**

Replace the complete paragraph with: "I compared active muscle force calculated with MuJoCo's native equations and with OpenSim's active-force equations on the same converted Gait2392 human muscle paths. I prescribed joint positions, speeds, and activations from a reference walk; static optimization in the subject-scaled OpenSim model estimated the muscle activations and reference forces needed to produce the recorded joint moments \citep{opensim_static_optimization_docs}. Both calculations used the same prescribed inputs after converting joint-angle and angular-speed signs to the MuJoCo conventions (Appendix~\ref{sec:muscle-models-compare})." This is the single coordinated replacement for items 78–83. It identifies the compared quantity, model, input source, and fixed conditions without inserting six explanations.

Reader question this revision must answer: Can a reader identify the output, two methods, reference, and fixed inputs from this paragraph?

Evidence: Code/MuJoCo_SNS/spinal/_muscle_force_compare.py: archived_motion, SourceModel.replay, and ConvertedModel.replay; Appendix D, Matched-Pose Force Comparison. The script reads saved static-optimization activation/force files and replays positions and speeds; no neural controller supplies those activations. Source inspection only; no new replay was run.

Earlier examples: NOV20-18, NOV20-20, NOV25-C-6b0751f02a433d839881f044 (pre-December-1 retrieval; no additional scoring events).

**Three-question check**

Q2, Q3. The single paragraph replacement supplies purpose, method, reference, and fixed quantities. Six comments do not call for six extra methodological paragraphs.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2, Q3 — restructures the entire unclear paragraph to state outcome, two equations, reference, and fixed inputs once. The coordinated Codex paragraph works as a whole once Entry 40's unverified sign-conversion clause is trimmed; no other change is warranted.


No ZCode response to this December 1 item is available in the verified handoff. Pending.

**(d) Approval state**

Awaiting Ben’s approval. Not applied; the live comment remains open. Earlier proposals remain pending.

Observed-event deduction: -2 (Codex rubric classification). Proposed wording remains unassessed.

---

## 42. Advisor review item 84 — Lead the force result with the equation change and measured error

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 1 Dec, 8:41 am, 2026; Overleaf message 6b0ef8a2f1654ed4721ecd2d:

> Still lost

The result starts with gains in R-squared before the preceding paragraph has established what the forces and calculations represent. The reader remains lost when the result is introduced.

**(a) Original text**

**Highlighted text:** `The two largest gains in $R^2$ occurred in rectus femoris and the short head of biceps femoris (Table~\ref{tab:force-r2})`

**Comment scope:** The results paragraph and its connection to the force-comparison method.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Converting the Human Model and Comparing Muscle Force (line 66).

Exact live passage, also present in the current local source. Working printed page(s): 139. Source: `chapters/60-sns.tex:81`.

```latex
The two largest gains in $R^2$ occurred in rectus femoris and the short head of biceps femoris (Table~\ref{tab:force-r2}). With MuJoCo's native equations, the root-mean-square errors in active force were \qty{27.8}{\newton} and \qty{39.4}{\newton}, respectively. Applying the OpenSim active-force equations to the same converted muscle paths reduced those errors to \qty{3.6}{\newton} and \qty{1.9}{\newton}, without fitting to the walking forces. This comparison gives a researcher a way to distinguish an error in muscle geometry or force calculation from a change in neural recruitment (Appendix~\ref{sec:muscle-models-compare}).
```

**(b) Codex proposed changes**

After the single method replacement in items 78–83, replace this result paragraph with: "Using the OpenSim active-force equations on the converted muscle paths reduced the root-mean-square active-force error from \qty{27.8}{\newton} to \qty{3.6}{\newton} for rectus femoris and from \qty{39.4}{\newton} to \qty{1.9}{\newton} for the short head of biceps femoris. These two muscles had the largest gains in $R^2$ (Table~\ref{tab:force-r2}). The equations were not fitted to the walking forces; Appendix~\ref{sec:muscle-models-compare} gives the comparison for all twelve muscles." Keep the four printed values and the table reference. Remove the broader last-sentence claim that this comparison distinguishes geometry errors from neural recruitment; the calculations hold the converted paths fixed and do not isolate all geometry differences from the human reference.

Reader question this revision must answer: What changed in the calculation, and how much did the reported force error change?

Evidence: Current Table D2 (label tab:force-r2), Appendix D matched-pose method, and _muscle_force_compare.py. Values are carried from the current paragraph, not newly recalculated. This result concerns prescribed inputs and force equations, not a gait-transfer experiment.

Earlier examples: NOV20-18, NOV20-20, NOV25-C-6b0752d72a433d839881f07c (pre-December-1 retrieval; no additional scoring events).

**Three-question check**

Q3. The existing RMSE values provide data, but the reader needs the equation change and comparison defined first. The proposal preserves the numbers and avoids claiming that fixed-path replay diagnoses all geometry or neural errors.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q3 — leads with the equation change and measured RMSE drops (27.8 to 3.6 N for rectus femoris; 39.4 to 1.9 N for biceps femoris short head) and cuts the overbroad diagnostic claim. The Codex proposal lets the advisor read the result directly; no change beyond it is warranted.


No ZCode response to this December 1 item is available in the verified handoff. Pending.

**(d) Approval state**

Awaiting Ben’s approval. Not applied; the live comment remains open. Earlier proposals remain pending.

Observed-event deduction: -2 (Codex rubric classification). Proposed wording remains unassessed.

---

## 43. Advisor review item 85 — State where the compliant-tendon model was implemented

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 1 Dec, 8:52 am, 2026; Overleaf message 6b0efb49945fc0552a5c9dbb:

> Where? Also, this should probably be your topic sentence.

The advisor asks where the author implemented the Thelen model and suggests leading with that contribution instead of the general statement about passive stretch.

**(a) Original text**

**Highlighted text:** `I implemented a compliant-tendon Thelen model with active and passive force`

**Comment scope:** The implementation clause and the paragraph’s topic sentence: where the model was implemented.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Converting the Human Model and Comparing Muscle Force (line 66).

Exact live passage, also present in the current local source. Working printed page(s): 140. Source: `chapters/60-sns.tex:83`.

```latex
Passive stretch contributes to muscle force and thus to joint torque and force feedback. I implemented a compliant-tendon Thelen model with active and passive force \citep{thelen_adjustment_2003,opensim_muscle_curves_44}. In three prescribed-motion tests, it reproduced the OpenSim muscle-force traces to within \qty{0.19}{\newton} root-mean-square error at a \qty{2}{\milli\second} time step.
```

**(b) Codex proposed changes**

Replace the complete paragraph with: "I implemented the compliant-tendon Thelen muscle model in Python for use with MuJoCo \citep{thelen_adjustment_2003,opensim_muscle_curves_44}. To test the force calculation, I imposed the same sinusoidal changes in musculotendon length and held activation constant in this implementation and in OpenSim. Across three tests, the root-mean-square force error was at most \qty{0.19}{\newton} at a \qty{2}{\milli\second} time step (Appendix~\ref{sec:muscle-models-compare})." Apply this once for items 85–86. It describes a test of the implementation and retains the existing error bound; it does not present the test as evidence about walking.

Reader question this revision must answer: What implementation did the author build, and in which environment?

Evidence: Code/MuJoCo_SNS/spinal/physics_fidelity/validate_thelen_dynamic.py: prescribed sinusoidal musculotendon motion, constant activation within each trial, three activation/pennation combinations, and paired OpenSim/prototype force traces; thelen_dynamic.py; Appendix D:83. Source inspection supports this test description; the printed errors were not newly recomputed.

Earlier examples: INTRO-T08, INTRO-T13, INTRO-T18 (pre-December-1 retrieval; no additional scoring events).

**Three-question check**

Q1, Q3. No correction after this force test is claimed. The reason to retain a short test summary is the quantified agreement with an independent OpenSim calculation; identify the Python implementation first.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q1, Q3 — states where the compliant-tendon Thelen model was implemented (Python for use with MuJoCo) as the topic sentence and justifies the brief test summary with quantified agreement. The Codex proposal answers the advisor; no change beyond it is warranted.


No ZCode response to this December 1 item is available in the verified handoff. Pending.

**(d) Approval state**

Awaiting Ben’s approval. Not applied; the live comment remains open. Earlier proposals remain pending.

Observed-event deduction: -2 (Codex rubric classification). Proposed wording remains unassessed.

---

## 44. Advisor review item 86 — Explain the input and reference of the three force tests

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 1 Dec, 8:53 am, 2026; Overleaf message 6b0efb758c963b50dd761c4d:

> unclear how this test is performed. Perhaps if you explain above better, this might make more sense.

The force-error bound is not interpretable without identifying the imposed motion, activation conditions, reference calculation, and compared output.

**(a) Original text**

**Highlighted text:** `In three prescribed-motion tests, it reproduced the OpenSim muscle-force traces to within \qty{0.19}{\newton} root-mean-square error at a \qty{2}{\milli\second} time step.`

**Comment scope:** The selected test-result sentence needs the test inputs, reference, and protocol.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Converting the Human Model and Comparing Muscle Force (line 66).

Exact live passage, also present in the current local source. Working printed page(s): 140. Source: `chapters/60-sns.tex:83`.

```latex
Passive stretch contributes to muscle force and thus to joint torque and force feedback. I implemented a compliant-tendon Thelen model with active and passive force \citep{thelen_adjustment_2003,opensim_muscle_curves_44}. In three prescribed-motion tests, it reproduced the OpenSim muscle-force traces to within \qty{0.19}{\newton} root-mean-square error at a \qty{2}{\milli\second} time step.
```

**(b) Codex proposed changes**

Replace the complete paragraph with: "I implemented the compliant-tendon Thelen muscle model in Python for use with MuJoCo \citep{thelen_adjustment_2003,opensim_muscle_curves_44}. To test the force calculation, I imposed the same sinusoidal changes in musculotendon length and held activation constant in this implementation and in OpenSim. Across three tests, the root-mean-square force error was at most \qty{0.19}{\newton} at a \qty{2}{\milli\second} time step (Appendix~\ref{sec:muscle-models-compare})." Apply this once for items 85–86. It describes a test of the implementation and retains the existing error bound; it does not present the test as evidence about walking.

Reader question this revision must answer: What was prescribed, held fixed, and compared in the three tests?

Evidence: Code/MuJoCo_SNS/spinal/physics_fidelity/validate_thelen_dynamic.py: prescribed sinusoidal musculotendon motion, constant activation within each trial, three activation/pennation combinations, and paired OpenSim/prototype force traces; thelen_dynamic.py; Appendix D:83. Source inspection supports this test description; the printed errors were not newly recomputed.

Earlier examples: INTRO-T08, INTRO-T13, INTRO-T18 (pre-December-1 retrieval; no additional scoring events).

**Three-question check**

Q3. The proposal identifies prescribed sinusoidal length changes, constant activation within each trial, the OpenSim reference, force error, and time step. This is evidence for an implementation, not a walking result.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q3 — specifies the prescribed sinusoidal musculotendon-length changes, constant activation per trial, OpenSim reference, and <= 0.19 N RMSE at 2 ms. The coordinated Codex paragraph for items 85--86 answers the advisor; no change beyond it is warranted.


No ZCode response to this December 1 item is available in the verified handoff. Pending.

**(d) Approval state**

Awaiting Ben’s approval. Not applied; the live comment remains open. Earlier proposals remain pending.

Observed-event deduction: -2 (Codex rubric classification). Proposed wording remains unassessed.

---

## 45. Advisor review item 87 — Address the paragraph concern through the substantive scope decision

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 1 Dec, 8:53 am, 2026; Overleaf message 6b0efba3e9bb702bb2b06456:

> One sentence paragraph.

The advisor calls this a one-sentence paragraph. The exact current passage contains two sentences, so the literal sentence count differs from the comment. The subsequent message on the same thread challenges whether the experiment belongs in the dissertation; simply joining this paragraph to another would not address that concern.

**(a) Original text**

**Highlighted text:** `Substituting`

**Comment scope:** The whole paragraph’s construction. Substituting is only the attachment word; the comment is not a request to replace that verb.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Converting the Human Model and Comparing Muscle Force (line 66).

Exact live passage, also present in the current local source. Working printed page(s): 140. Source: `chapters/60-sns.tex:85`.

```latex
Substituting those equations for the rectus femoris and the short head of biceps femoris on both legs reduced left-foot clearance below the required height during stepping with a virtual pelvic harness. Retuning motor recruitment restored clearance on both sides under the same harness settings (Appendix~\ref{sec:app_muscle_clearance}).
```

**Preceding paragraph for context — unchanged original text**

```latex
Passive stretch contributes to muscle force and thus to joint torque and force feedback. I implemented a compliant-tendon Thelen model with active and passive force \citep{thelen_adjustment_2003,opensim_muscle_curves_44}. In three prescribed-motion tests, it reproduced the OpenSim muscle-force traces to within \qty{0.19}{\newton} root-mean-square error at a \qty{2}{\milli\second} time step.
```

**(b) Codex proposed changes**

Propose deleting the complete quoted Chapter 6 paragraph, once, together with item 88’s scope decision. Add no replacement sentence here. Keep the existing implementation-force test described in items 85–86 separate from this closed-loop clearance experiment. Do not merge the rejected material into the preceding paragraph to hide its paragraph length. The two-sentence original and the full advisor thread remain recorded for approval.

Reader question this revision must answer: Does this paragraph advance the tools argument, or introduce a separate scientific study?

Evidence: Exact live two-sentence passage; the second December 1 message in the same thread (item 88); Appendix D Effect of Muscle Mechanics on Foot Clearance. The sentence-count discrepancy is explicit; no words are silently removed.

Earlier examples: NOV25-C-6b0750b516530b6df2d18db0, NOV25-C-6b0755632a433d839881f110, NOV20-20 (pre-December-1 retrieval; no additional scoring events).

**Three-question check**

Q2. Simply merging the paragraph would not explain its contribution. The full thread asks whether the clearance study belongs in this tools chapter; the removal proposal remains an author decision.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2 — superseded by Entry 46's scope decision. Deleting the paragraph with Entry 46 rather than merging it into the preceding paragraph is the right action; no change beyond the Codex proposal is warranted.


No ZCode response to this December 1 item is available in the verified handoff. Pending.

**(d) Approval state**

Awaiting Ben’s approval. Not applied; the live comment remains open. Earlier proposals remain pending.

Observed-event deduction: -1 (Codex rubric classification). Proposed wording remains unassessed.

---

## 46. Advisor review item 88 — Decide whether the muscle-substitution study belongs in the dissertation

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 1 Dec, 8:56 am, 2026; Overleaf message 6b0efc40b2151f514f94201e:

> Also, this detail probably isn't needed. This seems like a scientific investigation, of which we have not discussed and you have not fully justified. If you want a paper about the importance of muscle models, you need to find the gap in knowledge and build experiments around it. Leave the speculation and partial tests out of the dissertation.

The advisor explicitly asks to leave speculation and partial tests out, arguing that a muscle-model investigation needs a justified knowledge gap and experiments designed around it. This is a substantive scope objection, not a request to add another sentence of background.

**(a) Original text**

**Highlighted text:** `Substituting`

**Comment scope:** The whole paragraph and scientific scope of the clearance investigation. Substituting is only the attachment word.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Converting the Human Model and Comparing Muscle Force (line 66).

Exact live passage, also present in the current local source. Working printed page(s): 140. Source: `chapters/60-sns.tex:85`.

```latex
Substituting those equations for the rectus femoris and the short head of biceps femoris on both legs reduced left-foot clearance below the required height during stepping with a virtual pelvic harness. Retuning motor recruitment restored clearance on both sides under the same harness settings (Appendix~\ref{sec:app_muscle_clearance}).
```

**Preceding paragraph for context — unchanged original text**

```latex
Passive stretch contributes to muscle force and thus to joint torque and force feedback. I implemented a compliant-tendon Thelen model with active and passive force \citep{thelen_adjustment_2003,opensim_muscle_curves_44}. In three prescribed-motion tests, it reproduced the OpenSim muscle-force traces to within \qty{0.19}{\newton} root-mean-square error at a \qty{2}{\milli\second} time step.
```

**(b) Codex proposed changes**

Propose deleting the complete quoted Chapter 6 clearance/retuning paragraph without replacement. Retain the implementation and prescribed-force test from items 85–86. Keep the saved experiment records intact. Author decision still required: (A) remove only this main-text summary, leaving the detailed Appendix D record as a bounded supplementary test, or (B) remove the muscle-clearance study from the dissertation as the advisor’s broader wording suggests. Option B also requires removing the Appendix D subsection headed "Effect of Muscle Mechanics on Foot Clearance" and its references, including the final sentence of the earlier matched-pose discussion that points to that subsection. Do not apply A as if it satisfies a direction to remove the study entirely. Codex proposes A as the smallest manuscript action for review and flags B as the explicit broader interpretation requiring Ben’s decision; no deletion is applied.

Reader question this revision must answer: What dissertation question does this study answer, and is the study adequately motivated?

Evidence: Complete December 1 thread, especially the 8:56 am message; current 60-sns.tex:85; Appendix D:80 and 374–377. The scope objection does not itself establish that the archived numerical results are false. Computational agreement and scientific motivation are different questions.

Earlier examples: NOV25-C-6b0750b516530b6df2d18db0, NOV25-C-6b0755632a433d839881f110, NOV20-20 (pre-December-1 retrieval; no additional scoring events).

**Three-question check**

Q2. The study’s knowledge gap and inclusion are not justified by the reported retuning result alone. The proposal distinguishes main-text omission from removing the appendix study; it does not add speculative motivation.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2 — the advisor explicitly asks to leave this unmotivated muscle-substitution study out of the dissertation. The Codex proposal fails Q2 by recommending Option A (remove main-text summary, keep Appendix D) as the default, which leaves the partial study in the dissertation. Repair: make Option B (delete both `60-sns.tex:85` and Appendix D subsection `sec:app_muscle_clearance` plus its references) the recommended default unless Ben supplies a justified knowledge gap.


No ZCode response to this December 1 item is available in the verified handoff. Pending.

**(d) Approval state**

Awaiting Ben’s approval. Not applied; the live comment remains open. Earlier proposals remain pending. Main-text omission and appendix removal require separate decisions.

Observed-event deduction: -3 (Codex rubric classification). Proposed wording remains unassessed.

---

## 47. Advisor review item 89 — Identify the clearance threshold as a simulation criterion

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 1 Dec, 8:53 am, 2026; Overleaf message 6b0efb97b2151f514f941ff3:

> who required it?

"The required height" sounds like an external requirement, but the current passage does not identify its source or value.

**(a) Original text**

**Highlighted text:** `required height`

**Comment scope:** The exact phrase required height: identify whose criterion it is and its value.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Converting the Human Model and Comparing Muscle Force (line 66).

Exact live passage, also present in the current local source. Working printed page(s): 140. Source: `chapters/60-sns.tex:85`.

```latex
Substituting those equations for the rectus femoris and the short head of biceps femoris on both legs reduced left-foot clearance below the required height during stepping with a virtual pelvic harness. Retuning motor recruitment restored clearance on both sides under the same harness settings (Appendix~\ref{sec:app_muscle_clearance}).
```

**(b) Codex proposed changes**

If Ben retains this experiment, replace only "below the required height" with "below the simulations' \qty{10}{\milli\meter} foot-clearance criterion". Appendix D already states this criterion. Do not describe it as a biological norm, a university requirement, or a hardware clearance specification. If the paragraph is removed under items 87–88, this wording edit is unnecessary; mark it covered by that approved removal rather than applying it elsewhere.

Reader question this revision must answer: Who set the threshold, and is it a scoring condition or a physical requirement?

Evidence: Appendix D:375 states the 10 mm criterion and counts unloaded swings meeting it. No new threshold or measured value is introduced.

Earlier examples: NOV25-C-6b0750b516530b6df2d18db0, NOV25-C-6b0755632a433d839881f110, NOV20-20 (pre-December-1 retrieval; no additional scoring events).

**Three-question check**

Q2. The proposal identifies the 10 mm simulation scoring criterion. Why that threshold was chosen is not established here; do not present it as a biological or external physical requirement.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2 — identifies who set the clearance threshold and why. If Entry 46 deletes the paragraph, this edit is moot. If retained, the Codex proposal ("the simulations' 10 mm foot-clearance criterion") still fails Q2 because it relabels the threshold without stating why 10 mm was chosen; repair by adding the basis for 10 mm or deleting the paragraph under Entry 46.


No ZCode response to this December 1 item is available in the verified handoff. Pending.

**(d) Approval state**

Awaiting Ben’s approval. Not applied; the live comment remains open. Earlier proposals remain pending.

Observed-event deduction: -1 (Codex rubric classification). Proposed wording remains unassessed.

---

## 48. Advisor review item 90 — Decide the scope of the stance-fitting investigation

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 1 Dec, 8:57 am, 2026; Overleaf message 6b0efc76945fc0552a5c9e07:

> Again, leave the pseudo science out.

The advisor repeats the scope objection on the whole stance/kinematic fitting paragraph. The current paragraph already limits its timing agreement to an interval that includes return to standing and reports the poorer constant-drive duty fractions; those numerical qualifications do not answer why this investigation belongs in the chapter.

**(a) Original text**

**Highlighted text:** Entire quoted paragraph below (the exact selection).

**Comment scope:** The entire selected paragraph and the justification for including the stance-fitting investigation.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Converting the Human Model and Comparing Muscle Force (line 66).

Exact live passage, also present in the current local source. Working printed page(s): 140. Source: `chapters/60-sns.tex:87`.

```latex
Matching stance time and matching joint motion posed separate tuning problems. A feedback search matched joint excursions more closely while increasing the error in ankle posture. Fitting the unshifted joint angles and each leg's stance time separately brought both stance fractions within three percentage points of the human recording over the \qtyrange{2}{16}{\second} interval, which included reduced walking drive and a return toward standing. During constant drive, the right and left feet were loaded for \qty{77.5}{\percent} and \qty{75.4}{\percent} of the interval. That fit increased mean joint-angle error, and the timing agreement did not persist in a longer trial. Appendix~\ref{sec:app_ik_overlay} compares model joint angles and stance timing with a human walking recording.
```

**(b) Codex proposed changes**

Propose deleting the quoted Chapter 6 paragraph without replacement. Ben must choose the scope: (A) omit this summary and retain Appendix D as a bounded record, or (B) also remove its subsection "Gait2392 Motion with a Pelvic Harness Compared with Human Joint Angles", the associated table and figure, and dependent references. Before B is applied, audit references to sec:app_ik_overlay, tab:ik_absolute_rmse, fig:app_gait2392_ik_overlay, and fig:gait2392_ik_overlay. Preserve the underlying experiment records. No removal or number change has been applied.

Reader question this revision must answer: What justified research question is answered by the fitting experiment?

Evidence: Exact December 1 full-paragraph anchor; Appendix D:324–356, including 50 N contact definition, the multiobjective search, and explicit constant-drive versus return-to-standing windows. Ben’s and ZCode’s earlier window correction is preserved as evidence. This proposal does not declare the recorded measurements invalid.

Earlier examples: NOV25-C-6b0754a0fcef1eea59c5d1ad, NOV25-C-6b0755e416530b6df2d18ec2, NOV24-C-6b05d83af6d52f777e6380f5 (pre-December-1 retrieval; no additional scoring events).

**Three-question check**

Q2, Q3. The paragraph reports numbers and limitations, but those do not supply the missing scientific motivation. The proposed scope decision preserves evidence while avoiding a longer unsupported investigation narrative.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2, Q3 — the advisor explicitly asks to leave this stance-fitting investigation out ("leave the pseudo science out"). The Codex proposal fails Q2 by treating Option A (keep Appendix D `sec:app_ik_overlay`) as an equal default. Repair: make Option B (delete `60-sns.tex:87` and Appendix D `sec:app_ik_overlay`, `tab:ik_absolute_rmse`, `fig:app_gait2392_ik_overlay`, and dependent references) the recommended default unless Ben supplies a justified research question.


No ZCode response to this December 1 item is available in the verified handoff. Pending.

**(d) Approval state**

Awaiting Ben’s approval. Not applied; the live comment remains open. Earlier proposals remain pending. Main-text omission and appendix removal require separate decisions.

Observed-event deduction: -3 (Codex rubric classification). Proposed wording remains unassessed.

---

## 49. Advisor review item 69 — Name the rerouted robot source as an OpenSim model before its filename

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 25 Nov, 1:40 pm, 2026; Overleaf message 6b0755e416530b6df2d18ec2:

> More context needed. First you should state that you developed an OpenSim model of the robot. That is not clear here.

The paragraph opens with a filename and path-editing details instead of first saying that the author developed an OpenSim model of the robot. The advisor explicitly asks for that context.

**(a) Original text**

**Highlighted text:** `I developed \path{gait2392_robotbody.osim} by moving the Gait2392 attachments and intermediate path points to give the BPAs sufficient travel and clearance (Chapter~\ref{ch:torque}) \citep{bolen_bipedal_2019,morrow_optimization_2020}.`

**Comment scope:** The selected opening sentence must identify the robot counterpart as an OpenSim model before its file details.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Relocating the Actuators on the Robot Counterpart (line 89).

Exact live passage, also present in the current local source. Working printed page(s): 141. Source: `chapters/60-sns.tex:91`.

```latex
I developed \path{gait2392_robotbody.osim} by moving the Gait2392 attachments and intermediate path points to give the BPAs sufficient travel and clearance (Chapter~\ref{ch:torque}) \citep{bolen_bipedal_2019,morrow_optimization_2020}. The OpenSim source in Figure~\ref{fig:gait2392_robot_models}\textbf{(A)} has 25 modified right-side routes and retains the original human routes on the left. My preparation script mirrored those routes onto the left before conversion and re-enabled 19 previously disabled right-side muscles, including vastus medialis. The new paths put the muscles at different lengths at the same joint angles. At some poses the original human fiber and tendon parameters could no longer balance their forces. I modified the converter to omit those poses from its fit (Appendix~\ref{sec:app_conversion_repairs}). With its feet off the ground, the model produced repeated stepping-like movements using MuJoCo's biological muscle actuators. Figure~\ref{fig:gait2392_robot_models} shows the source geometry and the mirrored model used by a Simulink controller.
```

**(b) Codex proposed changes**

Replace the first sentence with "I developed an OpenSim model of the robot by relocating the Gait2392 muscle attachments and intermediate path points to provide sufficient BPA travel and clearance (Chapter~\ref{ch:torque}) \citep{bolen_bipedal_2019,morrow_optimization_2020}." Put the filename in Appendix D, where readers need the source for reproduction. Keep the following distinction between the asymmetric OpenSim illustration and the mirrored conversion.

Reader question this revision must answer: What was developed before the attachments were moved?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: NOV20-24, NOV20-21, NOV20-25. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

Q2. Identify the OpenSim robot counterpart and its purpose before the filename and path edits. The proposal supplies that topic sentence without claiming a physical trial.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2. The current proposal correctly identifies the OpenSim robot model before the path edits and moves the filename to Appendix D. Adopt it verbatim: "I developed an OpenSim model of the robot by moving the Gait2392 muscle attachments and intermediate path points to give the BPAs sufficient travel and clearance (Chapter~\ref{ch:torque}) \citep{bolen_bipedal_2019,morrow_optimization_2020}." This gives the reader the missing context before describing the asymmetric routes.


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf.

Scoring: observed-message deduction -2 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 50. Advisor review item 70 — Explain why disabled muscles were re-enabled

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 25 Nov, 1:35 pm, 2026; Overleaf message 6b0754b68c963b50dd749d4e:

> huh? did you talk about this before? why are you talking about it now?

The statement that 19 muscles were re-enabled appears among geometric changes without identifying which configuration required them or why. Whether the re-enabling was necessary or authorized is unresolved; it cannot be justified merely by tying the count to the command test.

**(a) Original text**

**Highlighted text:** `re-enabled 19 previously disabled right-side muscles`

**Comment scope:** The selected re-enabling claim and its justification/authorization, not just its placement. The earlier inferred justification is withdrawn.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Relocating the Actuators on the Robot Counterpart (line 89).

Exact live passage, also present in the current local source. Working printed page(s): 141. Source: `chapters/60-sns.tex:91`.

```latex
I developed \path{gait2392_robotbody.osim} by moving the Gait2392 attachments and intermediate path points to give the BPAs sufficient travel and clearance (Chapter~\ref{ch:torque}) \citep{bolen_bipedal_2019,morrow_optimization_2020}. The OpenSim source in Figure~\ref{fig:gait2392_robot_models}\textbf{(A)} has 25 modified right-side routes and retains the original human routes on the left. My preparation script mirrored those routes onto the left before conversion and re-enabled 19 previously disabled right-side muscles, including vastus medialis. The new paths put the muscles at different lengths at the same joint angles. At some poses the original human fiber and tendon parameters could no longer balance their forces. I modified the converter to omit those poses from its fit (Appendix~\ref{sec:app_conversion_repairs}). With its feet off the ground, the model produced repeated stepping-like movements using MuJoCo's biological muscle actuators. Figure~\ref{fig:gait2392_robot_models} shows the source geometry and the mirrored model used by a Simulink controller.
```

**(b) Codex proposed changes**

Withdraw the previous proposal to explain all 19 re-enabled muscles as necessary for the native-muscle command test. That necessity was not established. Ben states that he did not authorize re-enabling these muscles. The older preparation script unconditionally changes every false appliesForce flag to true, based on its own assumption that the disables were temporary. Preserve the original passage as the record being challenged. Before proposing a manuscript correction, establish why each muscle was disabled, which generated model the pictured trial actually used, and whether the conversion retained those force-enable settings. Do not enable or disable muscles, regenerate models, or rerun trials as part of this prose correction. Mirroring the intended routes and changing muscle force-enable flags are separate operations; authorization for mirroring does not authorize the latter.

Reader question this revision must answer: Which model configuration required those muscles, and which one was commanded?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: NOV20-24, NOV20-21, NOV20-25. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

Q1, Q2. Not answered by the existing record: the script’s blanket re-enabling is not established as a necessary correction or an authorized change. The invented test-specific justification is withdrawn; provenance and impact remain open.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q1, Q2. Evidence resolves provenance: repair_robotbody_muscles.py:107-116 flipped 19 disabled right-side flags to true without Ben's authorization, leaving all 92 actuators in gait2392_robot_cvt3.xml at a 1.0 N placeholder (muscle_flags_and_effects.json:25-52,78). Both pneumatic builders (run_robotbody_bpa.py:71-77; robotbody_opensim_bpa.py:13-22) delete all 92 biological actuators and replace only the 54 routes with unit-gain actuators (0 muscle actuators, 0 non-route actuators; mass and inertia unchanged). Repair: delete the re-enabling clause in chapters/60-sns.tex:91 sentence 3, delete the unverified biological-muscle stepping claim in sentence 7 (robotbody_check/SUMMARY.md:55), and update chapters/95-AppendixD.tex:120 to state that both MuJoCo and OpenSim builders deleted all 92 biological actuators and replaced only the 54 routes.


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Previous Codex rationale withdrawn following Ben’s correction: he did not authorize re-enabling 19 disabled muscles. Model provenance and possible effects remain unresolved. No model, script, manuscript, live comment, or simulation was changed in this correction. No new advisor-score event is added.

Scoring: observed-message deduction -2 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---


**Investigation owner**

ZCode, by Ben’s explicit assignment. Codex will not investigate the effects of enabling the 19 muscles or change the model. ZCode should establish which force-enable flags were used in the pictured diagnostic and reported trials, their effect, and the source-supported manuscript correction. Ben retains the decision on any model or manuscript change.

## 51. Advisor review item 71 — Tie vastus medialis to the actual commanded route

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 25 Nov, 1:35 pm, 2026; Overleaf message 6b0754a0fcef1eea59c5d1ad:

> random fact

The phrase "including vastus medialis" reads as an arbitrary example until the next paragraph reveals that this was the only commanded muscle.

**(a) Original text**

**Highlighted text:** `including vastus medialis`

**Comment scope:** Why the selected muscle is named; this does not authorize enabling a larger group.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Relocating the Actuators on the Robot Counterpart (line 89).

Exact live passage, also present in the current local source. Working printed page(s): 141. Source: `chapters/60-sns.tex:91`.

```latex
I developed \path{gait2392_robotbody.osim} by moving the Gait2392 attachments and intermediate path points to give the BPAs sufficient travel and clearance (Chapter~\ref{ch:torque}) \citep{bolen_bipedal_2019,morrow_optimization_2020}. The OpenSim source in Figure~\ref{fig:gait2392_robot_models}\textbf{(A)} has 25 modified right-side routes and retains the original human routes on the left. My preparation script mirrored those routes onto the left before conversion and re-enabled 19 previously disabled right-side muscles, including vastus medialis. The new paths put the muscles at different lengths at the same joint angles. At some poses the original human fiber and tendon parameters could no longer balance their forces. I modified the converter to omit those poses from its fit (Appendix~\ref{sec:app_conversion_repairs}). With its feet off the ground, the model produced repeated stepping-like movements using MuJoCo's biological muscle actuators. Figure~\ref{fig:gait2392_robot_models} shows the source geometry and the mirrored model used by a Simulink controller.
```

**(b) Codex proposed changes**

Withdraw the previous instruction calling the 19-muscle statement an "author-required fact" and linking it to a need to re-enable the full group. Ben has rejected that attribution. Retain the separate, documented statement that the illustrated trial commanded right vastus medialis only; it does not establish that all 19 muscles needed to be enabled. Resolve the configuration provenance under item 70 before offering replacement wording about the disabled muscles.

Reader question this revision must answer: Why is vastus medialis named here?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: NOV20-24, NOV20-21, NOV20-25. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

Q2. Naming vastus medialis is relevant because it was the commanded route. That fact does not justify enabling all 19 disabled muscles; the former author-required attribution is withdrawn.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2. The current proposal leaves the vastus medialis mention unresolved pending item 70. Because the 19-muscle re-enabling clause is removed in entry 50, "including vastus medialis" should be deleted from chapters/60-sns.tex:91 as well. Vastus medialis is already introduced in the next paragraph (chapters/60-sns.tex:93) in its actual role as the single commanded route in the Simulink-MuJoCo interface test. Deleting the premature mention eliminates the advisor's "random fact" objection without losing any technical information.


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Previous Codex rationale withdrawn following Ben’s correction: he did not authorize re-enabling 19 disabled muscles. Model provenance and possible effects remain unresolved. No model, script, manuscript, live comment, or simulation was changed in this correction. No new advisor-score event is added.

Scoring: observed-message deduction -1 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---


**Investigation owner**

ZCode, by Ben’s explicit assignment. Codex will not investigate the effects of enabling the 19 muscles or change the model. ZCode should establish which force-enable flags were used in the pictured diagnostic and reported trials, their effect, and the source-supported manuscript correction. Ben retains the decision on any model or manuscript change.

## 52. Advisor review item 72 — Replace the unexplained diagnostic label with its purpose and signals

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 25 Nov, 1:36 pm, 2026; Overleaf message 6b0754d8b2151f514f92a5ae:

> huh?

"Native-muscle bridge diagnostic" combines three implementation labels without first stating what the test was meant to establish. The advisor flags the term as unclear.

**(a) Original text**

**Highlighted text:** `native-muscle bridge diagnostic`

**Comment scope:** Meaning and purpose of the selected diagnostic label.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Relocating the Actuators on the Robot Counterpart (line 89).

Exact live passage, also present in the current local source. Working printed page(s): 141. Source: `chapters/60-sns.tex:93`.

```latex
In this native-muscle bridge diagnostic, one SNS-Simscape motor neuron commanded only right vastus medialis through the adapted blockset; the other 91 actuator commands were zero. Injecting current changed its actuator force by up to \qty{0.25}{\newton} relative to the control. The command reached the intended route, and its force returned to Simulink. This test verified command delivery and force readback; it did not close a reflex loop.
```

**(b) Codex proposed changes**

After the relocated preparation sentence in item 70, replace "In this native-muscle bridge diagnostic, one SNS-Simscape motor neuron" with "To test command delivery and force readback between Simulink and MuJoCo, one SNS-Simscape motor neuron". Keep the right-vastus-medialis-only command, 91 zero commands, force result, and no-reflex-loop limitation. The proposed text identifies a test of the software interface; it does not present this as the later pressure-driven BPA model.

Reader question this revision must answer: What crossed the interface, and what did the test establish?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: NOV20-31, NOV20-12, AD-C1. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

Q2, Q3. The proposal states the interface purpose and readouts: command delivery to the chosen muscle and force returned to Simulink. It preserves the result and the absence of a reflex loop.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q1, Q2, Q3. The current proposal leads with redundant "checking" phrasing ("To verify...") that duplicates sentence 4 and drops "native-muscle," blurring the 92-actuator converted file (1.0 N placeholder biological actuators) with the 54-actuator pneumatic robot model. Repair chapters/60-sns.tex:93 sentence 1 to state the model transition and signal path directly: "Before replacing the 92 converted biological actuators (each carrying a \qty{1}{\newton} placeholder) with the 54 pneumatic routes, one SNS-Simscape motor neuron commanded only right vastus medialis through the adapted Simulink--MuJoCo blockset while the other 91 commands remained zero." Trim sentence 4 to "No reflex loop was closed in this open-loop signal test."


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf.

Scoring: observed-message deduction -1 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 53. Advisor review item 73 — Identify the control used for the 0.25 N difference

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 25 Nov, 1:36 pm, 2026; Overleaf message 6b0754fbfcef1eea59c5d1bf:

> what control?

The manuscript reports an increase relative to "the control" without defining the comparison trial. The advisor cannot assess the 0.25 N result from that label.

**(a) Original text**

**Highlighted text:** `control`

**Comment scope:** The selected control condition behind the reported force difference.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Relocating the Actuators on the Robot Counterpart (line 89).

Exact live passage, also present in the current local source. Working printed page(s): 141. Source: `chapters/60-sns.tex:93`.

```latex
In this native-muscle bridge diagnostic, one SNS-Simscape motor neuron commanded only right vastus medialis through the adapted blockset; the other 91 actuator commands were zero. Injecting current changed its actuator force by up to \qty{0.25}{\newton} relative to the control. The command reached the intended route, and its force returned to Simulink. This test verified command delivery and force readback; it did not close a reflex loop.
```

**(b) Codex proposed changes**

Keep the \qty{0.25}{\newton} value pending the paired test record. If the record confirms otherwise identical runs with and without the injected current, replace the result sentence with "Injecting current changed the right vastus medialis actuator force by up to \qty{0.25}{\newton} compared with the same trial without injected current." If the comparator instead changed activation, pose, or solver settings, name that actual condition and the quantities held fixed. The quoted replacement is conditional, not approved or verified; the prior review cites test_robot_bridge.m:37–55, but that script and its paired output have not been located in this capture. Do not manufacture a zero-current control from the word control.

Reader question this revision must answer: What differed between the two force traces, and what remained fixed?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: NOV20-31, NOV20-12, AD-C1. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

Q3. A 0.25 N difference needs a defined comparator and fixed conditions. The proposed sentence is conditional until the paired trial record identifies the actual control.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q3. The current proposal treats the paired bridge log as unlocated and keeps the wording conditional. Both the script and output are in the repository at Figures/60-sns/Components/model_comparisons/test_robot_bridge.m:19,37-45,59-74 and robot_bridge_readback.json.gz: matched 50 ms simulations (ode1, 1 ms step) of gait2392_robot_cvt3.xml comparing InputCurrent=2 (2 nA) against InputCurrent=0 (0 nA, 0 N baseline) with 91 zero commands give delta_force = 0.253 N (~0.25 N) on vas_med_r (1.0 N placeholder). Replace sentence 2 unconditionally: "Over matched \qty{50}{\milli\second} simulations (\qty{1}{\milli\second} fixed step), injecting \qty{2}{\nano\ampere} changed the right vastus medialis force by up to \qty{0.25}{\newton} relative to an otherwise identical \qty{0}{\nano\ampere} run (\qty{0}{\newton} baseline), consistent with its \qty{1}{\newton} placeholder scale."


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf. Source verification is also required before the scientific wording can be finalized.

Scoring: observed-message deduction -2 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 54. Advisor review item 74 — Use the established actuator length term

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 25 Nov, 1:38 pm, 2026; Overleaf message 6b0755632a433d839881f110:

> huh?

The BPA paragraph introduces "sleeve length" without connecting it to the length defined by the actuator force model. The advisor cannot tell which physical dimension enters the force calculation.

**(a) Original text**

**Highlighted text:** `sleeve length`

**Comment scope:** The physical dimension denoted by the selected length term.

**Section context:** Chapter 6 > Moving the Neural and Mechanical Models into MuJoCo (source line 28) > Relocating the Actuators on the Robot Counterpart (line 89).

Exact live passage, also present in the current local source. Working printed page(s): 141. Source: `chapters/60-sns.tex:102`.

```latex
I implemented the Chapter~\ref{ch:muscles} BPA actuator force model in MuJoCo and SNS-Simscape. On the Gait2392 robot counterpart, motor-neuron activity commands pressure at 27 actuator sites per side. Pressure, sleeve length, and the arrangement of BPAs at each site determine the resulting force. Tables~\ref{tab:survey_dofs_sizes} and~\ref{tab:capability_by_site} list the sites and compare baseline and selected torque coverage. Appendix~\ref{sec:app_robotbody_pressure} describes how I transferred the actuator designs to both legs. With the pelvis fixed, raising pressure in the right vastus initially extended the knee, while raising pressure in the short head of biceps femoris initially flexed it. Section~\ref{sec:sns_ground_results} tests the same actuator design under ground loading.
```

**(b) Codex proposed changes**

Replace "Pressure, sleeve length, and the arrangement of BPAs at each site determine the resulting force" with "Pressure, BPA resting length and contraction, and the number and arrangement of BPAs at each site determine the resulting force." Keep the Chapter 3 force-model reference. Code/MuJoCo_SNS/bpa_muscle.py:104 defines resting_length as BPA sleeve resting length; its force calculation at lines 157–185 uses the current musculotendon length to calculate contraction. This distinguishes the fixed design length from the changing length during motion. No parameter or force value changes.

Reader question this revision must answer: Which actuator length enters this force model?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: NOV20-31, NOV20-27, INTRO-T04. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

Q2. The length term must identify the physical quantity used in the force model. The source-backed proposal distinguishes fixed resting length from changing contraction.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2. The current proposal replaces "sleeve length" with the actual physical quantities used in Code/MuJoCo_SNS/bpa_muscle.py:104,157-185, distinguishing fixed resting length from changing contraction. Adopt it as written: "Pressure, BPA resting length and contraction, and the number and arrangement of BPAs at each site determine the resulting force." No parameter or force value changes.


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf.

Scoring: observed-message deduction -1 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 55. Advisor review item 75 — Distinguish the CAD design purpose from the simulation purpose

**Problem description — complete new advisor finding and contextual issue**

Advisor ajh26, 25 Nov, 1:43 pm, 2026; Overleaf message 6b075689fcef1eea59c5d213:

> Isn't the goal of the CAD model to make parts for the robot?

The first sentence assigns the controller-testing goal to the CAD model itself. The advisor points out that the CAD model also serves the physical design and fabrication of the robot.

**(a) Original text**

**Highlighted text:** `The goal of the CAD model`

**Comment scope:** The selected opening phrase assigns a simulation purpose to the CAD design; distinguish those purposes.

**Section context:** Chapter 6 > Building the Mechanical Model from Robot CAD (source line 106).

Exact live passage, also present in the current local source. Working printed page(s): 143. Source: `chapters/60-sns.tex:108`.

```latex
The goal of the CAD model was to take a step toward running a neural controller on the physical robot. Its proportions resemble Gait2392, while its four-bar knees and actuator attachments follow the AARL design. I imported the SOLIDWORKS assembly into MuJoCo and Simscape Multibody so both could use that geometry. In MuJoCo, STL surface meshes describe the rigid parts, and MJCF specifies their mass, inertia, joints, and actuator attachments. Simscape Multibody represents the bodies and joints as Simulink blocks (Chapters~\ref{ch:background} and~\ref{ch:torque}).
```

**(b) Codex proposed changes**

Replace only the first sentence with "I imported the robot's CAD geometry to test a neural controller on a mechanical model with the designed joints and actuator attachments before testing it on the physical robot." Retain the geometry, source software, mass/inertia, and joint-description sentences. This states the purpose of this import without redefining the CAD assembly's design and fabrication role or implying that the simulated test was a physical trial.

Reader question this revision must answer: Why was the CAD geometry imported into a simulator?

Evidence: exact live comment and anchor saved in `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json`; exact current-source match. Earlier examples retrieved using only feedback before November 24: NOV20-32, NOV20-34, NOV20-35. Similarity is an inspection aid, not approval or scientific verification.

**Three-question check**

Q2. The proposed topic sentence explains why CAD geometry was imported for controller tests without assigning that purpose to the CAD assembly’s fabrication role.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2. The current proposal separates the CAD assembly's fabrication purpose from the simulation import purpose, directly answering the advisor's question. Tighten the first sentence to: "I imported the robot's CAD geometry into simulation to test a neural controller on the designed joints and actuator attachments before physical hardware trials." Retain the remaining sentences on proportions, SOLIDWORKS import, and MuJoCo/Simscape representations.


No ZCode proposal for this new advisor comment is present in the verified local handoff. Pending; the Codex proposal above is not attributed to ZCode. Earlier scientific findings remain in their existing review items.

**(d) Approval state**

Awaiting Ben’s approval; proposed wording has not been applied. This advisor comment remains open in Overleaf.

Scoring: observed-message deduction -2 under Ben’s rubric, classified by Codex. The new proposal is unassessed; no advisor acceptance is inferred.

---

## 56. Original review item 15

**Problem description — ZCode’s full original entry**

> **BiW2Lvar+ lineage: 1,025 vs 1,033 cells unbridged; D.3.1 states no size** (printed 164, 291–293, 320) — same gap that leaves Table 6.4 rows 1–2 unanchored. Repair: clauses in D.3.1 and D.6. [neuromechanics reader #7; matches my Table 6.4 investigation]

**(a) Original text**

**Highlighted text:** No advisor selection is attributed to this independent-review benchmark item.

**Comment scope:** The timing claim and its workload/reference conditions.

`chapters/60-sns.tex:293`

```latex
\begin{table}[htbp]
\centering\small
\caption[Elapsed time for a matched Gait2392 trial]{Time to run the same \qty{16}{\second} Gait2392 experiment with the original MuJoCo muscle equations and the 1,025-cell BiW2Lvar+ controller. The feet were off the ground, sensory return was disabled, and the first \qty{0.6}{\second} held the initial pose. The neural updates in the second row are included in the complete trial above them.}
\label{tab:sns_runtime}
\begin{tabularx}{\textwidth}{@{}>{\raggedright\arraybackslash}Xrrr@{}}
\toprule
Timed operation & SNS-Toolbox (s) & Sparse update (s) & Speedup \\
\midrule
Complete trial from program start to exit & 199.624 & 29.284 & $6.82\times$ \\
Neural updates within that trial & 179.079 & 9.780 & $18.31\times$ \\
\bottomrule
\end{tabularx}
\end{table}
```

`chapters/95-AppendixD.tex:507`

```latex
The complete-process timing in Table~\ref{tab:sns_runtime} used the earlier 1,025-cell BiW2Lvar+ controller. Each implementation ran one \qty{16}{\second} trial with the feet off the ground and sensory return disabled, including \qty{0.6}{\second} of held-pose preparation and \qty{15.4}{\second} on the physics clock. All 45 recorded numerical arrays and the compiled-model hash agreed.
```

`chapters/95-AppendixD.tex:509`

```latex
A separate benchmark using the original MuJoCo muscles and a 1,033-cell configuration included a balance pathway responsive to center-of-mass motion and Renshaw cells that return inhibition to motor pools. A compact update reused working arrays and calculated ionic current only for channels with nonzero conductance. After 1,200 state-agreement steps per controller family, three blocks of 3,000 neural updates gave median times of \qty{0.895}{\second} for sparse and \qty{0.555}{\second} for compact execution, a $1.61\times$ speedup. A separate pair of \qty{16}{\second} stepping evaluations enabled ground contact and pelvic support (physical stage~4 in Table~\ref{tab:sns_curriculum}). Including mechanics, recording, and scoring, the elapsed time fell from \qty{92.94}{\second} to \qty{91.52}{\second}, a $1.016\times$ speedup. This timer excluded process startup, setup, and final file writing. With the revised equations for the four thigh muscles, the two ways of calculating neural updates again produced identical states, muscle forces, and sensor histories in matched trials with the feet off the ground and in ground contact. The quoted timings come from the original benchmark. The compact update preserves summation order. Networks with spiking or electrical synapses use their existing backends.
```

**(b) Codex proposed changes — unapproved editorial recommendation**

Withdraw the earlier proposed D.3.1 cell-count bridge and the additional D.6 lineage explanation. A difference between 1,025 and 1,033 cells does not, by itself, justify adding text or retaining both benchmark accounts. Ben has not ruled on their inclusion.

Proposed action: add no cell-count explanation solely to reconcile the two numbers. Evaluate the existing timing passages for their practical result. Table 6.4’s measured complete-trial speedup can answer why the faster implementation matters. The second benchmark may be useful as a short limit on that benefit: faster neural updates produced little change in the timed evaluation. If that limit earns space, the following is a candidate replacement for the long second Appendix D paragraph; it is not approved or applied:

```latex
In a separate ground-contact benchmark, compact neural updates were $1.61\times$ faster than sparse updates, but the timed evaluation improved by only $1.016\times$.
```

ZCode should assess whether that sentence adds a useful limitation or should also be omitted. Retention, shortening, and omission remain open choices for Ben. Preserving the underlying experiment records does not require retaining both descriptions in the dissertation.

**Three-question check**

Q1: The saved agreement checks do not establish that a correction was necessary, so a narrative about checking does not justify extra prose by itself.

Q2: The relevant question is whether the implementation reduces the cost of repeated controller trials. A neuron-count distinction alone does not explain that benefit. The measured complete-trial speedup is more directly relevant.

Q3: If retained, the timing measurements should demonstrate the claimed practical gain or its limit. The second result’s small evaluation-time improvement may warrant one short sentence, rather than a configuration-history paragraph. Whether even that sentence is useful remains an editorial judgment, not a requirement.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q1, Q2, Q3 — D.6 reports passing agreement checks with no post-test correction (Q1, Q3) and leaves unexplained why the 1.016x ceiling matters (Q2). Codex's candidate sentence trims the second paragraph, but leaves the first paragraph's agreement-check sentence at 95-AppendixD.tex:507 and omits the practical takeaway. Repair: cut "All 45 recorded numerical arrays and the compiled-model hash agreed" from 95-AppendixD.tex:507; if retaining the second benchmark, add why it matters ("showing that mechanics, rather than neural updates, limited full-trial runtime"); add no cell-count bridge unless Ben keeps both benchmarks. Evidence: D:/temp/zcode_dissertation_review/session_20261122/RUN_MANIFEST.md (Sim 4) anchors Table 6.4 rows 3-4 to NeuroAcceleration_20261104 (92.944/91.516 s; 0.895/0.555 s) and confirms the 1,025-cell bundle for rows 1-2 is absent on easteregg2.


ZCode’s exact proposed repair:

> clauses in D.3.1 and D.6. [neuromechanics reader #7; matches my Table 6.4 investigation]

**(d) Approval state**

Unapproved. Ben has not required both benchmark descriptions, a cell-count bridge, or separate manuscript treatment. The earlier requirement-like Codex wording is withdrawn. The importance and amount of performance detail remain open for author judgment; no manuscript change was made in this correction.

**Codex/ZCode editorial difference**

ZCode’s original finding proposes adding clauses in D.3.1 and D.6. Codex no longer recommends adding those clauses merely because the cell counts differ. The current Codex proposal is to assess the useful performance result and, if justified, shorten the secondary account. Neither reviewer’s recommendation is an author ruling.

**Recovered evidence — not a retention instruction**

RUN_MANIFEST.md and CHECKPOINT.md say ZCode did not locate the first benchmark bundle on easteregg2. The earlier EB475WS4 review records a delivered Timing bundle. These are statements about available evidence. They do not establish that both benchmarks or their cell counts must appear in the dissertation. No new timing was measured.

---

## 57. Original review item 34

**Problem description — ZCode’s full original entry**

> "Future researchers can…" anaphora in §7.2.4. [advisor reader F10]

**(a) Original text**

`chapters/70-overall.tex:77`

```latex
\subsubsection{Future Work}\label{sec:fw_pipeline}\label{sec:fw_cpg}
```

`chapters/70-overall.tex:23`

```latex
\subsubsection{Future Work}\label{sec:fw_bpa}

For a new actuator, free contraction at the reference pressure, $\varepsilon_{620}$, still has to be measured. The \qty{20}{\mm} specimens came from one batch. Testing several resting lengths within each batch and repeating the series across the \qtylist{10;20;40}{\mm} sizes would distinguish a length trend from manufacturing variation.

One explanation for the resting-length effect concerns the shape of the pressurized tube. Near each end fitting the outer diameter remains close to its uninflated value. It increases through a transition region to the nominal inflated diameter in the central span (Figure~\ref{fig:bpa_construction}\textbf{(A)}). If the transition occupies a similar axial length at a given pressure, a shorter actuator has a smaller fraction of its wall operating as a uniform cylinder. The physical end cap raises a different question. Measuring relative displacement across Onyx and aluminum caps under matched tensile loads, with the actuator pressurized and unpressurized, would isolate the contribution of cap and attachment compliance. An axial profile of tube diameter is needed to test the transition-region explanation.

Can deformation near the fittings account for the difference in isometric force between short and long actuators? Future researchers can test this explanation with a geometrically nonlinear finite-element model. Festo identifies the rubber wall as the pressure seal and the aramid fibers as the reinforcement in its DMSP actuators \citep[p.~2]{festo_2026}. A Festo patent describes two concentric fiber layers wound in opposite directions and identifies rubber as a material that can separate them \citep[Figs.~2--4]{bergemann_actuating_2002}. The exploded view in Figure~\ref{fig:bpa_exploded_wall}\textbf{(C)} illustrates how these layers can be represented in a finite-element model. In the proposed model, nearly incompressible hyperelastic rubber fills the space between the two helical aramid layers. Each layer is represented by tension-only truss elements embedded in the rubber at its measured winding angle. A curved membrane can represent the taut central span when bending is negligible. A thin shell adds bending where curvature varies over distances large compared with wall thickness. A thick shell can represent transverse shear in a shorter transition, while mixed displacement--pressure solids through the thickness are appropriate where the fitting compresses the rubber or produces local contact stress. A flat plate would discard the circumferential load path. Researchers can embed the fibers where they are bonded to the rubber and use measured frictional contact at a mechanically clamped interface that can slip. Sectioning a specimen and marking the wall relative to the fitting would distinguish bonded regions from sliding surfaces. Pressure would follow the deforming inner wall, with the closed-end pressure resultant included once, as the tube expands and the fiber angles change.

\begin{figure}[H]
\centering
\includegraphics[width=14cm]{bpa_construction.pdf}\par\smallskip
\includegraphics[width=14cm]{bpa_loading_conditions.pdf}
\caption[BPA end deformation, proposed tests, and exploded wall model]{Proposed investigation of the end effect. \textbf{(A)} The fittings constrain the local diameter while the central span expands. The profiles show the geometric hypothesis. \textbf{(B)} An axial guide permits free or loaded shortening, while locking the guide gives an isometric force test. Diameter and fitting separation distinguish wall deformation from fitting motion.}
\label{fig:bpa_construction}
\end{figure}

Future researchers can prescribe the same measured gauge-pressure ramp from zero to \qty{500}{\kPa} for two quasi-static tests, fixing the upper fitting in both. For free contraction the lower fitting would translate along the axis with its fixture weight counterbalanced. For loaded contraction it would lift a known suspended mass with axial load $mg$, including the moving fixture in $m$. At each pressure plateau they can measure fitting separation, the diameter profile along the tube, and axial force at the fixed support. A third test would hold fitting separation fixed and measure the change in reaction with pressure. Agreement in the axial profile and the held-length force across resting lengths would test the end-effect hypothesis directly. Dynamic loading would then address a separate question about pressure response and hysteresis \citep{elzein_pressure_2025}. Appendix~\ref{app:muscle_calcs} gives the biological-muscle formulations used for comparison \citep{thelen_adjustment_2003,millard_flexing_2013}.

\begin{figure}[H]
\ContinuedFloat
\centering
\includegraphics[trim=0 0 0 20bp,clip,width=\textwidth]{bpa_exploded_cutaway.pdf}
\caption[]{\textit{Continued.} \textbf{(C)} Exploded longitudinal half-section illustrating the proposed BPA wall model. The fixed fitting constrains the end. The separated surfaces identify the rubber wall and the two oppositely wound aramid fiber families.}
\label{fig:bpa_exploded_wall}
\end{figure}

\subsection{Joint Design Factors}

On the biomimetic knee, the original rigid-body model overpredicted the torque from the extensor route (Chapter~\ref{ch:torque}). I accounted for length offsets, compliance in the loaded force path, and the loss of usable BPA length where it wraps. The fitted stiffness pair includes the compliance of the fixtures and the loading connection. I used the torque model with these design factors to size two routes and tested them on the knee. At the sampled angles, the flexor met or exceeded the isometric torque magnitude of the Gait2392 biceps femoris short head, and the extensor met or exceeded that of the vastus medialis. These tests extend earlier work on geometric attachment placement \citep{bolen_bipedal_2019,bolen_determination_2019,morrow_optimization_2020} by checking the torque each route delivers under load.

\subsubsection{Future Work}\label{sec:fw_routing}

In a pulley-assisted BPA route, a fixed pulley redirects tendon tension. A multi-part tackle also changes the relation between actuator travel and insertion force and needs space for the moving pulleys (Appendix~\ref{sec:app_routing_extensions}). A cam or artificial patella can change the moment arm as the knee flexes. To test that design, researchers can measure knee-axis torque and tendon tension on both sides of the contact across a knee-angle sweep. Recording the angles at which the tendon engages and leaves the cam would show where any discrepancy from the predicted torque occurs.

Isometric tests establish torque capacity at zero angular velocity. To determine when that capacity can do work, future researchers can measure knee torque $\tau$ and angular velocity $\omega$ on the same time base and about the same signed axis. Their product $P=\tau\omega$, in watts, is the instantaneous mechanical power delivered by the knee to the external load. Positive power indicates energy delivery and negative power indicates absorption. Its timing and magnitude distinguish a knee that supplies energy during extension from one that resists motion to absorb a landing load. A biomechanist can compare these phases with joint-power profiles, and a robot designer can size the actuator for both propulsion and controlled deceleration. A dynamometer on the test stand could drive flexion and extension at prescribed speeds or impose a resisting torque while the BPA moves the knee. An encoder and a joint-axis torque transducer would supply synchronized velocity and torque. Recording actuator pressure and calibrating fixture inertia, friction, and loading-connection compliance would help distinguish pneumatic delay and load--unload hysteresis from losses in the rig.

\subsection{Sensory Afferent Database}

The SADb links sensory pathways to the experiments in which they were observed. For example, the two pathway labels in the McCrea record lead to the same nerve stimulus producing opposite responses under different conditions (Section~\ref{sec:sadb_worked_rule}). A researcher choosing feedback for an extensor controller can recover the stimulus and locomotor state associated with each sign before assigning that connection in a model.

\subsubsection{Future Work}\label{sec:fw_database}

The monthly literature watch supplies candidates for curation (Section~\ref{sec:sadb_methods}). Linking each reported response directly to the stimulus, experimental conditions, and locomotor phase would make it easier to compare papers that use the same pathway name. The Bubble map already distinguishes citation communities by color. Grouping papers from each community spatially would give readers another way to find related studies.

Future researchers can revisit large language models for classification as the tools improve. In our earlier evaluation, finding related papers was more successful than assigning them to the right categories \citep{bolen_using_2024}. A model could propose a pathway label and identify the passage that supports it. A researcher would read the experiment and approve, correct, or reject the label before it enters SADb. \citet{chomsky_false_promise_2023} distinguish predicting plausible text from explaining why a conclusion follows. In the McCrea example, the words \emph{Ib disynaptic excitation} alone do not tell a curator which fibers were stimulated. Comparing suggested labels with independently curated records, and measuring the time required to check them, would show whether newer models help with that work.

\subsection{SNS Tools and Neuromechanical Experiments}

For an earlier course project, I built a neuromechanical model in AnimatLab and worked with Morrow to couple the Deng circuit to the Li walker and tune it by hand. With the model held above the ground, its legs performed stepping-like movements. It fell when its feet met the ground and it was released. I developed the tools in Chapter~\ref{ch:sns} to trace the consequences of a controller or mechanical change from neural activity to muscle force and joint motion. In the graphical editor, a circuit that excited a biological knee extensor and inhibited its antagonist extended the knee. A second circuit changed the pressure in two pneumatic actuators to resist a load at the elbow. In the W2L robot model, the feet contacted the ground while a virtual harness applied an upward force to the body. Removing contact and pooled extensor-force feedback together with their associated spinal connections disrupted heel-strike timing even though the body continued forward. Recording both contact and movement exposed the coordination deficit.

The human-model drive experiment tested a different dependence. With virtual springs and dampers stabilizing its pelvis, the human model continued to step in place after the supplementary left and right hand-drive channels were set to zero. The shared descending drive remained active. A separate W2L robot model progressed with reduced supplementary drive under its harness (Section~\ref{sec:sns_controller_comparison}). These tests identify which command was removed and what mechanical support the remaining controller had to work against.

In the human model, rectus femoris and the short head of biceps femoris each contributed to the height of the foot during swing. Changing the force equations for either pair reduced left-foot clearance. With both pairs changed, the toes reached only \qty{6.7}{\milli\meter} above the ground during left swing. Retuning the connections that recruit the leg muscles restored bilateral clearance with the same virtual harness settings (Appendix~\ref{sec:app_muscle_clearance}). This experiment shows why a controller tuned on one set of muscle equations needs to be retested when its mechanical model changes.

\subsubsection{Future Work}\label{sec:fw_pipeline}\label{sec:fw_cpg}

Future researchers can test whether particular sensory inputs contribute to the extra bursts in the third pattern-formation channel during movement. The six-synergy trial with both feet held clear of the ground recorded the extra bursts and the joint motion at their onset. Replaying the same recorded motion while changing one sensory pathway at a time can distinguish the effect of that pathway from the accompanying change in knee angle. The layer-specific stimuli already tested in a reduced circuit can then be applied to the six-synergy controller under load. Stimulating the rhythm generator, a pattern-formation channel, or a motor neuron in separate trials can distinguish a reset of the rhythm from a missing motor burst with preserved phase (Section~\ref{sec:app_layer_stimulus}). Published responses provide a reference for those interventions \citep{selionov_tonic_2009,rybak_modelling_2006,markin_afferent_2010,shevtsova_modeling_2016}.

Future researchers can test whether the retuned controller preserves foot clearance with less upward force from the pelvic harness or at a different cadence. Changing tendon compliance and the active force--velocity relation separately would identify which feature of the muscle model changes swing clearance. Because the stance fractions changed with trial duration, future fits could score several intervals of sustained stepping before testing the selected settings against walking recordings from other people (Appendix~\ref{sec:app_ik_overlay}).

In the Gait2392 robot counterpart the feet alternately accepted load, but the knees remained deeply flexed. The controller commanded little pressure at the right vastus even when its predicted force capacity was high. Future researchers can vary its stance-phase recruitment and measure the effect on knee extension at the same harness lift. On the physical robot, synchronized measurements of BPA pressure, actuator force, and knee angle during a step would test whether the simulated actuators supply the force required by the controller.

Future researchers can develop an application that links a connectome drawing to the controller used in a simulation. A researcher could select a sensory connection in the drawing, change its strength in the controller, and rerun a saved experiment with the same mechanical model, stimulus, and support. Reproducing the result of the same change made directly in the controller would test that the application updated the intended synapse.
```

**(b) Codex proposed changes**

In §7.2.4 Future Work, replace “Future researchers can test whether particular sensory inputs contribute to the extra bursts in the third pattern-formation channel during movement.” with “The extra bursts in the third pattern-formation channel can be investigated by changing individual sensory inputs during movement.” Replace “Future researchers can test whether the retuned controller preserves foot clearance with less upward force from the pelvic harness or at a different cadence.” with “A further test would measure whether the retuned controller preserves foot clearance with less upward force from the pelvic harness or at a different cadence.” Replace “Future researchers can vary its stance-phase recruitment and measure the effect on knee extension at the same harness lift.” with “Varying right-vastus stance-phase recruitment at the same harness lift would test its effect on knee extension.” Replace “Future researchers can develop an application that links a connectome drawing to the controller used in a simulation.” with “A connectome-editing application could link the drawing to the controller used in a simulation.” Retain the subsequent controls, measurements, and citations.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2, Q3 — Four repeated "Future researchers can..." openings read like a list of generic checks rather than concrete, motivated experiments. Codex's first three rewrites name an independent variable and measured outcome, passing Q2 and Q3, but the fourth ("A connectome-editing application could link the drawing...") still ends on a check-only verification sentence ("Reproducing the result... would test that the application updated the intended synapse") without stating why the tool matters. Repair: adopt Codex's first three opening rewrites; revise the fourth paragraph to state its practical purpose (testing alternate sensory connections on a fixed mechanical model without hand-editing code) and delete the final verification-check sentence.


ZCode did not supply an exact replacement sentence for this numbered item. Its complete proposed action or flag, without abbreviation, is:

> "Future researchers can…" anaphora in §7.2.4. [advisor reader F10]

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

The proposed future experiment should name its independent variable and measured outcome. Replace the vague anaphora with that concrete experiment only; a general statement that future researchers can check the work is unnecessary.

---



## 58. Original review item 36

**Problem description — ZCode’s full original entry**

> Claim-strength consistency "met or exceeded" vs "exceeded" (Ch4/7 vs Ch8/abstract). [advisor reader F6]

**(a) Original text**

`chapters/80-conclusion.tex:8`

```latex
At the joint level (Chapter~\ref{ch:torque}), the BPA model was combined with design factors for effective length, series compliance, and actuator bending. Identification on the pinned knee improved torque prediction, and the shared design factors also improved predictions on the biomimetic four-bar knee. The improved model supports route redesign: the optimized two-BPA flexor and cam-extensor configurations are predicted to meet their human-scaled torque targets across the design range. In the isometric tests, the redesigned flexor and cam-assisted extensor exceeded their respective human-muscle reference torques at the measured knee angles. Agreement with the pressure-specific predictions varied with knee angle.
```

**(b) Codex proposed changes**

Retain “met or exceeded” for the general acceptance requirement and “exceeded” for the particular physical samples with strictly positive margins. Preserve explicit measured-angle and recorded-pressure scope. Apply the two paragraph choices Ben just made; do not alter the finalized abstract merely to make every verb identical.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q3 — Claim strength should match the discrete measurement data directly. Codex's proposal passes Q3 and obeys Ben's ruling to leave the finalized abstract unchanged, keeping "met or exceeded" for the design requirement and "exceeded" for the discrete physical tests with recorded-pressure scope. No change is warranted beyond keeping the measured-angle and recorded-pressure scope explicit. Evidence: D:/temp/zcode_dissertation_review/session_20261122/FINAL_REPORT_20261122.md (section 3, item 3) confirms strictly positive measured margins (0.24 to 3.52 N m extensor; 0.42 to 17.0 N m flexor), and D:/temp/zcode_dissertation_review/session_20261122/matlab_replay/SUMMARY.md confirms positive design margins (+5.01% flexor; +39.77% cam extensor).


ZCode did not supply an exact replacement sentence for this numbered item. Its complete proposed action or flag, without abbreviation, is:

> Claim-strength consistency "met or exceeded" vs "exceeded" (Ch4/7 vs Ch8/abstract). [advisor reader F6]

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

Use the strength supported by the discrete measurements. Separate the continuous 620 kPa design prediction from recorded-pressure tests, including the five flexor points above the ceiling. Avoid another paragraph asserting that the work was checked.

---



## 59. Original review item 38

**Problem description — ZCode’s full original entry**

> Severin 1967 bib entry opens lowercase; archived ZIP `thesis.bib` lags the live bib. [neuromechanics reader #11]

**(a) Original text**

`thesis.bib:1978`

```latex
@article{severin_1967,
	author = {Severin, F. V. and Orlovsky, G. N. and Shik, M. L.},
	title = {[Work of muscle receptors during controlled locomotion]},
	journal = {Biofizika},
	volume = {12},
	number = {3},
	pages = {502--511},
	year = {1967},
	note = {In Russian. English translation in \emph{Biophysics}, 12, 575--586.},
}
```

**(b) Codex proposed changes**

ZCode’s capitalization concern is corroborated in the rendered live bibliography (printed p.199), where the entry begins “[work of muscle receptors during controlled locomotion]”, despite uppercase W in the source. Proposed exact field replacement: title = {[Work of muscle receptors during controlled locomotion]} → title = {[{W}ork of muscle receptors during controlled locomotion]}. Protect the W from bibliography-style sentence casing, then verify the rendered entry. Do not overwrite the archived ZIP to make it match newer work. This bibliography repair is proposed only, not applied.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: none — Bibliography capitalization and publisher-record metadata accuracy, not Q1-Q3 testing prose. Codex's `{W}` brace repair for `severin_1967` (still unbraced at Final/thesis.bib:1989) is sound, and do not overwrite archived ZIPs. Evidence on disk completes Codex's pending reconciliation: comparing Final/thesis.bib against D:/temp/zcode_dissertation_review/session_20261122/BIBLIOGRAPHY_FINDINGS_20261124.md shows 21 of the 27 flagged entries (25 discrepancies plus 2 unresolved DOIs) are already fixed, leaving exactly 6 unfixed entries: `hunt_development_2017` (vol `11`), `winters1990` (pp `69--93`), `morton_cerebellar_2006` (DOI `10.1523/JNEUROSCI.2622-06.2006`), `audet_mads_2006` (vol `17`, pp `188--217`), `ha_learning_2025` (`future perspectives`), and `arreguit_farms_2023` (`Jonathan`; `Shravan`). Apply byte-safely in UTF-8 Python.


ZCode did not supply an exact replacement sentence for this numbered item. Its complete proposed action or flag, without abbreviation, is:

> Severin 1967 bib entry opens lowercase; archived ZIP `thesis.bib` lags the live bib. [neuromechanics reader #11]

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

This is bibliography rendering, not model validation. Protect the proper title capitalization only after matching the primary record and the actual printed output. A capital in the .bib source alone does not establish what BibTeX prints.

---


**Incoming-update reconciliation:** The new bibliography findings must be compared against the current file. Cofer’s DOI is already 10.1016/j.jneumeth.2010.01.005; Hilts already has the analogous-classical-controller title; Nourse already identifies Drosophila; Li already identifies walking of a bipedal model; Martens and Ugurlu also have corrected identity fields. The prior bibliography_edits.json records primary-source repairs. This does not establish that all 25 newly reported entries are resolved: the full November 24 findings table is not locally available.

## 60. Original review item 22

**Problem description — ZCode’s full original entry**

> "Suspended" residual in App B (printed 228/230) — the one air-trial word not saying what carried weight. [neuromechanics reader #5]

**(a) Original text**

`chapters/93-AppendixB.tex:141`

```latex
The spiking controller retained the original connections and their signs across three gain settings. It reproduced alternating bursts under tonic drive, but the rhythm ran more slowly and the suspended legs moved at a different cadence. Table~\ref{tab:app_spk_gates} separates the wiring, neural-response, and mechanical tests. Appendix~\ref{app:simulation_verification}, Section~\ref{sec:spiking_methods}, gives the paired test conditions. The scripts and results are archived in the reports folder (\nolinkurl{tools/}, \nolinkurl{logs/}, and the \texttt{json} files).
```

**(b) Codex proposed changes**

Replace “the suspended legs moved at a different cadence” with “the legs moved at a different cadence with their feet held off the ground by the pelvic support.” Retain the paired trial’s spring/damper specifications in the methods; this phrase does not claim unsupported balance.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2 — Saying "suspended" obscures what carried the body's weight and prevents a reader from judging whether the trial tested balance or leg cadence alone. Codex's proposal fixes the prose at 93-AppendixB.tex:141, but fails Q2 by leaving "Suspended model" unchanged in Table B4 row 7 (93-AppendixB.tex:154) immediately below it. Repair: adopt Codex's replacement at 93-AppendixB.tex:141 ("with their feet held off the ground by the pelvic support") and rename Table B4 row 7 from "Suspended model" to "Pelvis-supported air model" (or retire the row if Ben selects Option 1 in Entry 63).


ZCode did not supply an exact replacement sentence for this numbered item. Its complete proposed action or flag, without abbreviation, is:

> "Suspended" residual in App B (printed 228/230) — the one air-trial word not saying what carried weight. [neuromechanics reader #5]

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

The support condition determines whether the trial demonstrates balance. Replace the ambiguous support word with the actual prescribed pelvis/body support from that configuration. Do not add a claim of independent support.

---



## 61. Original review item 20

**Problem description — ZCode’s full original entry**

> **Table B4 connection-count spread (7,430 vs 1,186/7,908/7,762) unexplained** — the conditional-topology rule (cells built only when gain > 0) is stated nowhere though D.4.3's 35-zeroed-parameter deletion depends on it. [neuromechanics reader #9]

**(a) Original text**

`chapters/93-AppendixB.tex:143`

```latex
\begin{sidewaystable}
\caption{Tests of the spiking controller. A split outcome means that only some criteria were met. The period and joint-angle measurements show where the two signaling methods differed.}
\label{tab:app_spk_gates}
\begin{tabular}{@{}>{\raggedright\arraybackslash}p{0.16\linewidth}>{\raggedright\arraybackslash}p{0.10\linewidth}p{0.62\linewidth}@{}}
\toprule
\textbf{Test} & \textbf{Outcome} & \textbf{Observed response} \\
\midrule
Software compilation & Pass & The simulation, calibration stages, parameter definitions, and network builder compiled. \\
Network size & Pass & The original controller retained 410 neurons, 376 inputs, and 1,186 connections. The tested variant contained 888 neurons, 382 inputs, and 7,430 connections. \\
Nonspiking reference & Pass & All three configurations reproduced their original numerical outputs exactly. \\
Connections and signs & Pass & Directed connections and their signs matched with conditional pathways off, with those pathways enabled, and with joint-level PF enabled ($1{,}186$ / $7{,}908$ / $7{,}762$). Inputs and motor-neuron maps matched. The spiking network added 12 / 12 / 16 readout taps. \\
Constant-drive rhythm & Split & The extensor and flexor rhythm generators alternated. They fired at \qty{4.9}{\hertz} and \qty{3.2}{\hertz} per leg, respectively, with a voltage swing of \qty{5.13}{\mV} in every window. The spiking period of \qty{0.621}{\second} exceeded the nonspiking period of \qty{0.399}{\second} by 55.6\,\%, outside the 20\,\% tolerance. \\
Parameter sensitivity & Pass & Oscillation persisted in every trial when each parameter was varied by \qty{1}{\percent}. The minimum final swing was \qty{4.58}{\mV} (margin $0.89\times$). \\
Suspended model & Cadence differed & Both models moved. The spiking model produced 53 envelope rises. Knee excursions were \ang{106.0} and \ang{117.9}, hip excursions were \ang{50.4} and \ang{71.1}, and periods were \qty{0.215}{\second} and \qty{2.108}{\second} for spiking and nonspiking control, respectively. \\
Untuned ground evaluation & Bilateral cycles & With its pelvis steadied by a virtual harness, the spiking model remained upright and completed repeated cycles on both legs. The matched nonspiking controller reproduced the reference motion more closely. Table~\ref{tab:spike_ground} gives the cycle counts, knee angles, and kinematic scores for the two controllers. \\
Simulink examples & Pass & All archived demonstrations and unit tests reproduced their original results with the spiking blocks in the library (two-neuron test \qty{6.07e-04}{\mV}). \\
AnimatLab reference & Pass & Five baseline simulations completed without errors, with periods and antiphase reproducing the records (\qty{0.443}{\second}, \qty{0.462}{\second}, \qty{1.305}{\second}). \\
\bottomrule
\end{tabular}
\end{sidewaystable}
```

**(b) Codex proposed changes**

Add after Table B4: “Connection counts describe the compiled configuration used for each test. The controller variants differ in retained pathways, and conditional populations are built only when their enabling gain is positive. Counts must therefore be compared for the same saved parameter configuration.” Do not attribute each numerical difference to a particular pathway until the individual configuration census is checked.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2, Q3 — Table B4 presents unexplained connection counts inside a list of check-only "Pass" rows (Q3) without showing why conditional topology matters for interpreting pathway deletions (Q2). Codex's proposed note states the positive-gain build rule, but fails Q2 by not linking it to Appendix D.4.3's zero-gain deletions and fails Q3 by retaining check-only rows such as "Software compilation." Repair: tighten Codex's note after Table B4 to two sentences stating that conditional populations are built only when their enabling gain is positive, so zeroing a gain in Appendix D.4.3 removes those cells and synapses from the compiled network rather than leaving silent nodes; drop Table B4's "Software compilation" pass row.


ZCode did not supply an exact replacement sentence for this numbered item. Its complete proposed action or flag, without abbreviation, is:

> **Table B4 connection-count spread (7,430 vs 1,186/7,908/7,762) unexplained** — the conditional-topology rule (cells built only when gain > 0) is stated nowhere though D.4.3's 35-zeroed-parameter deletion depends on it. [neuromechanics reader #9]

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

Conditional construction changes the physical interpretation of a pathway deletion: zero gain can omit cells and links. State the construction rule beside the configuration ledger and use configuration-specific connection counts. A generic claim that topology was checked adds nothing.

---



## 62. Original review item 25

**Problem description — ZCode’s full original entry**

> syn6 census (794 cells) missing from the variant ledger. [neuromechanics reader #8]

**(a) Original text**

`chapters/93-AppendixB.tex:143`

```latex
\begin{sidewaystable}
\caption{Tests of the spiking controller. A split outcome means that only some criteria were met. The period and joint-angle measurements show where the two signaling methods differed.}
\label{tab:app_spk_gates}
\begin{tabular}{@{}>{\raggedright\arraybackslash}p{0.16\linewidth}>{\raggedright\arraybackslash}p{0.10\linewidth}p{0.62\linewidth}@{}}
\toprule
\textbf{Test} & \textbf{Outcome} & \textbf{Observed response} \\
\midrule
Software compilation & Pass & The simulation, calibration stages, parameter definitions, and network builder compiled. \\
Network size & Pass & The original controller retained 410 neurons, 376 inputs, and 1,186 connections. The tested variant contained 888 neurons, 382 inputs, and 7,430 connections. \\
Nonspiking reference & Pass & All three configurations reproduced their original numerical outputs exactly. \\
Connections and signs & Pass & Directed connections and their signs matched with conditional pathways off, with those pathways enabled, and with joint-level PF enabled ($1{,}186$ / $7{,}908$ / $7{,}762$). Inputs and motor-neuron maps matched. The spiking network added 12 / 12 / 16 readout taps. \\
Constant-drive rhythm & Split & The extensor and flexor rhythm generators alternated. They fired at \qty{4.9}{\hertz} and \qty{3.2}{\hertz} per leg, respectively, with a voltage swing of \qty{5.13}{\mV} in every window. The spiking period of \qty{0.621}{\second} exceeded the nonspiking period of \qty{0.399}{\second} by 55.6\,\%, outside the 20\,\% tolerance. \\
Parameter sensitivity & Pass & Oscillation persisted in every trial when each parameter was varied by \qty{1}{\percent}. The minimum final swing was \qty{4.58}{\mV} (margin $0.89\times$). \\
Suspended model & Cadence differed & Both models moved. The spiking model produced 53 envelope rises. Knee excursions were \ang{106.0} and \ang{117.9}, hip excursions were \ang{50.4} and \ang{71.1}, and periods were \qty{0.215}{\second} and \qty{2.108}{\second} for spiking and nonspiking control, respectively. \\
Untuned ground evaluation & Bilateral cycles & With its pelvis steadied by a virtual harness, the spiking model remained upright and completed repeated cycles on both legs. The matched nonspiking controller reproduced the reference motion more closely. Table~\ref{tab:spike_ground} gives the cycle counts, knee angles, and kinematic scores for the two controllers. \\
Simulink examples & Pass & All archived demonstrations and unit tests reproduced their original results with the spiking blocks in the library (two-neuron test \qty{6.07e-04}{\mV}). \\
AnimatLab reference & Pass & Five baseline simulations completed without errors, with periods and antiphase reproducing the records (\qty{0.443}{\second}, \qty{0.462}{\second}, \qty{1.305}{\second}). \\
\bottomrule
\end{tabular}
\end{sidewaystable}
```

**(b) Codex proposed changes**

Add an entry “syn6 — six PF channels per leg; 794 neurons in the documented production configuration.” Keep its saved configuration identifier with that entry. Do not substitute 794 for the sizes of later modified, spiking, or conditionally compiled variants.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q3 — Readers need the exact census of every evaluated controller in the data ledger rather than inferring sizes across chapters. Codex's proposal fails Q3 on placement and completeness: Entry 62 quotes Table B4 (spiking tests, 93-AppendixB.tex:143), which is not the controller-variant ledger, and Codex lists only neuron count. Repair: add one row for `syn6` (794 neurons, 382 inputs, 3,033 connections; six PF channels per leg, with its saved configuration identifier) to the Chapter 6 / Appendix D variant ledger rather than Table B4. Evidence: AGENTS.md (spinal production configs) and D:/temp/zcode_dissertation_review/session_20261122/FINAL_REPORT_20261122.md (section 3, item 25).


ZCode did not supply an exact replacement sentence for this numbered item. Its complete proposed action or flag, without abbreviation, is:

> syn6 census (794 cells) missing from the variant ledger. [neuromechanics reader #8]

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

The variant ledger should identify the network used in the result. Add the saved syn6 census as a ledger entry rather than a new explanatory paragraph.

---



## 63. Original review item 46

**Problem description — incoming review**

The October spiking mirror fails period/cadence agreement on the reported large-network comparisons. The November construction matches a standing/slow-rhythm fixture but cannot currently build the dissertation’s walking controllers. The recovered summary also says its successful burst detector is not yet accepted.

**(a) Original text**

Current working source: `Final/chapters/93-AppendixB.tex:154`

```latex
\begin{sidewaystable}
\caption{Tests of the spiking controller. A split outcome means that only some criteria were met. The period and joint-angle measurements show where the two signaling methods differed.}
\label{tab:app_spk_gates}
\begin{tabular}{@{}>{\raggedright\arraybackslash}p{0.16\linewidth}>{\raggedright\arraybackslash}p{0.10\linewidth}p{0.62\linewidth}@{}}
\toprule
\textbf{Test} & \textbf{Outcome} & \textbf{Observed response} \\
\midrule
Software compilation & Pass & The simulation, calibration stages, parameter definitions, and network builder compiled. \\
Network size & Pass & The original controller retained 410 neurons, 376 inputs, and 1,186 connections. The tested variant contained 888 neurons, 382 inputs, and 7,430 connections. \\
Nonspiking reference & Pass & All three configurations reproduced their original numerical outputs exactly. \\
Connections and signs & Pass & Directed connections and their signs matched with conditional pathways off, with those pathways enabled, and with joint-level PF enabled ($1{,}186$ / $7{,}908$ / $7{,}762$). Inputs and motor-neuron maps matched. The spiking network added 12 / 12 / 16 readout taps. \\
Constant-drive rhythm & Split & The extensor and flexor rhythm generators alternated. They fired at \qty{4.9}{\hertz} and \qty{3.2}{\hertz} per leg, respectively, with a voltage swing of \qty{5.13}{\mV} in every window. The spiking period of \qty{0.621}{\second} exceeded the nonspiking period of \qty{0.399}{\second} by 55.6\,\%, outside the 20\,\% tolerance. \\
Parameter sensitivity & Pass & Oscillation persisted in every trial when each parameter was varied by \qty{1}{\percent}. The minimum final swing was \qty{4.58}{\mV} (margin $0.89\times$). \\
Suspended model & Cadence differed & Both models moved. The spiking model produced 53 envelope rises. Knee excursions were \ang{106.0} and \ang{117.9}, hip excursions were \ang{50.4} and \ang{71.1}, and periods were \qty{0.215}{\second} and \qty{2.108}{\second} for spiking and nonspiking control, respectively. \\
Untuned ground evaluation & Bilateral cycles & With its pelvis steadied by a virtual harness, the spiking model remained upright and completed repeated cycles on both legs. The matched nonspiking controller reproduced the reference motion more closely. Table~\ref{tab:spike_ground} gives the cycle counts, knee angles, and kinematic scores for the two controllers. \\
Simulink examples & Pass & All archived demonstrations and unit tests reproduced their original results with the spiking blocks in the library (two-neuron test \qty{6.07e-04}{\mV}). \\
AnimatLab reference & Pass & Five baseline simulations completed without errors, with periods and antiphase reproducing the records (\qty{0.443}{\second}, \qty{0.462}{\second}, \qty{1.305}{\second}). \\
\bottomrule
\end{tabular}
\end{sidewaystable}
```

**(b) Codex proposed changes**

Do not substitute November standing results into October walking tables as a matched replacement. A separate, narrowly scoped paragraph could report the November standing/slow-rhythm result while retaining the October comparison as historical untuned conversion failure. Proposed wording: “A separate construction retained the central ionic currents while producing spike-based output. In its standing/slow-rhythm fixture, the rhythm-generator periods were 2.130 and 2.149 s, compared with 2.132 s for the graded reference. This construction was not evaluated on the walking controllers used in the preceding comparison.” Before adopting it, resolve the burst-detector definition and name the distinct configuration. Demonstrating matching behavior on those walking connectomes requires the new wrapper code and matched tests described in option 2.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q1, Q2, Q3 — Table B4 lists pass/fail checks (Q3) around a 55.6% period mismatch without diagnosing the cause or explaining what was fixed (Q1, Q2). Codex's scoped standing paragraph omits why the October mirror failed and what the November mechanism changed. Evidence: D:/temp/zcode_dissertation_review/session_20261122/spiking_v4/SUMMARY.md shows the October LIF mirror replaced slow sodium inactivation with spike-threshold adaptation (4.0 mV/spike, 0.35 s decay), causing the 55.57% period error (0.62107 vs 0.39922 s); the November mechanism retains central ionic currents and matches its standing anchor (2.130/2.149 vs 2.132 s; MN RMSE 6.06e-05 mV standing, 0.0228 mV deafferented), but `gait_central_spiking.py:43` asserts 16 `RG_`/`PF_S` populations and fails on 410- and 500-cell walking controllers. Repair (Option 1): state that mechanism diagnosis, report the scoped standing match with the `BURST_SCORER_REVIEW.json` preview-detector caveat, and trim check-only Table B4 rows.


Forwarded ZCode choices: (1) present the comparison where it holds, using November standing results; (2) generalize the wrapper and rerun matched comparisons; (3) tune the October mirror. ZCode recommends option 1. Local SPIKING_FAMILY_REVIEW.md independently supports only the standing/slow-rhythm scope.

**(d) Approval state**

Pending author scope decision. No new model code, tuning, simulations, tables, or figures authorized or applied. Both reviewers explicitly scope the November result to a standing fixture. Neither report establishes matching behavior on the walking controllers. The remaining choice is how to present the separate standing success and historical walking mismatch.


**Recovered ZCode source and current decision**

Read from spiking_v4/SUMMARY.md and CHECKPOINT.md: the October comparison reproduces 0.62107 s versus 0.39922 s; November standing-fixture periods are 2.130/2.149 s versus 2.132 s. The walking-wrapper probe found four matching populations where 16 are required and failed construction. ZCode’s exact options are: “Present the spiking comparison where it holds (C1), and keep the October numbers only as the reason that mirror was retired”; “Generalize the November wrapper to the walking controllers, then re-run the dissertation’s three comparisons”; or “Tune the October mirror to match.” Its checkpoint recommends option 1. The November standing result is a separate comparison, not a replacement measurement of the October walking configurations. The scorer acceptance caveat and author scope decision remain open.

---


**Clarification of reviewer agreement**

The earlier claim of a substantive Codex/ZCode disagreement was overstated. ZCode already states that its November result is standing-only and that applying the mechanism to walking controllers needs new code. Do not attribute a claim of demonstrated walking equivalence to ZCode.

## 64. Original review item 18

**Problem description — ZCode’s full original entry**

> **Two evaluator filenames for the adopted flexor fit; reporting evaluator (minimizeFlxPin.m) differs from the fitting evaluator (2trans mode)** (printed 246–250; `94-AppendixC.tex:194/:313`). Repair: name the generator and state whether the re-evaluation reproduces the 2trans predictions. [ME reader F9]

**(a) Original text**

`chapters/94-AppendixC.tex:178`

```latex
Table~\ref{tab:app_bracket_points} lists the bracket reference points. In the adopted two-rotation fit, each bracket has a body-fixed frame anchored at its reference point. The first rotation is yaw about $z$, and the second is pitch about the yawed $y$ axis. With $\mathbf{p}_{b}$ the vector from the reference point to the bracket-to-BPA attachment, the angles are
\begin{equation}
    \theta_{br} = \operatorname{atan2}(p_{by},\, p_{bx}),
    \qquad
    \phi_{br} = \operatorname{atan2}(p'_{bz},\, p'_{bx})
    \quad\text{with}\quad
    \mathbf{p}'_{b} = \mathbf{R}_{z}(\theta_{br})^{\top}\mathbf{p}_{b},
    \label{eq:app_bracketangles}
\end{equation}
and the bracket-frame pose is
\begin{equation}
    \mathbf{R}_{kbr} = \mathbf{R}_{z}(\theta_{br})\,\mathbf{R}_{y}(\phi_{br})^{\top},
    \qquad
    \mathbf{T}_{kbr} = \left[\mathbf{R}_{kbr},\; \mathbf{p}_{br};\; \mathbf{0}\;\,1\right],
    \label{eq:app_bracketframe}
\end{equation}
The frame's $x$ axis follows the nominal load path. The adopted pinned-flexor fit and the pinned-extensor fit used Equation~\eqref{eq:app_bracketframe}. For the flexor, row 77 of \nolinkurl{minimizeFlxPin10_results.mat} comes from \nolinkurl{minimizeFlxPin2brk.m} in \texttt{2trans} mode with both brackets enabled. The separate \nolinkurl{minimizeFlxPin.m} uses the $z$ rotation alone at both attachments and retains their out-of-plane coordinates. Forces are expressed in each bracket frame, and displaced attachments are transformed back into the limb frame. Equal $x$ and $z$ stiffnesses make the insertion array invariant to the additional rotation about $y$. The unequal $x$ and $z$ entries at the origin make its projection sensitive to that rotation (Table~\ref{tab:app_stiffness_arrays}).
```

**(b) Codex proposed changes**

Retain both filenames as distinct provenance: minimizeFlxPin2brk.m for the reported two-rotation fitting setup, and minimizeFlxPin.m for the retrospective reporting evaluation. Before claiming equivalence, replay the adopted row-77 inputs through the original 2trans evaluator and compare the torque arrays and residual masks with the reporting outputs. No exact replacement stating that they reproduce one another is presently verified.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q1, Q3 — Naming two different flexor evaluators (`minimizeFlxPin2brk.m` `2trans` vs `minimizeFlxPin.m`) leaves the advisor asking whether the reported metrics match the fitting evaluator (Q3: show with data). Codex's proposal fails Q3 by declaring equivalence unverified even though the replay is already on disk. Evidence: D:/temp/zcode_dissertation_review/session_20261122/matlab_replay/logs/mr_02_pinned.log (lines 77-89, 148, 153-208) shows `minimizeFlxPin.m` reproduces every per-test RMSE, FVU, and Max stored in `minimizeFlxPin10_results.mat` (`f`, identical to 8 digits, e.g., kf(1) 2.1646547 / 0.17182521 / 5.4667956 N m) and every printed Table 4.6 value, while the stored `2trans` normalized training objective on trials 1 and 5 shifts slightly ([0.19710, 0.04443, 0.14999] vs [0.19798, 0.04694, 0.14896]). Repair: keep both filenames and state that measured Table 4.6 agreement directly.


ZCode’s exact proposed repair:

> name the generator and state whether the re-evaluation reproduces the 2trans predictions. [ME reader F9]

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

The evaluator distinction affects reproducibility of the fitted predictions. Name the fitting evaluator and reporting evaluator separately. Report agreement or discrepancy only from their saved/replayed predictions; a filename review alone cannot establish numerical equivalence.

---



## 65. Original review item 30

**Problem description — ZCode’s full original entry**

> C.5 "initial flexor population in Table C10" wording. [ME reader F14]

**(a) Original text**

`chapters/94-AppendixC.tex:240`

```latex
The physical design factors $X_i$ used elsewhere in this appendix correspond to $\chi_i$; the lowercase $x_i$ below are the optimizer coordinates. The initial flexor population in Table~\ref{tab:app_opt_bounds} used $X_0\in[\num{5},\num{15}]\,\unit{\mm}$, $X_1\in[\num{5e4},\num{5e5}]\,\unit{\newton\per\meter}$, and $X_2\in[\num{7e3},\num{1.5e4}]\,\unit{\newton\per\meter}$.
```

**(b) Codex proposed changes**

Replace the original passage in (a) with the following exact wording. This is an earlier local Codex edit offered for approval; it is not the original reviewed text.

```latex
The physical design factors $X_i$ used elsewhere in this appendix correspond to $\chi_i$; the lowercase $x_i$ below are the optimizer coordinates. The initial flexor population used $X_0\in[\num{5},\num{15}]\,\unit{\mm}$, $X_1\in[\num{5e4},\num{5e5}]\,\unit{\newton\per\meter}$, and $X_2\in[\num{7e3},\num{1.5e4}]\,\unit{\newton\per\meter}$.
```

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: none — Terminology and table-reference clarity (Table C10 lists optimizer bounds, not the initial flexor population). Codex's proposed edit removing "in Table~\ref{tab:app_opt_bounds}" from 94-AppendixC.tex:240 cleanly prevents the misreference without changing any parameter or claim. No further repair is needed, though Ben may optionally add "within the wider bounds of Table~\ref{tab:app_opt_bounds}" to keep the table linked.


ZCode did not supply an exact replacement sentence for this numbered item. Its complete proposed action or flag, without abbreviation, is:

> C.5 "initial flexor population in Table C10" wording. [ME reader F14]

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

The sentence confuses a search population with fitted values. Identify whether the table contains bounds, starting candidates, or the adopted parameters; use that exact noun. No new optimization is needed.

---



## 66. Original review item 31

**Problem description — ZCode’s full original entry**

> Table C10 "χ0 = 10x0" typography. [ME reader F15]

**(a) Original text**

`chapters/94-AppendixC.tex:242`

```latex
\begin{table}[htbp]
\caption{Optimizer coordinates and equivalent bounds on the physical design factors. The numerical optimizer variables are $x_i$; length offsets $\chi_0$ are reported in millimeters, stiffnesses in \unit{\newton\per\meter}, and $\chi_3$ is dimensionless. The extensor refit fixes the stiffness pair at the adopted flexor values.}
\label{tab:app_opt_bounds}
\small
\begin{tabularx}{\textwidth}{@{}l l >{\raggedright\arraybackslash}X >{\raggedright\arraybackslash}X@{}}
\toprule
Identification & Variable & Optimizer bounds & Physical bounds / mapping \\
\midrule
Pinned flexor & $x_0$ & $[0,2]$ & $\chi_0=10x_0\in[\num{0},\num{20}]\,\unit{\mm}$ \\
 & $x_1$ & $[\log_{10}(3\times10^4),6]$ & $\chi_1=10^{x_1}\in[\num{3e4},\num{1e6}]\,\unit{\newton\per\meter}$ \\
 & $x_2$ & $[\log_{10}(5\times10^3),\log_{10}(2\times10^4)]$ & $\chi_2=10^{x_2}\in[\num{5e3},\num{2e4}]\,\unit{\newton\per\meter}$ \\
Extensor refit & $x_0$ & $[-2,0.5]$ & $\chi_0=10x_0\in[\num{-20},\num{5}]\,\unit{\mm}$ \\
 & $x_3$ & $[0,1]$ & $\chi_3=x_3\in[0,1]$ \\
\bottomrule
\end{tabularx}
\end{table}
```

**(b) Codex proposed changes**

Replace $\chi_0 = 10x_0$ (or its X_0 spelling in the table) with $\chi_0 = 10\,x_0$, preserving the table’s stated millimeter scale. This is multiplication, not $10^{x_0}$; retain the numerical search bounds.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: none — Pure mathematical typography distinguishing linear scaling `10\,x_0` from exponentiation `10^{x_1}`. Codex's proposed replacement (`\chi_0=10\,x_0`) is sufficient; apply it to both the pinned-flexor and extensor-refit rows of Table C10 (94-AppendixC.tex:250 and :253) while preserving all bounds.


ZCode did not supply an exact replacement sentence for this numbered item. Its complete proposed action or flag, without abbreviation, is:

> Table C10 "χ0 = 10x0" typography. [ME reader F15]

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

This is a mathematical typography correction. Typeset multiplication and the subscript unambiguously after confirming the parameter definition; preserve the value.

---



## 67. Original review item 27

**Problem description — ZCode’s full original entry**

> Broken cross-reference C.6→"Table C2" for release angles (they are prose in C.1). [ME reader F8]

**(a) Original text**

`chapters/94-AppendixC.tex:317`

```latex
The direct redesigned extensor route is preserved in \nolinkurl{Vas_Pam_20mm_Result_20260925.mat}; the cam-assisted route supersedes it as the design of record. Figure~\ref{fig:app_route_geometry} shows the direct route at full flexion, immediately before each contact release, and at full extension. The plotted event pose precedes the first inactive grid pose used to report each release angle in Table~\ref{tab:app_ext_seed}. All route points, including p8, are present in the saved geometry; plotting-title metadata do not define the route.
```

**(b) Codex proposed changes**

Replace the original passage in (a) with the following exact wording. This is an earlier local Codex edit offered for approval; it is not the original reviewed text.

```latex
Figure~\ref{fig:app_bone_mesh} first locates the direct route on the lower-body skeleton and enlarges the knee at \ang{0}. Figure~\ref{fig:app_route_geometry} follows it as the knee extends. The superseded direct redesigned extensor route is preserved in \nolinkurl{Vas_Pam_20mm_Result_20260925.mat}; the cam-assisted route supersedes it as the design of record. Figure~\ref{fig:app_route_geometry} shows the direct route at full flexion, immediately before each contact release, and at full extension. The plotted event pose precedes the first inactive grid pose used to report each release angle listed in Section~\ref{sec:app_static_path_data}. All route points, including p8, are present in the saved geometry; plotting-title metadata do not define the route.
```

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: none — Broken cross-reference repair (the six direct-route release angles are prose in Section C.1 at 94-AppendixC.tex:39, not in Table C2 `tab:app_ext_seed`). Codex's target fix (`Section~\ref{sec:app_static_path_data}`) is verified against 94-AppendixC.tex:6 and :39, but its two prepended sentences duplicate the existing `Figure~\ref{fig:app_route_geometry}` sentence immediately following. Smaller repair: replace only `in Table~\ref{tab:app_ext_seed}` with `in Section~\ref{sec:app_static_path_data}` and insert "superseded" before "direct redesigned extensor route."


ZCode did not supply an exact replacement sentence for this numbered item. Its complete proposed action or flag, without abbreviation, is:

> Broken cross-reference C.6→"Table C2" for release angles (they are prose in C.1). [ME reader F8]

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

The target must actually contain release angles. Replace the broken table reference with the correct section/table after identifying its content; no testing narrative is needed.

---



## 68. Original review item 29

**Problem description — ZCode’s full original entry**

> C.8 "force gain 1" reference ambiguity. [ME reader F13]

**(a) Original text**

`chapters/94-AppendixC.tex:403`

```latex
Figure~\ref{fig:PulleySurfaces} compares predicted insertion-torque magnitudes at five constant pressures with the maximum-isometric OpenSim reference. The model uses two BPAs and a two-part tackle (force gain 1, travel gain 2) with actuator sizes re-solved. The five muscles retain their original test conditions, including zero ankle angle for medial gastrocnemius and evaluation at the hip for rectus femoris.
```

**(b) Codex proposed changes**

Replace the original passage in (a) with the following exact wording. This is an earlier local Codex edit offered for approval; it is not the original reviewed text.

```latex
Figure~\ref{fig:PulleySurfaces} compares predicted insertion-torque magnitudes at five constant pressures with the pose-dependent maximum-isometric OpenSim reference. The model uses two BPAs and a two-part tackle (output tension equal to one BPA\textquotesingle s force, half the pair\textquotesingle s combined input; output travel twice the common actuator stroke; Equations~\eqref{eq:reverse_pulley_ideal} and~\eqref{eq:reverse_pulley_travel}) with actuator sizes re-solved. The five muscles retain their original test conditions, including zero ankle angle for medial gastrocnemius and evaluation at the hip for rectus femoris.
```

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: none — Mechanical definition clarity (stating the reference force for a two-part tackle's "force gain 1"). Codex's proposed parenthetical explicitly defines output tension as equal to one BPA's force (half the pair's combined input), defines travel as twice actuator stroke, and cites Equations `eq:reverse_pulley_ideal` and `eq:reverse_pulley_travel`. Evidence: D:/temp/zcode_dissertation_review/session_20261122/FINAL_REPORT_20261122.md (section 4) confirms the tackle relations are energy-consistent. No change beyond Codex's proposal is warranted (prefer standard apostrophes over `\textquotesingle` if house style uses them).


ZCode did not supply an exact replacement sentence for this numbered item. Its complete proposed action or flag, without abbreviation, is:

> C.8 "force gain 1" reference ambiguity. [ME reader F13]

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

The reference force determines the meaning of gain. For the illustrated two-part tackle, output equals one BPA’s force and half the pair’s combined input. State the reference directly; generic “force gain 1” is insufficient. This remains a linked Appendix C editorial decision after the approved Chapter 4 repair.

---



## 69. Original review item 16

**Problem description — ZCode’s full original entry**

> **79 % vs 78.5 % lift in consecutive D.1.5 paragraphs** (printed 280–281). [neuromechanics reader #4]

**(a) Original text**

`chapters/95-AppendixD.tex:130`

```latex
With the selected design from Table~\ref{tab:survey_dofs_sizes}, the robot transferred weight between its feet under two levels of pelvic lift. At \qty{79}{\percent} lift each foot took load seven times. The knees flexed twice per loading cycle. At \qty{50.5}{\percent} lift the right and left feet carried mean loads of \qty{29.9}{\percent} and \qty{19.6}{\percent} of body weight over $5\leq t<13$\,s. The right foot cleared the ground five times and the left six times while the opposite foot accepted load. All four independent trials retained those clearances with the original settings, an altered starting posture, half the integration time step, or stiffer contact. The harness also supplied \qty{52.8}{\newton} of horizontal force and \qty{72.5}{\newton\meter} of rotational assistance (root-mean-square magnitudes) in the nominal lower-lift trial. Of the 54 commanded routes, 44 developed force. Knee excursions were approximately \ang{14} on the right and \ang{18} on the left around a deeply crouched posture. Fore--aft center-of-mass displacement over the full trial was about \qty{1.1}{\centi\meter}.
```

**(b) Codex proposed changes**

Replace “At 79% lift each foot took load seven times” with “In the alternating-loading trial reported here, the pelvic lift was about 79% of body weight, and each foot took load seven times.” Replace “At 78.5% lift, one selected-design trial” with “In the separate five-stage criterion test at 78.5% lift, one selected-design trial.” Use siunitx for both percentages. Do not assert that these are the same trial or change either value without comparing saved run identifiers.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2, Q3 — Reporting 79% and 78.5% lift in consecutive D.1.5 paragraphs without distinguishing the runs leaves unclear what the data show (Q3) and why both appear (Q2). Codex's proposal fails Q3 by softening 79% to "about 79%" (and calling it a rounding difference in its note). Evidence: Code/MuJoCo_SNS/robotbody_curriculum_reference/selected_ground.json, study.json, and D:/temp/zcode_dissertation_review/session_20261122/replay10_robotbody_checks/lift78_nominal.json show these are two distinct saved Stage 4 parameter sets: 79.0% (`finalists[1]`, `support4=0.79` exact; 7/7 loading onsets across all four checks, failed knee timing) and 78.5% (`ground_parameters`, `support4=0.7851`; passed Stage 4 knee and foot criteria nominally and in 4 of 8 1% gain perturbations). Repair: drop "about," name both saved configurations, and state that behavioral distinction.


ZCode did not supply an exact replacement sentence for this numbered item. Its complete proposed action or flag, without abbreviation, is:

> **79 % vs 78.5 % lift in consecutive D.1.5 paragraphs** (printed 280–281). [neuromechanics reader #4]

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

A rounding difference alone needs no testing narrative. Use the precise recorded lift consistently, or identify rounding explicitly if both forms are retained. No rerun is warranted.

---



## 70. Original review item 14

**Problem description — ZCode’s full original entry**

> **W2L census 95 vs 96 neurons unreconciled** (printed 282 vs 234; `95-AppendixD.tex:144`, `93-AppendixB.tex:205`). [neuromechanics reader #2]

**(a) Original text**

`chapters/95-AppendixD.tex:144`

```latex
The common drive and heel inputs elicited matching flexor and extensor rhythms in the 95-neuron NumPy W2L network and a 26-neuron Simulink implementation of its shared pathways. Both produced the ten expected bursts with a period of \qty{1.000}{\second} during $2\leq t<12$\,s. Across the 5,000 common samples at \qty{2}{\milli\second} spacing, ending at \qty{11.998}{\second}, the four RG traces had best-lag correlations of at least 0.99996 at a \qty{2}{\milli\second} relative lag (Figure~\ref{fig:w2l_crossengine}). When I removed the heel pulses, both implementations ceased alternating. These comparisons establish the timing of the shared, driven pathways.
```

**(b) Codex proposed changes**

After the 95-neuron NumPy/26-neuron Simulink comparison, add: “The 95-neuron NumPy network used for this shared-pathway comparison is distinct from the 96-neuron W2L configuration documented in Appendix B for the supported replay and pathway interventions.” Retain both counts; do not invent a single-neuron deletion or merge explanation.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2, Q3 — Two different W2L neuron counts (95 in D.2.1 vs 96 in Appendix B.5) without build identifiers prevent tracing which circuit produced each result. Codex's proposal fails Q3 because it omits the build names available on disk even though its own note calls them necessary for reproduction. Evidence: Code/MuJoCo_SNS/spinal/w2l_cpg/build_w2l_net.py builds the earlier `bilateralrg` template (95 neurons, 208 synapses, 10 inputs), whereas Code/MuJoCo_SNS/spinal/reports_20261020/w2l_contact2/README.md and Code/MuJoCo_SNS/spinal/reports_20261027_codex/w2l_verified_config.json document the contact-updated `bilateralrg2` build (96 neurons, 204 synapses, 22 inputs). Repair: add one sentence naming `bilateralrg` (95 neurons, 208 synapses) here and `bilateralrg2` (96 neurons, 204 synapses, `w2l_verified_config.json`) in Appendix B.


ZCode did not supply an exact replacement sentence for this numbered item. Its complete proposed action or flag, without abbreviation, is:

> **W2L census 95 vs 96 neurons unreconciled** (printed 282 vs 234; `95-AppendixD.tex:144`, `93-AppendixB.tex:205`). [neuromechanics reader #2]

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

Different configurations can have different cell counts. A reader needs the configuration name attached to each count to reproduce the trial. Give the two configuration-specific counts and the extra cell’s role only if the saved build identifies it; do not add a paragraph saying counts were checked.

---



## 71. Original review item 23

**Problem description — ZCode’s full original entry**

> Figure D3 duplicate caption without "Continued." (printed 295–296; house pattern at `70-overall.tex:44`). [neuromechanics reader #1; carried from 11-21 review]

**(a) Original text**

`chapters/95-AppendixD.tex:269`

```latex
\begin{figure}[p]
\ContinuedFloat
\centering
\includegraphics[width=14cm]{AIR_stimulus_mechanics.pdf}
\caption[]{Right hip, knee, and ankle responses in the same active-phase trials with the feet off the ground, on the common time axis. Knee coordinates retain native negative flexion. Shading marks the \qty{100}{\milli\second} stimulus, while the reported maximum differences use the longer \qty{3.4}{\second} response window.}
\end{figure}
```

**(b) Codex proposed changes**

Replace the original passage in (a) with the following exact wording. This is an earlier local Codex edit offered for approval; it is not the original reviewed text.

```latex
\begin{figure}[p]
\ContinuedFloat
\centering
\includegraphics[width=14cm]{AIR_stimulus_mechanics.pdf}
\caption[]{Continued. \textbf{(E)} Right hip, \textbf{(F)} knee, and \textbf{(G)} ankle responses in the same active-phase trials with the feet off the ground, on the common time axis. Knee coordinates retain native negative flexion. Shading marks the \qty{100}{\milli\second} stimulus, while the reported maximum differences use the longer \qty{3.4}{\second} response window.}
\end{figure}
```

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: none — Continuation-caption formatting, not a Q1-Q3 issue. No further substantive change is warranted: working Final/chapters/95-AppendixD.tex:273 already carries `Continued. \textbf{(E)} ... \textbf{(F)} ... \textbf{(G)}`, and Figures/95-AppendixD/Components/air_stimulus/relabel_mechanics.py has already relabeled AIR_stimulus_mechanics.pdf from `(A)-(C)` to `(E)-(G)`; optionally italicize `\textit{Continued.}` to match 70-overall.tex:48.


ZCode did not supply an exact replacement sentence for this numbered item. Its complete proposed action or flag, without abbreviation, is:

> Figure D3 duplicate caption without "Continued." (printed 295–296; house pattern at `70-overall.tex:44`). [neuromechanics reader #1; carried from 11-21 review]

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

This is a navigation and caption repair, not a test result. Add the house-style continued label while retaining the panel descriptions and single figure number.

---



## 72. Original review item 17

**Problem description — ZCode’s full original entry**

> **D.4 intro's 1.72 m W2L trial has no census/harness/cross-ref** (printed 307; `95-AppendixD.tex:372`) — it is the w2l_wean record (drive weaned to 0.60). [neuromechanics reader #6]

**(a) Original text**

`chapters/95-AppendixD.tex:372`

```latex
The reduction in supplementary drive tests how much extra neural input the controller requires under the given harness conditions. The W2L robot model progressed \qty{1.72}{\meter} in \qty{30}{\second} and continued to progress at \qty{60}{\percent} drive, with contact duty below the walking criterion. In the human model, the clearance-tuned controller completed eight right and thirteen left loading cycles at zero supplementary drive. The common descending input still supplied about \qty{2.08}{\nano\ampere}. Changing the feedback gains changed how the legs responded to the same reduction. With the gains from the weighted-score search, zero supplementary drive gave four right and ten left loading cycles. Six of the eleven tested drive levels met the six-cycle and \qtyrange{40}{75}{\percent} stance criteria at the physical \qty{50}{\newton} threshold. Section~\ref{sec:app_ik_overlay} describes that threshold and the parallel comparison with the controller before feedback retuning.
```

**(b) Codex proposed changes**

After the sentence reporting 1.72 m, add: “This was the supported drive-reduction trial saved in w2l_wean_best_params.json, at the reported 0.60 drive setting; the pelvic harness remained active.” Verify the harness parameters from that saved configuration before adding a lift percentage or census. Do not borrow either the 70% or 25% setting from the later D.4.2/D.4.3 trials.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q2, Q3 — A 1.72 m progression figure at 60% drive cannot be interpreted without its exact harness support (Q2) and saved trial configuration (Q3). Codex's proposal fails Q3 by deferring verification of the harness settings that are already on disk. Evidence: Code/MuJoCo_SNS/spinal/reports_20261016/w2l_wean/w2l_wean_best_params.json specifies the drop-protocol harness and yielding virtual walker (`wsup=0.7`, `rig=0.25`, `walker_yield=1.5 s`), `dscale=0.6`, and 30 s CLI-reproduced metrics (`fwd=1.718 m`, 25/23 cycles, median phase 0.487, contact duty 0.166/0.200). Repair: after the 1.72 m sentence at 95-AppendixD.tex:372, add that this was the `w2l_wean_best_params.json` trial (Section~\ref{sec:sns_controller_comparison}) at 0.60 supplementary-drive scale with the drop-protocol harness and yielding virtual walker active (`wsup=0.7`, `rig=0.25`, `walker_yield=1.5 s`).


ZCode did not supply an exact replacement sentence for this numbered item. Its complete proposed action or flag, without abbreviation, is:

> **D.4 intro's 1.72 m W2L trial has no census/harness/cross-ref** (printed 307; `95-AppendixD.tex:372`) — it is the w2l_wean record (drive weaned to 0.60). [neuromechanics reader #6]

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

The displacement is interpretable only with its drive and support conditions. Attach the w2l_wean configuration, 0.60 supplementary-drive scale, and prescribed harness condition to the result with a cross-reference. Do not call it independent or harness-free walking.

---



## 73. Original review item 44

**Problem description — incoming review**

Dot reports that the legacy 96-neuron W2L mean included empty logging slots. Its recorded-sample mean is 137.73 N, or 33.51% of a 411 N reference weight, rather than 16.75%. Genuine zero-force samples remain in the mean. The newer treadmill support figures are a separate record.

**(a) Original text**

Current working source: `Final/chapters/95-AppendixD.tex:383`

```latex
Removing the harness's constant upward force still left its position-control forces active. Its mean vertical force over $4.5\leq t<30$\,s was approximately \qty{16.75}{\percent} of the legacy \qty{411}{\newton} weight. The walker continued stepping under this remaining restraint, although contact duty remained below the strict walking criterion.
```

**(b) Codex proposed changes**

Proposed replacement for the mean-force sentence: “Across the recorded samples at $4.5\leq t<30$\,s, the mean vertical force was \qty{137.73}{\newton}, or \qty{33.51}{\percent} of the legacy \qty{411}{\newton} weight.” Verify the valid-sample mask and count from the actual log before applying. Arithmetic alone gives 137.73/411×100 = 33.51%; it does not verify the logged mean.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q1, Q3 — A factor-of-two error in mean harness vertical force (16.75% vs 33.51% of 411 N) materially changes what the data show about support reliance (Q3) and corrects an analysis bug caught during review (Q1). Codex's proposal fails Q3 only by leaving the conflict unresolved pending raw-log inspection. Evidence: D:/temp/zcode_dissertation_review/session_20261122/replay9_w2l/trial458_d30_ws0.npz settles it directly: across 25,500 1 ms slots in 4.5<=t<30 s, all 12,750 odd slots are unpopulated zeros (force was logged only at 2 ms even steps); over the 12,750 recorded 2 ms samples (4,142 nonzero, 8,608 genuine zeros), mean `rigFz` is 137.73 N (33.51% of 411 N), not 68.86 N (16.75%). Crucial extra finding: `verified_20261027_112820.npz` and `panel_control.npz` share the same odd-slot bug (true 2 ms means 152.78 N / 37.17% and 150.59 N / 36.64%). Repair: adopt 137.73 N (33.51%) and audit those sibling means.


This finding was forwarded from Dot, not ZCode. No replacement from ZCode was supplied.

**(d) Approval state**

Pending approval and raw-log verification. This is a consequential support correction, not a cosmetic change.


**Recovered ZCode source and current decision**

Explicit disagreement remains: ZCODE_INDEPENDENT_FINDINGS.md repeats “ws0 removal 16.75498 % → approximately 16.75 %” as anchored to the older saved analysis. Dot instead reports 33.51% after excluding empty log slots. ZCode’s replay/record agreement does not verify that the averaging mask is correct. Do not treat either report alone as resolving the discrepancy; retain the pending raw-log and valid-sample check.

---


**Plain-language evidence question**

The sample-selection rule must distinguish recorded force readings from unused log slots. A recorded zero is a valid force reading and belongs in the average. An unused preallocated slot is not a measurement and should be excluded. This is what the earlier phrase “averaging mask” meant; neither the 16.75% nor the proposed 33.51% figure is changed here.

## 74. Original review item 48

**Problem description — incoming review**

ZCode reports all 26 W2L trials reproduce with PYTHONHASHSEED=0. With the default seed, eight of twelve parameter perturbations drift, though all still pass.

**(a) Original text**

Current working source: `Final/chapters/95-AppendixD.tex:496`

```latex
\section{Execution, Provenance, and Reproduction Tools}\label{sec:app_execution_provenance}
```

**(b) Codex proposed changes**

In the execution-provenance instructions, record the required process setting “PYTHONHASHSEED=0 before starting Python” alongside the exact configuration, versions, and trial commands. Keep exact reproducibility separate from preservation of the pass/fail outcome. Obtain ZCode’s actual command/log before inserting a platform-specific invocation.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q1, Q3 — Noting why `PYTHONHASHSEED=0` is needed for exact replay while default seeds still pass explains a reproducibility adjustment (Q1) with concrete data (Q3). Codex's proposal fails Q3 by leaving the command and drift unverified when both are on disk. Evidence: D:/temp/zcode_dissertation_review/session_20261122/CHECKPOINT.md (item 6), scripts/w2l_replay_hash0.py, and comparing replay9_w2l/ against replay9_w2l_hash0/ show `PYTHONHASHSEED=0` with single-threaded BLAS (`OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `NUMEXPR_NUM_THREADS=1`) reproduces all 26 W2L trials bit-identically; under the default seed, 8 of 12 perturbation trials (indices 01, 02, 03, 05, 07, 08, 09, 11) drift slightly in forward displacement (e.g., index 03: 2.041 vs 2.214 m; index 08: 2.022 vs 2.207 m), while all 12/12 still pass. Repair: add one sentence in Section D.6 giving those environment variables and noting that pass/fail outcomes remain unchanged.


Forwarded report: “the perturbed trials only reproduce with PYTHONHASHSEED=0. With the default seed, 8 of 12 drift slightly, though all still pass.”

**(d) Approval state**

Pending saved command/log verification. No trials rerun and no result changed.


**Recovered ZCode source and current decision**

CHECKPOINT.md directly confirms all 26 saved W2L trials reproduce and that the perturbed trials need PYTHONHASHSEED=0. The “8 of 12 drift slightly” detail remains attributed to Ben’s forwarded ZCode message; the copied checkpoint does not enumerate those eight and the per-trial logs were not copied. The process-setting proposal remains pending; no command was invented and no trial rerun.

---

## 75. Original review item 47

**Problem description — incoming review**

Dot reports that four demo scripts are absent from the default checkout but publicly available at commit f94ae0aaf0c45680c4bcad18f360335af8a20aa8.

**(a) Original text**

Current working source: `Final/chapters/95-AppendixD.tex:536`

```latex
\begin{longtable}{@{}>{\raggedright\arraybackslash}p{0.43\textwidth}>{\raggedright\arraybackslash}p{0.52\textwidth}@{}}
\caption[Reproducible implementation and experiment sources]{Relevant source scripts and the tests they support. Prefixes are given below the table. Model builders and test drivers are distinguished from figure-only exporters.}\label{tab:app_script_map}\\
\toprule
\textbf{Source entry point} & \textbf{Role and retained evidence} \\
\midrule
\endfirsthead
\toprule
\textbf{Source entry point} & \textbf{Role and retained evidence} \\
\midrule
\endhead
\bottomrule
\endfoot
\path{convert_to_mujoco.py}; \path{repair_robotbody_muscles.py} (M); \path{runner.py} (P) & Convert source musculoskeletal models, construct the mirrored robot routes, and apply the named human-model loading/repair path. External MyoConverter patches and machine paths require preflight checking. \\
\path{build_ah001.py}; \path{prepare_opensim_routes.py}; \path{build_opensim_routes.py} (C) & Assemble the CAD mechanism and transfer source route points into audited body frames. \\
\path{dynamic_routes.py}; \path{verify_dynamic_routes.py}; \path{verify_knee_tangent.py} (C) & Evaluate moving/conditional sites and verify path derivatives and four-bar tangent kinematics. \\
\path{sns_build_library.m}; \path{sns_build_actuators.m} (S) & Rebuild neural/sensory blocks and pressure--length BPA or biological-muscle blocks; parameterized model sources. \\
\path{sns_units_test_2n.m}; \path{sns_test_actuators.m} (S) & Matched two-neuron calculation and actuator-force checks against the stated equations. \\
\path{demos/sns_build_biological_knee.m} and \path{demos/sns_build_gui_arm.m} (S) & Build the biological knee and pneumatic arm around the circuits generated by the graphical editor. Section~\ref{sec:app_knee_transient} gives the trial commands. \\
\path{sns_build_from_json.m}; \path{sns_verify_from_json.m} (S) & Circuit-specification import and matched-input implementation comparison. \\
\path{mujoco_bridge/matlab/laptop_build_bridge.m} (S) & Build and check the MuJoCo--Simulink runtime bridge; command/measurement exchange, not mechanism conversion. \\
\path{mujoco_bridge/matlab/run_bridge_tests.m}, \path{e1_sns_reflex_loop.m}, and \path{e2_cpg_open_loop.m} (S) & With the patched blockset installed, call \path{run_bridge_tests} from its MATLAB directory. Test b verifies the \qty{5}{\milli\second} sampling interval, and test c gives zero maximum difference for all five sensors. E1 and E2 exercise closed- and open-loop commands. \\
\path{_muscle_force_compare.py} (P) & Replay the recorded joint positions, speeds, and activations and compare active force under both muscle formulations. \\
\path{physics_fidelity/thelen_dynamic.py}, \path{validate_thelen_dynamic.py}, and \path{shared_force_surrogate_audit.py} (P) & Compare compliant-tendon forces under prescribed motion with OpenSim, or fit native actuator parameters to bilateral static poses. \\
\path{postural_pilot_20261104/run.py}, \path{serial_bench.py}, and \path{serial_delivery.py} (P) & Test single-link and multi-link upright recovery under imposed disturbances. \\
\path{bpa_neural_coordination/actuator_interface.py} and \path{run_fixture.py} (C) & Translate actuator-force requests into chamber pressure and test the paired muscles under imposed pressure and force variations. \\
\path{fsa_design_20261101/graded_profile.py} (P) & Set a sensory pathway's target response and derive conductances in a copy of the selected connectome. \\
\path{bsolve_ik.py}, \path{hunt_training/compliant_recruitment.py}, \path{fsa_backsolve.py}, and \path{build_network_syn6.py} (P) & Estimate muscle recruitment for native or compliant-tendon muscles from reference gait, calculate candidate connection strengths, and build the six-channel controller. \\
\path{fsa_design_20261101/table2_glif.py} and \path{verify_conductance_match.py} (P) & Derive spiking parameters for a specified rate transfer and measure the response of the connected populations. \\
\path{controller_profiles_20261104/train.py}; \path{fit_waveform_edges.py} (P) & Search bounded rhythm and timing parameters, or fit bilateral pattern-formation weights to motor recruitment by least squares. \\
\path{hunt_training/verification_capture.py}; \path{verification_figures.py} (P) & Record signals and sampling times, plot selected intervals, and replay saved body positions with the corresponding model. \\
\path{controller_profiles_20261104/campaign.py} (P) & Ordered neural fitting with stored manifests and independent repeats; output fitting is separate from physical acceptance. \\
\path{controller_profiles_20261104/air_validation.py} and \path{dominant_cycles.py} (P) & Run coupled air tests and identify principal knee-flexion peaks and interpeak intervals, including detector rejection controls. \\
\path{controller_profiles_20261104/noise_trials.py}; \path{stimulus_trials.py} (P) & Frozen-controller current-noise and layer-current interventions; actual input samples retained with aligned states. \\
\path{controller_profiles_20261104/pf_timing_audit.py}; \path{pf_design_gate.py} (P) & Check implemented PF transmission against declared timing targets and prevent downstream promotion after a failed PF-design check. \\
\path{controller_profiles_20261104/native_pf.py}; \path{native_pf_check.py}; \path{syn6_s5_timing.py} (P) & Native timing relays, cadence-controlled replay checks, and live timing acceptance after handover; separate from the original failed PF checkpoint. \\
\path{controller_profiles_20261104/diagram_routes.py}; \path{circuit_trace_figures.py} (P) & Draw the compiled circuit and verify routes avoid neuron interiors; drawing checks do not alter circuit equations. \\
\path{w2l_cpg/compact_pairwise_eval.py} (P) & Optional compact neural backend; numerical agreement and scoped evaluator timing are checked separately. \\
\end{longtable}
```

**(b) Codex proposed changes**

Add an immutable source link in the execution-provenance walkthrough, followed by the four exact repository-relative script paths. Confirm all four filenames and their presence at that revision before applying; do not infer the four identities from the two example scripts quoted here.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: none — Code-availability and repository-provenance pointer, not a Q1-Q3 issue. Codex's proposal is sound, and git inspection on disk supplies the missing manifest: `git ls-tree -r --name-only master` vs `f94ae0aa` and `HEAD` confirms the demo scripts are absent from `master` but all five referenced in 95-AppendixD.tex:172-174 and :553 exist on branch `KneeTestSetup_BenBo_stw` (at both `f94ae0aa` and `HEAD`): `Code/Matlab/SNS_Simscape/demos/sns_build_biological_knee.m`, `sns_build_gui_arm.m`, `run_gui_knee_trials.m`, `run_gui_arm_trials.m`, and `verify_gui_thelen_muscles.m`. Repair: cite the branch/commit URL and those exact repository-relative paths in Section D.6 / Table D.5.


Dot proposes linking https://github.com/Agile-and-Adaptive-Robotics/Bipedal_Robot/tree/f94ae0aaf0c45680c4bcad18f360335af8a20aa8 . ZCode supplied no separate replacement.

**(d) Approval state**

Pending exact four-file manifest. The public tree could not be fetched in this session; no demos were rerun.

---

## 76. Original review item 26

**Problem description — ZCode’s full original entry**

> Pathway-link counts 119 vs 118 vs "same count" (Ch5 vs Table E3 caption). [neuromechanics reader #10]

**(a) Original text**

`chapters/96-AppendixE.tex:59`

```latex
\begin{sidewaystable}[p]
\caption{Selected SADb pathway records, their reported actions, and the number of Papers linked to each. Each pathway has the same count in the 943-paper export and the 561-paper retained subset.}
\label{tab:sadb_pathways}
\fontsize{10pt}{12pt}\selectfont
\setlength{\tabcolsep}{4pt}\begin{tabularx}{\linewidth}{@{}>{\raggedright\arraybackslash}p{0.18\linewidth}>{\raggedright\arraybackslash}p{0.085\linewidth}>{\raggedright\arraybackslash}X>{\centering\arraybackslash}p{0.065\linewidth}>{\raggedright\arraybackslash}p{0.23\linewidth}@{}}
\toprule
\textbf{Pathway record} & \textbf{Afferents studied} & \textbf{Reported action} & \textbf{Papers} & \textbf{Selected references} \\
\midrule
Ia monosynaptic excitation & Ia & stretch excitation of the homonymous motor pool, with the pathway gain modulated over the step cycle & 7 & \citep{eccles_integrative_1958, capaday_amplitude_1986} \\
Ia reciprocal inhibition & Ia & inhibition of the antagonist motor pool through the Ia inhibitory interneurons, rhythmically active in fictive locomotion & 6 & \citep{jankowska_effect_1967, pratt_ia_1987} \\
Ib disynaptic inhibition & I (Ia, Ib) & ankle extensor Ia and Ib afferents converge on spinal interneurons in cats. In humans, conditioning the soleus reflex from the medial gastrocnemius nerve produced less inhibition during walking than during quiet sitting & 5 & \citep{jankowska_common_1981, stephens_short_1996} \\
Ib disynaptic excitation & I (Ia, Ib) & plantaris group I input excited medial gastrocnemius motoneurons during the extensor phase of midbrain-evoked fictive locomotion in cats & 6 & \citep{mccrea_disynaptic_1995, pearson_enhancement_1998} \\
Ib stance to swing & I (includes Ib) & extensor load feedback can delay swing onset. During fictive locomotion in cats, stimulation of extensor group I afferents can prolong extension or reset the rhythm to extension & 17 & \citep{dietz_significance_2000, dominguez_candidate_2020} \\
Ia or II stance to swing & Ia, II & flexor-length gate on stance termination: lengthening of flexor muscles in late stance ends extension and resets the cycle & 10 & \citep{hiebert_contribution_1996, akay_degradation_2014} \\
type II excitatory & II & a midlumbar relay projects to motor nuclei in cats. Human ankle perturbations suggest a group II contribution to soleus activity during stance & 5 & \citep{edgley_interneuronal_1987, mazzaro_afferent_2006} \\
Cutaneous flexor excitation & Cutaneous & flexion withdrawal and the stumbling corrective reaction, phase-modulated over the cycle & 16 & \citep{sherrington_flexion_1910, forssberg_stumbling_1979} \\
\bottomrule
\end{tabularx}
\end{sidewaystable}
```

`chapters/96-AppendixE.tex:12`

```latex
\begin{table}[htbp]
\centering
\caption{Paper records with an entry in each field of the full SADb Explorer app and the Airtable working collection.}
\label{tab:sadb_field_coverage}
\begin{tabular}{@{}lrr@{}}
\toprule
\textbf{Field} & \textbf{Full app (943)} & \textbf{Airtable (561)} \\
\midrule
Curation note & 833 & 523 \\
Animal or human study tag & 606 & 426 \\
Assessment of a possible animal study & 316 & 240 \\
Link to a named feedback pathway & 119 & 118 \\
Afferent class & 95 & 86 \\
Proposed robot or simulation application & 363 & 258 \\
Digital object identifier & 892 & 550 \\
PDF attachment recorded in Airtable & 318 & 231 \\
\bottomrule
\end{tabular}
\end{table}
```

**(b) Codex proposed changes**

Replace “Each pathway has the same count in the 943-paper export and the 561-paper retained subset.” with “For each selected pathway listed here, the linked-paper count is the same in the full export and retained subset. Table E1 counts distinct papers with any named-pathway link across the collection; those unions contain 119 and 118 papers, respectively.” The qualifier “selected” prevents the row-level statement from asserting equality of the overall unions. Retain 119/118.

**(c) ZCode proposed changes**

**ZCode update (December 2)**

Questions: Q3 — The Table E3 caption appeared to contradict Table E1 (119 vs 118 pathway-linked papers), obscuring what the two counts represent. Codex's proposed caption wording passes Q3, and evidence on disk closes its pending export check: SADb_audit/export/sadb_export.json and SADb_audit/deletion_log.csv confirm 119 pathway-linked papers in the 943-paper export, identical counts across both snapshots for all eight pathways in Table E3 (7, 6, 5, 6, 17, 10, 5, 16), and that the single removed pathway-linked paper (`recm18696kNIhqLhS`, "Parallel Compliance Design...") links only to `Biomechanically mediated preflexive feedback`, which is not in Table E3. Repair: adopt Codex's verified caption wording.


ZCode did not supply an exact replacement sentence for this numbered item. Its complete proposed action or flag, without abbreviation, is:

> Pathway-link counts 119 vs 118 vs "same count" (Ch5 vs Table E3 caption). [neuromechanics reader #10]

**(d) Approval state**

Awaiting your approval. The Codex wording in (b), including any earlier local draft edit, is not treated as approved. No new manuscript edit for this item was applied while reorganizing this document.

**Response to the three advisor questions (editorial recommendation, not added dissertation prose)**

The counts may describe different database snapshots or categories. Identify that scope from the saved export before changing either number. If the records do not establish the distinction, keep the numerical correction pending.

---

