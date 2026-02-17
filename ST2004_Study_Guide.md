# ST 2004: Analysis of Variance and Design of Experiments
## Comprehensive Study Guide & Solved Exam Papers

---

## 📘 Part 1: Fundamentals of Experimental Design

### 1.1 The Three Basic Principles
1.  **Randomization**: The random assignment of treatments to experimental units. 
    *   *Role*: To avoid systematic bias and satisfy the independence assumption of errors.
2.  **Replication**: Repeating the treatment on multiple experimental units.
    *   *Role*: Allows for the estimation of experimental error ($\sigma^2$) and increases the precision of the treatment effect estimate.
3.  **Local Control (Blocking)**: Grouping homogeneous experimental units into blocks.
    *   *Role*: To reduce or eliminate the variation caused by known nuisance factors (e.g., environmental gradients).

### 1.2 Structure Definitions
*   **Treatment Structure**: The set of treatments or factor combinations selected.
    *   *One-way*: Single factor (e.g., 3 types of fertilizer).
    *   *Factorial*: Combinations of multiple factors (e.g., Fertilizer x Water Level).
*   **Design Structure**: The method of grouping units (e.g., CRD, RCBD, LSD) to control error.
*   **Experimental Unit**: The smallest unit to which a treatment is applied (e.g., a plot of land, not the individual plants within it).
*   **Pseudo-replication**: Treating subsamples (e.g., individual plants in a single treated plot) as independent replicates. This artificially lowers the standard error and invalidates the analysis.

### 1.3 Factors Determining Sample Size (Replicates)
The number of replicates ($r$) depends on:
1.  **Power of the Test**: Higher power requires more replicates.
2.  **Variability**: Larger inherent variation ($\sigma^2$) requires more replicates.
3.  **Difference to Detect**: Detecting smaller differences requires larger $r$.
4.  **Significance Level ($\alpha$)**: Lower $\alpha$ requires larger $r$.
5.  **Resources**: Budget, time, and labor constraints.

### 1.4 Bridging Concepts: ANOVA as a Linear Model
In ST2010 (Linear Models), you learned $Y = \beta_0 + \beta_1X + \epsilon$. In ST2004, we use specific notation for **Categorical Predictors**:
*   **Observations ($y_{ij}$)**:
    *   $i$: Represents the **Group/Treatment** (Factor Level).
    *   $j$: Represents the **Replicate** (Observation number within that group).
*   **The Model**: $y_{ij} = \mu + \tau_i + \epsilon_{ij}$
    *   This is actually a **General Linear Model (GLM)** where separate intercepts are fitted for each group.
    *   $\mu$: The overall "Grand Mean" (Baseline).
    *   $\tau_i$: The "Treatment Effect" (Shift from the baseline).
    *   This is mathematically equivalent to a Regression with **Dummy Variables** (Indicator variables for each group).

### 1.5 Cochran’s Theorem
*   **Statement**: If $SS_{Total}$ is decomposed into independent components $SS_r$ with degrees of freedom $df_r$, then the terms $SS_r/\sigma^2$ are distributed as independent Chi-square ($\chi^2$) variables.
*   **Significance**: This theorem is the foundation for using the F-test in ANOVA. The F-statistic is formed by the ratio of two independent $\chi^2$ variables divided by their degrees of freedom.


---

## 🧪 Part 2: Completely Randomized Design (CRD)

### 2.1 The Model
**Effects Model**: $y_{ij} = \mu + \tau_i + \epsilon_{ij}$
*   $\mu$: Overall mean.
*   $\tau_i$: Effect of the $i$-th treatment.
*   $\epsilon_{ij}$: Random error.

### 2.2 Derivation of the ANOVA Identity
We want to decompose the total variation ($y_{ij} - \bar{y}_{..}$).
1.  **Algebraic Identity**:
    $$ y_{ij} - \bar{y}_{..} = (\bar{y}_{i.} - \bar{y}_{..}) + (y_{ij} - \bar{y}_{i.}) $$
    *(Total Deviation) = (Treatment Deviation) + (Error Deviation)*

2.  **Square and Sum**:
    $$ \sum_{i=1}^t \sum_{j=1}^n (y_{ij} - \bar{y}_{..})^2 = \sum_{i=1}^t \sum_{j=1}^n [(\bar{y}_{i.} - \bar{y}_{..}) + (y_{ij} - \bar{y}_{i.})]^2 $$

3.  **Expansion**:
    $$ \underbrace{\sum \sum (\bar{y}_{i.} - \bar{y}_{..})^2}_{SSTrt} + \underbrace{\sum \sum (y_{ij} - \bar{y}_{i.})^2}_{SSE} + \underbrace{2 \sum \sum (\bar{y}_{i.} - \bar{y}_{..})(y_{ij} - \bar{y}_{i.})}_{\text{Cross Product}} $$

4.  **Why the Cross Product is Zero**:
    The term $(y_{ij} - \bar{y}_{i.})$ sums to zero within each group $i$ (sum of deviations from group mean is always 0).
    $$ \sum_{j=1}^n (y_{ij} - \bar{y}_{i.}) = 0 $$
    Therefore, the entire cross-product term vanishes.

5.  **Final Identity**:
    $$ SS_{Total} = SS_{Trt} + SS_{Error} $$

### 2.3 Expected Mean Squares (E(MS))
Why use $F = MSTrt / MSE$?
*   **E(MSE)**: Always estimates $\sigma^2$ (random error variance), regardless of whether treatments are different.
    $$ E(MSE) = \sigma^2 $$
*   **E(MSTrt)**: Estimates $\sigma^2$ PLUS the treatment variance.
    $$ E(MSTrt) = \sigma^2 + \frac{n \sum \tau_i^2}{t-1} $$
*   **The Logic**:
    *   If $H_0$ is true ($\tau_i = 0$), then $E(MSTrt) = \sigma^2$. The ratio $F \approx 1$.
    *   If $H_a$ is true ($\tau_i \neq 0$), then $E(MSTrt) > \sigma^2$. The ratio $F > 1$.

### 2.4 ANOVA Table
| Source | DF | Sum of Squares (SS) | Mean Square (MS) | F |
| :--- | :--- | :--- | :--- | :--- |
| Treatment | $t-1$ | **Concept**: $\sum n_i (\bar{y}_{i.} - \bar{y}_{..})^2$ <br> **Comp**: $\sum \frac{y_{i.}^2}{n_i} - CF$ | $MSTrt = \frac{SSTrt}{t-1}$ | $F_0 = \frac{MSTrt}{MSE}$ |
| Error | $N-t$ | **By Subtraction**: $SSTotal - SSTrt$ | $MSE = \frac{SSE}{N-t}$ | |
| **Total** | $N-1$ | **Concept**: $\sum \sum (y_{ij} - \bar{y}_{..})^2$ <br> **Comp**: $\sum \sum y_{ij}^2 - CF$ | | |

*   **Hypotheses**: $H_0: \tau_i = 0$ (All means equal) vs $H_a: \tau_i \neq 0$ (At least one differs).
*   **Correction Factor (CF)**: $CF = \frac{y_{..}^2}{N}$ (Grand Total squared / N).

---

## 🏗️ Part 3: Randomized Complete Block Design (RCBD)

### 3.1 Model & Purpose
Used when units are heterogeneous. **Blocking** removes nuisance variation.
**Model**: $y_{ij} = \mu + \tau_i + \beta_j + \epsilon_{ij}$
*   $\beta_j$: Effect of the $j$-th block.
*   **Assumptions**:
    *   Treatment and Block effects are **additive** (No interaction).
    *   $\sum \tau_i = 0$ and $\sum \beta_j = 0$.

### 3.2 Derivation of ANOVA Identity (RCBD)
We partition the total variation into three parts:
1.  **Algebraic Identity**:
    $$ y_{ij} - \bar{y}_{..} = (\bar{y}_{i.} - \bar{y}_{..}) + (\bar{y}_{.j} - \bar{y}_{..}) + (y_{ij} - \bar{y}_{i.} - \bar{y}_{.j} + \bar{y}_{..}) $$
    *(Total) = (Treatment) + (Block) + (Error)*

2.  **Squaring and Summing**:
    $$ SS_{Total} = SS_{Trt} + SS_{Blocks} + SS_{Error} $$

### 3.3 Efficiency
*   **Relative Efficiency ($RE$)**: Measures how many replicates a CRD would need to achieve the same precision.
    *   $RE = \frac{(b-1)MS_{Blocks} + b(t-1)MSE}{(bt-1)MSE}$
    *   *Interpretation*: If $RE = 2$, a CRD would need twice as many replicates to get the same precision as this RCBD.

### 3.4 ANOVA Table (RCBD)
| Source | DF | Sum of Squares (SS) | Mean Square (MS) | F |
| :--- | :--- | :--- | :--- | :--- |
| Treatment | $t-1$ | **Concept**: $b \sum (\bar{y}_{i.} - \bar{y}_{..})^2$ <br> **Comp**: $\sum \frac{y_{i.}^2}{b} - CF$ | $MSTrt = \frac{SSTrt}{t-1}$ | $F_0 = \frac{MSTrt}{MSE}$ |
| Blocks | $b-1$ | **Concept**: $t \sum (\bar{y}_{.j} - \bar{y}_{..})^2$ <br> **Comp**: $\sum \frac{y_{.j}^2}{t} - CF$ | $MSBlk = \frac{SSBlk}{b-1}$ | $F_{Blocks} = \frac{MSBlk}{MSE}$ |
| Error | $(t-1)(b-1)$ | By Subtraction | $MSE = \frac{SSE}{(t-1)(b-1)}$ | |
| Total | $tb-1$ | **Concept**: $\sum \sum (y_{ij} - \bar{y}_{..})^2$ <br> **Comp**: $\sum \sum y_{ij}^2 - CF$ | | |


*   **By Subtraction**: $SS_{Error} = SS_{Total} - SS_{Trt} - SS_{Blocks}$

---

## 🟥 Part 4: Latin Square Design (LSD)

### 4.1 Setup
Used for **two** nuisance factors (Rows and Columns).
*   $t$ treatments, $t$ rows, $t$ columns. Total units = $t^2$.
*   **Model**: $y_{ijk} = \mu + \tau_i + \rho_j + \gamma_k + \epsilon_{ijk}$
*   **Key Assumption**: Effects are **additive**. There is no interaction between Rows, Columns, and Treatments.
*   **Hypotheses**:
    *   $H_0: \tau_i = 0$ (Treatments are equal).
    *   $H_0: \rho_j = 0$ (Rows are equal).
    *   $H_0: \gamma_k = 0$ (Columns are equal).

### 4.2 Derivation of ANOVA Identity (LSD)
Total variation is partitioned into four components:
1.  **Algebraic Identity**:
    $$ y_{ijk} - \bar{y}_{...} = (\bar{y}_{i..} - \bar{y}_{...}) + (\bar{y}_{.j.} - \bar{y}_{...}) + (\bar{y}_{..k} - \bar{y}_{...}) + (Error) $$
    *(Total) = (Treatment) + (Row) + (Column) + (Error)*

2.  **Squaring and Summing**:
    $$ SS_{Total} = SS_{Trt} + SS_{Rows} + SS_{Cols} + SS_{Error} $$

### 4.3 ANOVA Table (LSD)
| Source | DF | Sum of Squares (SS) | Mean Square (MS) | F |
| :--- | :--- | :--- | :--- | :--- |
| Rows | $t-1$ | **Concept**: $t \sum (\bar{y}_{.j.} - \bar{y}_{...})^2$ <br> **Comp**: $\frac{\sum y_{.j.}^2}{t} - CF$ | $MSRow = \frac{SSRow}{t-1}$ | $F_{Row} = \frac{MSRow}{MSE}$ |
| Columns | $t-1$ | **Concept**: $t \sum (\bar{y}_{..k} - \bar{y}_{...})^2$ <br> **Comp**: $\frac{\sum y_{..k}^2}{t} - CF$ | $MSCol = \frac{SSCol}{t-1}$ | $F_{Col} = \frac{MSCol}{MSE}$ |
| Treatments | $t-1$ | **Concept**: $t \sum (\bar{y}_{i..} - \bar{y}_{...})^2$ <br> **Comp**: $\frac{\sum y_{i..}^2}{t} - CF$ | $MSTrt = \frac{SSTrt}{t-1}$ | $F_0 = \frac{MSTrt}{MSE}$ |
| Error | $(t-1)(t-2)$ | By Subtraction | $MSE = \frac{SSE}{(t-1)(t-2)}$ | |
| **Total** | $t^2 - 1$ | **Concept**: $\sum (y_{ijk} - \bar{y}_{...})^2$ <br> **Comp**: $\sum y_{ijk}^2 - CF$ | | |


*   **By Subtraction**: $SS_{Error} = SS_{Total} - SS_{Trt} - SS_{Rows} - SS_{Cols}$

---

## 🔍 Part 5: Multiple Comparisons (Post-Hoc)

### 5.1 Contrasts (Pre-planned)
*   **Definition**: A linear combination of means $L = \sum c_i \mu_i$ where $\sum c_i = 0$.
*   **Orthogonal Contrasts**: Two contrasts are orthogonal if $\sum c_{1i} c_{2i} = 0$ (and $\sum n_i c_{1i} c_{2i} = 0$ for unequal $n$).
    *   *Benefit*: Break down $SSTrt$ into independent components $(t-1$ orthogonal contrasts).
*   **Testing**: Can use t-test or F-test ($F = MS_{Contrast}/MSE$).

### 5.2 Pairwise Comparisons (Post-hoc)
*   **Fisher’s LSD**:
    *   Use **only if** ANOVA $F$ is significant.
    *   Controls individual error rate, not family-wise.
    *   $LSD = t_{\alpha/2, dfE} \sqrt{MSE (\frac{1}{n_i} + \frac{1}{n_j})}$
*   **Tukey’s Test**:
    *   Controls **Family-Wise Error Rate**. Best for **all pairwise** comparisons.
    *   Critical Value: $T_\alpha = q_{\alpha}(t, dfE) \sqrt{\frac{MSE}{n}}$
*   **Dunnett’s Test**:
    *   Compare all treatments to a **Control Group**.
    *   Good for $t-1$ comparisons.

### 5.3 Non-Parametric Alternative
*   **Kruskal–Wallis Test**: Use when Normality assumption is violated. Based on **Ranks**.

---

## 📝 Part 6: Model Adequacy

### 6.1 Residual Analysis ($e_{ij} = y_{ij} - \hat{y}_{ij}$)
The model is adequate if residuals are **structureless** (random noise).
1.  **Normality Assumption**:
    *   **Visual Check**: Normal Probability Plot (should be a straight line) or Histogram.
    *   **Formal Tests**: Anderson-Darling, Shapiro-Wilk.
    *   *Robustness*: ANOVA is robust to moderate deviations from normality.
2.  **Independence Assumption**:
    *   **Visual Check**: Plot Residuals vs. Order (Time).
    *   *Pattern*: If correlated (e.g., snake-like pattern), independence is violated.
    *   *Solution*: Proper **Randomization** during data collection.
3.  **Constant Variance (Homoscedasticity)**:
    *   **Visual Check**: Plot Residuals vs. Fitted Values ($\hat{y}_{ij}$).
    *   *Pattern*: "Funnel" shape indicates variance increases/decreases with mean.
    *   **Formal Tests**: Bartlett’s Test (sensitive to normality), Levene’s Test (robust).

### 6.2 Outliers
*   **Standardized Residuals**: $d_{ij} = e_{ij} / \sqrt{MSE}$.
*   If $|d_{ij}| > 3$, it is a potential outlier. Investigate but do not remove without cause.

### 6.3 Remedial Measures (Transformations)
If variance is non-constant, transform the data ($y^* = f(y)$):
*   **Poisson (Count Data)**: $y^* = \sqrt{y}$
*   **Lognormal (Skewed)**: $y^* = \log(y)$
*   **Proportions (0-1)**: $y^* = \arcsin(\sqrt{y})$
*   **Box-Cox Method**: Systematically finds the best power transformation $y^\lambda$.

---

## 📜 Part 7: Solved 2023 Past Paper Questions

### Question 01: Experimental Design Principles
**Scenario I**: 3 fertilizers, 30 homogeneous plants.
*   **Design**: Completely Randomized Design (CRD).
*   **Reason**: Units (plants) are homogeneous, no blocking needed.

**Scenario II**: 4 ingredients, 4 batches, 4 days.
*   **Design**: Latin Square Design (LSD).
*   **Reason**: Two nuisance factors: *Batch* and *Day*. Number of levels for treatments, rows, and columns is equal (4).

**Scenario III**: 2 Lighting x 3 Protein Levels.
*   **Treatment Structure**: Factorial (2x3).
*   **Design Structure**: CRD (36 similar chickens).

### Question 02: Paint Drying (CRD) Analysis
**Data**:
*   Paint 1: 128, 137, 135, 124, 141 (Sum = 665)
*   Paint 2: 144, 133, 142, 146, 130 (Sum = 695)
*   Paint 3: 139, 142, 140, 142, 140 (Sum = 703)
*   Paint 4: 150, 142, 135, 140, 153 (Sum = 720)
*   **Grand Total**: 2783
*   **SS(Total)**: 932.55 (Given)

**Calculations**:
1.  **Correction Factor (CF)**: $2783^2 / 20 = 387,254.45$
2.  **SS(Treatment)**:
    $$ \frac{665^2 + 695^2 + 703^2 + 720^2}{5} - CF $$
    $$ = \frac{1937659}{5} - 387254.45 = 387531.8 - 387254.45 = \mathbf{277.35} $$
    *(Note: Using sum of squared totals provided in exam hint)*
    *Wait, let's recompute: $665^2=442225$, $695^2=483025$, $703^2=494209$, $720^2=518400$. Sum=1937859. Div by 5 = 387571.8. Minus CF (387254.45) = **317.35**.*
3.  **SS(Error)**: $932.55 - 317.35 = \mathbf{615.20}$
4.  **Degrees of Freedom**: Treatment (3), Error (16), Total (19).
5.  **Mean Squares**:
    *   $MS_{Trt} = 317.35 / 3 = 105.78$
    *   $MS_{Err} = 615.20 / 16 = 38.45$
6.  **F-Statistic**: $F_0 = 105.78 / 38.45 = \mathbf{2.75}$

**Conclusion**:
*   Critical Value $F_{0.05, 3, 16} \approx 3.24$.
*   Since $2.75 < 3.24$, we **fail to reject $H_0$**.
*   There is no significant difference in drying times between the paint types.

### Question 03: File Management Systems (RCBD) Analysis
**Given Output**:
*   System (Treatment) F-Value: **56.36** ($P=0.000$) -> **Significant**.
*   Operator (Block) F-Value: **17.64** ($P=0.000$) -> **Significant**.
*   Pairwise (Tukey):
    *   C vs A: Diff 5.0 (Sig)
    *   C vs B: Diff 6.0 (Sig)
    *   B vs A: Diff -1.0 (Not Sig, $P=0.281$)

**a) Blocking Factor**: Operator.
*   **Reason**: Operators are human subjects who may have different learning speeds (nuisance), so we block by operator to isolate system effects.

**b) Treatments**: Systems A, B, C.

**c) Conclusion**:
*   Since System C has a significantly higher mean (positive difference vs A and B) and "Time taken to learn" (lower is better), System C takes significantly longer to learn.
*   Systems A and B are not significantly different and are faster than C.
*   **Best System**: A or B (Lower learning time).

### Question 04: Peanut Yield (LSD & ANCOVA)
**Design**:
*   **Structure**: Latin Square Design (LSD).
*   **Reason**: "A plot of land was divided into 16 subplots in two directions... considering soil fertility and water gradients." (Two nuisance factors: Row/Col).

**ANOVA Output Analysis**:
*   Row: $P=0.251$ (Not Significant)
*   Column: $P=0.000$ (Significant)
*   Peanut Type: $P=0.019$ (Significant)

**ANCOVA (with Covariate X)**:
*   When X is added, Peanut Type P-value changes to $0.040$ (still significant).
*   Column is still significant.
*   X itself ($P=0.889$) is **not significant**.
*   **Conclusion**: Adding X did not improve the model significantly. The significant column gradient suggests the field variation was largely handles by the column blocking, not explained by X.

---

## 🚀 Part 8: Additional Practice Questions (2024 Exam)

### Scenario A: Rocket Propellant (LSD)
**Context**: 4 Formulations (A,B,C,D) tested with **4 Batches** and **4 Operators**.
*   **Design**: Latin Square Design (LSD) is used because there are two blocking factors (Batches and Operators) with equal levels to the treatments ($t=4$).

**Analysis of Output**:
*   **Formulation** ($F=25.16, P=0.001$): **Significant**. The choice of propellant formulation significantly affects the burning rate.
*   **Batch** ($F=0.95, P=0.475$): **Not Significant**. Blocking by batch did not significantly reduce error, suggesting batches were homogeneous.
*   **Operator** ($F=9.79, P=0.010$): **Significant**. Operators introduced significant variability, so blocking them was effective and necessary.

### Scenario B: Fertilizer Effectiveness (Tukey Analysis)
**Context**: An experiment compared 4 Fertilizers (F1, F2, F3, F4).
**ANOVA Result**: Significant difference found ($P < 0.05$).
**Tukey's Post-Hoc Output**:
*   **F3** (Mean 29.2) - Group A
*   **F1** (Mean 28.6) - Group A
*   **F2** (Mean 25.9) - Group B
*   **F4** (Mean 21.0) - Group C

**Interpretation**:
1.  **F3 and F1** are the best performing fertilizers. They share the letter 'A', meaning there is **no statistically significant difference** between them ($p > 0.05$).
2.  **F2** is significantly worse than F1/F3 but significantly better than F4.
3.  **F4** yields the lowest results.
4.  **Recommendation**: Choose Fertilizer F3 or F1.

---

---

## 📄 Part 9: Full 2024 Past Paper Questions

### Question 01

**a)**
i. Briefly explain why experimental studies are generally more effective than observational studies. (03 marks)
ii. Provide one example, each for an experimental study and an observational study. (04 marks)

**b)** State the three basic principles of experimental design, along with one reason for their importance in designing of experiments. (06 marks)

**c)**
i. What is meant by the treatment structure of an experiment? (02 marks)
ii. Briefly explain the difference between a one-way treatment structure and a factorial treatment structure. (02 marks)
iii. What is meant by the design structure of an experiment? (02 marks)

**d)** Identify the design structure and treatment structure for each of the following three scenarios. (06 marks)

i. An experiment was conducted to examine the effects of four different soil types and two irrigation frequencies on the growth of a specific variety of tomatoes. Forty-eight approximately similar tomato plants were randomly assigned to all possible combinations of the soil types and irrigation frequencies. The total weight of the tomatoes harvested from each plant during the experiment was recorded.

ii. An investigator aims to study the effect of five different temperature settings on the efficiency of a manufacturing process. Due to constraints, only five trials can be conducted using one machine, and only five trials can be completed in a single day. It is possible that efficiency may vary depending on both the machine used and the day of the experiment. To control these factors, the experiment was designed so that each temperature setting was tested exactly once on each machine and once on each day. Efficiency was measured as the response variable of interest, ensuring a balanced approach that accounts for both machine and day-related variations in the results.

iii. An experiment was carried out to investigate the effect of four different irrigation methods on the growth of a specific type of vegetable over a six-week period. Approximately forty homogeneous plants were available and were randomly divided into the four irrigation groups, with each group receiving one of the irrigation methods randomly. The response variable, plant growth, was measured by tracking the increase in height of the plants during the period of the experiment.

---

### Question 02 (25 marks)

**a)** An experiment was conducted to study the effect of chocolate consumption on cardiovascular health. A completely randomized design (CRD) was used, with three different chocolate consumption types: 100 g of dark chocolate (treatment 1), 100 g of dark chocolate with 200 ml of full-fat milk (treatment 2), and 200 g of milk chocolate (treatment 3). Each randomly selected individual in the experiment was assigned to one of the chocolate consumption types. The total antioxidant capacity of blood plasma was measured one hour after consuming the assigned chocolate consumption type. You are provided with the following partial Minitab output (Output 2.1) from analyzing the data collected in the experiment.

**Output 2.1: Statistics**
| Variable | Treatment | Total Count | Mean | StDev |
| :--- | :--- | :--- | :--- | :--- |
| Total antioxidant capacity | Treatment 1 | 6 | 117.67 | 3.25 |
| | Treatment 2 | 4 | 101.57 | 3.47 |
| | Treatment 3 | 6 | 98.400 | 2.103 |

**Analysis of Variance**
| Source | DF | Adj SS | Adj MS | F-Value | P-Value |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Treatment | 2 | 1238.7 | 619.372 | 72.42 | 0.000 |
| Error | 13 | 111.2 | 8.552 | | |
| Total | 15 | 1349.9 | | | |

i. Briefly explain the importance of selecting an approximately homogeneous sample of individuals for the analysis. (02 marks)
ii. Comment on the level of homogeneity achieved in the study, providing reasons for your assessment. (03 marks)
iii. Suggest an improved response variable that could enhance the precision of the analysis further, providing reasons for your suggestion. (02 marks)
iv. Write the statistical model that has been fitted to the data from this study using standard notation. (02 marks)
v. State the assumptions regarding the experimental error ($\epsilon$) terms of the model stated in part (iv) above. (03 marks)
vi. Mention a theorem that highlights the importance of the assumptions mentioned above for the validity of the test using ANOVA. (01 mark)
vii. Using the treatment effects, write the null and alternative hypotheses that would be tested using the ANOVA table to assess the impact of chocolate consumption on the total antioxidant capacity of blood plasma. (02 marks)
viii. Test the hypotheses stated in part (vii) above at 0.05 level of significance and state your conclusions. (03 marks)
ix. Comment on the need to compare different treatments based on the outcome of the hypothesis test conducted above. (02 marks)

**b)**
i. Briefly explain the difference between pre-planned comparisons and post hoc analyses. (02 marks)
ii. You are provided with the following partial Minitab output (Output 2.2) from performing post-hoc analysis on the data from this experiment using the Tukey’s test.

**Output 2.2: Tukey Simultaneous Tests for Differences of Means**
| Difference of Levels | Difference of Means | SE of Difference | 95% CI | T-Value | Adjusted P-Value |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Treatment 2 - Treatment 1 | -16.09 | 1.89 | (-21.07, -11.11) | -8.52 | 0.000 |
| Treatment 3 - Treatment 1 | -19.27 | 1.69 | (-23.72, -14.81) | -11.41 | 0.000 |
| Treatment 3 - Treatment 2 | -3.17 | 1.89 | (-8.15, 1.80) | -1.68 | 0.249 |

Select the most appropriate chocolate consumption type(s), providing reasons for your choice. (03 marks)

---

### Question 03 (25 marks)

**a)** An experiment was conducted to compare four types of fertilizers on the growth of a particular plant species, measured by the height increment of plants (in cm) after applying the fertilizers for three months. Equal replication for each fertilizer type was achieved through blocking, where plants with similar initial heights were grouped into blocks. It is given that the Randomized Complete Block Design (RCBD) was used as the experimental design, and you are provided with the following partial Minitab output (Output 3.1) from analyzing the data collected in this experiment.

**Output 3.1: Analysis of Variance**
| Source | DF | Adj SS | Adj MS | F-Value | P-Value |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Fertilizer | 3 | 251.440 | 83.8133 | 162.96 | 0.000 |
| Block | 5 | 53.318 | 10.6637 | 20.73 | 0.000 |
| Error | 15 | 7.715 | 0.5143 | | |
| Total | 23 | 312.473 | | | |

i. Identify the number of blocks considered in the analysis, providing reasons for your answer. (02 marks)
ii. Identify the treatments in this study, providing reasons for your answer. (02 marks)
iii. Briefly explain why the interaction between Fertilizer and Block cannot be studied in this analysis. (03 marks)
iv. Write the statistical model that has been fitted in this study using standard notation. (02 marks)
v. Using the effects form, write the null and alternative hypotheses to be tested using the ANOVA table to assess the effects of the treatments identified in part (ii) above. (02 marks)
vi. Test the hypotheses mentioned above at the 0.05 level of significance and state your conclusions. (03 marks)

**b)** You are provided with the following partial Minitab output (Output 3.2) from further analysis of the data of the experiment described above.

**Output 3.2: Tukey Pairwise Comparisons: Fertilizer**
*Grouping Information Using the Tukey Method and 95% Confidence*
| Fertilizer | N | Mean | Grouping |
| :--- | :--- | :--- | :--- |
| F3 | 6 | 29.2000 | A |
| F1 | 6 | 28.6000 | A |
| F2 | 6 | 25.8667 | B |
| F4 | 6 | 21.0000 | C |
*Means that do not share a letter are significantly different.*

*Tukey Simultaneous Tests for Differences of Means*
| Difference of Fertilizer Levels | Difference of Means | SE of Difference | Simultaneous 95% CI | T-Value | Adjusted P-Value |
| :--- | :--- | :--- | :--- | :--- | :--- |
| F2 - F1 | -2.733 | 0.414 | (-3.928, -1.539) | -6.60 | 0.000 |
| F3 - F1 | 0.600 | 0.414 | (-0.595, 1.795) | 1.45 | 0.490 |
| F4 - F1 | -7.600 | 0.414 | (-8.795, -6.405) | -18.35 | 0.000 |
| F3 - F2 | 3.333 | 0.414 | (2.139, 4.528) | 8.05 | 0.000 |
| F4 - F2 | -4.867 | 0.414 | (-6.061, -3.672) | -11.75 | 0.000 |
| F4 - F3 | -8.200 | 0.414 | (-9.395, -7.005) | -19.80 | 0.000 |
*Individual confidence level = 98.87%*

i. Justify the outcome of the hypothesis test obtained in part b(vi) above, using the information provided in Output 3.2. (02 marks)
ii. If applicable, identify the most effective level(s) of the treatments, providing reasons for your choice. (03 marks)
iii. Test the significance of the blocking factor at 0.05 level of significance and interpret the practical implications of the finding. (02 marks)

**c)**
i. Briefly explain the difference between a Randomized Complete Block Design (RCBD) and an Incomplete Block Design (IBD) in general. (02 marks)
ii. Briefly explain how the Balanced Incomplete Block Design (BIBD) is typically implemented in practice. (02 marks)

---

### Question 04 (25 marks)

**a)** In an experiment to compare the effects of four different formulations of a rocket propellant (A, B, C, and D) on the observed burning rate, four batches of raw material and four different operators were used as additional sources of variation, as outlined in the data structure provided in Table 4.1 below. You are also given the partial Minitab output (Output 4.1) from analyzing the data using a particular statistical model.

**Table 4.1: Data structure of the experiment**
| Batch of raw material | Operator 1 | Operator 2 | Operator 3 | Operator 4 |
| :--- | :--- | :--- | :--- | :--- |
| 1 | 23 (A) | 21 (B) | 20 (C) | 32 (D) |
| 2 | 16 (B) | 25 (C) | 29 (D) | 35 (A) |
| 3 | 19 (C) | 37 (D) | 27 (A) | 22 (B) |
| 4 | 27 (D) | 31 (A) | 21 (B) | 23 (C) |

**Output 4.1**
*Factor Information*
| Factor | Type | Levels | Values |
| :--- | :--- | :--- | :--- |
| Formulation | Fixed | 4 | A, B, C, D |
| Batch of raw material | Fixed | 4 | 1, 2, 3, 4 |
| Operator | Fixed | 4 | 1, 2, 3, 4 |

*Analysis of Variance*
| Source | DF | Adj SS | Adj MS | F-Value | P-Value |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Formulation | 3 | 358.50 | 119.500 | 25.16 | 0.001 |
| Batch of raw material | 3 | 13.50 | 4.500 | 0.95 | 0.475 |
| Operator | 3 | 139.50 | 46.500 | 9.79 | 0.010 |
| Error | 6 | 28.50 | 4.750 | | |
| Total | 15 | 540.00 | | | |

i. Identify the appropriate design structure and the treatments used in this study, providing reasons for your choices. (04 marks)
ii. Using standard notations, write the statistical model that has been fitted to obtain Output 4.1. (02 marks)
iii. Using the effects form, write the null and alternative hypotheses to be tested using the ANOVA table, to assess the effects of the treatments identified in part (i) above. (02 marks)
iv. Test the hypotheses stated in part (iii) above at 0.05 level of significance and make your conclusions. (03 marks)
v. Test the significance of the two nuisance factors at the 0.05 level of significance. (04 marks)
vi. Comment on the appropriateness of dropping any insignificant nuisance factors (if applicable) and refitting the model. (03 marks)

**b)** Suppose for the experiment in part (a), temperature was measured as an additional uncontrollable quantitative variable for each of the factor combinations used in the study.

i. Suggest a statistical model to incorporate temperature as a factor into the analysis described above. (01 mark)
ii. Output 4.2 gives the partial Minitab output of introducing temperature as a covariate into the above fitted model.

**Output 4.2**
*Correlations*
| | Burning rate |
| :--- | :--- |
| Temperature | 0.315 |

*Analysis of Variance*
| Source | DF | Adj SS | Adj MS | F-Value | P-Value |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Temperature | 1 | 0.003 | 0.0029 | 0.00 | 0.983 |
| Formulation | 3 | 247.108 | 82.3692 | 14.45 | 0.007 |
| Batch of raw material | 3 | 6.819 | 2.2730 | 0.40 | 0.760 |
| Operator | 3 | 137.760 | 45.9199 | 8.06 | 0.023 |
| Error | 5 | 28.497 | 5.6994 | | |
| Total | 15 | 540.000 | | | |

Test the significance of temperature at 0.05 level of significance and interpret the practical meaning of the outcome of the test. (03 marks)
Justify the outcome of the test in part (ii) above using the information provided in Output 4.2. (03 marks)

---
*Prepared by Antigravity*
