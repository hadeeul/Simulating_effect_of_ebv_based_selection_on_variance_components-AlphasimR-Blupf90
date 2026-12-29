## Renumf90 Parameter File (`renum.par`) Breakdown

> **Workflow Note:** In this pipeline, we only write the input parameter file (`renum.par`) for **`renumf90`**. Running `renumf90` automatically renumbers the pedigree and data files and generates the final parameter file (`renf90.par`) required by **`blupf90+`**.

### Complete `renum.par` Configuration

```text
DATAFILE
data.txt
TRAITS
4
FIELDS_PASSED TO OUTPUT

WEIGHT(S)

RESIDUAL_VARIANCE
0.60
EFFECT
3 cross alpha
EFFECT
1 cross alpha
RANDOM
animal
FILE
pedi.txt
FILE_POS
1 2 3 0 0
PED_DEPTH
0
INBREEDING
pedigree
(CO)VARIANCES
0.30
EFFECT
2 cross alpha
RANDOM
diagonal
(CO)VARIANCES
0.10
OPTION sol se
```

---

### Line-by-Line Explanation

| Keyword / Line | Value | Description |
| :--- | :--- | :--- |
| **`DATAFILE`** | `data.txt` | Input phenotype file containing columns: `ID` (Col 1), `Dam` (Col 2), `Sex` (Col 3), and `ADG` (Col 4). |
| **`TRAITS`** | `4` | Specifies that the phenotype to be analyzed (Average Daily Gain) is located in **Column 4** of `data.txt`. |
| **`FIELDS_PASSED TO OUTPUT`** | *(blank)* | No extra columns from `data.txt` are passed directly into the renumbered data file (`renf90.dat`). |
| **`WEIGHT(S)`** | *(blank)* | Unweighted analysis; every phenotypic observation carries equal weight (`1.0`). |
| **`RESIDUAL_VARIANCE`** | `0.60` | Prior/starting residual variance ratio ($e^2 = 0.60$, corresponding to $1 - h^2 - c^2$). |
| **`EFFECT` (Effect 1)** | `3 cross alpha` | **Fixed Sex Effect:** Reads **Column 3** (`Sex`: `"M"`/`"F"`) as a cross-classified (`cross`) alphanumeric (`alpha`) fixed effect. |
| **`EFFECT` (Effect 2)** | `1 cross alpha` | **Direct Additive Genetic Effect:** Reads **Column 1** (`Animal ID`) as a cross-classified alphanumeric effect. |
| **`RANDOM`** | `animal` | Declares Effect 2 as a random animal genetic effect linked to a pedigree relationship matrix ($\mathbf{A}$). |
| **`FILE`** | `pedi.txt` | Specifies the pedigree file containing `ID`, `Sire`, and `Dam`. |
| **`FILE_POS`** | `1 2 3 0 0` | Maps columns in `pedi.txt`: Col `1` = Animal ID, Col `2` = Sire ID, Col `3` = Dam ID; `0 0` indicates no alternate IDs or year-of-birth columns. |
| **`PED_DEPTH`** | `0` | Traces the entire available pedigree depth (`0` = unlimited generations back to founders). |
| **`INBREEDING`** | `pedigree` | Computes inbreeding coefficients ($F$) from the pedigree to construct exact diagonal elements of $\mathbf{A}^{-1}$ via Henderson's rules. |
| **`(CO)VARIANCES`** | `0.30` | Direct additive genetic variance ratio ($h^2 = 0.30$) for the animal effect. |
| **`EFFECT` (Effect 3)** | `2 cross alpha` | **Common Maternal Environmental Effect (CEE):** Reads **Column 2** (`Dam ID`) as a cross-classified alphanumeric effect. |
| **`RANDOM`** | `diagonal` | Models Dam CEE as an uncorrelated random effect ($\mathbf{I}\sigma_c^2$), independent across different dams. |
| **`(CO)VARIANCES`** | `0.10` | Common maternal environmental variance ratio ($c^2 = 0.10$) shared among full-sibs of the same dam. |
| **`OPTION sol se`** | — | Instructs `blupf90+` to output both the Estimated Breeding Values (solutions) and their Standard Errors (`SE`) in the `solutions` file. |
