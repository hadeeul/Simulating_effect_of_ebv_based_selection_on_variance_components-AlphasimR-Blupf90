## Expected Output Files

This directory contains the final aggregated summary tables and visualization plots generated across all 20 simulation replicates:

| File Name | Description |
| :--- | :--- |
| **[`all_20_replicates_raw.csv`](./expected_output/all_20_replicates_raw.csv)** | Complete generation-by-generation dataset (Generations 0–10 across all 20 replicates, 220 rows) recording `Replicate`, `Generation`, `Mating_Type` (`Base`, `Random`, `EBV_Selection`), `Mean_Phenotypic_ADG`, and `Gain_From_Previous_Gen`. |
| **[`phenotypic_improvement_20reps_summary.csv`](./expected_output/phenotypic_improvement_20reps_summary.csv)** | Aggregated summary table across the 20 replicates for each generation, reporting `Overall_Mean_ADG`, standard deviation (`SD_ADG`), standard error (`SE_ADG`), and average per-generation gain (`Mean_Gain_Prev_Gen`). |
| **[`gen10_VCE_20reps_with_mean.csv`](./expected_output/gen10_VCE_20reps_with_mean.csv)** | Generation 10 AI-REML variance component estimates (`Va`, `Vc`, `Ve`, `Vp`) and variance ratios (`h2`, `c2`, `e2`) for each of the 20 replicates, including a final summary row (`Mean (20 Reps)`). |
| **[`ADG_curve_20reps.png`](./expected_output/ADG_curve_20reps.png)** | Trajectory plot illustrating mean phenotypic ADG (`± SE` in blue) alongside individual replicate curves (in grey) across Generations 0–10, highlighting the transition from random mating (Gen 1–3) to EBV selection (Gen 4–10) with an average 7-generation gain of `+34.279`. |
| **[`Gen10_VCE_comparison_plot_5dec.pdf`](./expected_output/Gen10_VCE_comparison_plot_5dec.pdf)** | Bar chart comparing true base-population variance ratios (`h² = 0.30000`, `c² = 0.10000`, `e² = 0.60000`) against Generation 10 post-selection AI-REML mean estimates (`h² = 0.30161`, `c² = 0.09820`, `e² = 0.60019` `± SE`). |

> **Note on Excluded Replicate Folders (`rep_1/` – `rep_20/`):**  
> The 140 individual generation subdirectories (`20 replicates × 7 selection generations`) generated during runtime are intentionally omitted from this repository via [`.gitignore`](./.gitignore). Because each folder stores raw cumulative pedigree/data files, renumbered BLUPF90 matrices, solver logs, and local copies of the BLUPF90 executables, the complete set of folders occupies approximately **8–9 GB** in total. All intermediate folders are automatically recreated locally when running the R simulation script.
