# Effect of EBV-Based Selection on Variance Components Using AlphaSimR and BLUPF90

An automated breeding simulation pipeline integrating **AlphaSimR** and the **BLUPF90** software suite (`RENUMF90` and `BLUPF90+`). This project simulates 10 generations of directional selection for Average Daily Gain (ADG) incorporating common maternal environmental effects (c²), tracks phenotypic response across 20 replicates, and evaluates the impact of truncation selection on variance components using AI-REML (`OPTION method VCE`).



## Overview & Simulation Pipeline

The workflow automates data exchange between R and BLUPF90 across **10 generations** and **20 independent replications**:

1. **Base Population & Random Burn-in (Generations 0–3):**
   * Simulates a historical founder population (N = 500, 10 chromosomes, 1,000 QTLs) using `AlphaSimR::runMacs2()`.
   * Simulates phenotypes under an additive + common maternal environment + residual model:

     ```text
     y = μ + Sex + a + c_dam + e
     ```

   * Performs 3 generations of random mating (20 sires × 200 dams, 4 progeny/dam = 800 individuals/generation) to establish family and pedigree structure.

2. **Automated BLUP-EBV Truncation Selection (Generations 4–10):**
   * For each generation, R extracts cumulative pedigree (`pedi.txt`) and phenotype records (`data.txt`) into dedicated generation directories (`rep_X/genY/`).
   * Automatically invokes `renumf90.exe` and `blupf90+.exe` via system calls to solve mixed model equations.
   * Parses the resulting `solutions` file back into R, merges EBVs with candidate IDs via `renadd02.ped`, and ranks males and females by EBV.
   * Selects the top **20 males** and **200 females** to mate hierarchically (1:10 ratio) and produce the next generation.
   * Repeats across **20 replications**, generating **140 complete generation folders** (`20 reps × 7 selection generations`), each preserving raw data, pedigree, parameter files, and EBV solutions.

3. **Post-Selection Variance Component Estimation (Generation 10):**
   * Uses the accumulated dataset at Generation 10 from each replicate to run AI-REML (`OPTION method VCE`) in `BLUPF90+`.
   * Compares estimated heritability (h²), common maternal environment (c²), and residual variance (e²) ratios against true base-population parameters to quantify selection-induced variance changes.

## Repository Structure

| File / Folder | Description |
| :--- | :--- |
| **[`expected_output/`](./expected_output)** | Directory containing final aggregated results and summary visualizations across all 20 replicates. |
| **[`expected_output/description_about_output.md`](./expected_output/description_about_output.md)** | Overview of all output tables, plots, and excluded intermediate folders. |
| **[`expected_output/all_20_replicates_raw.csv`](./expected_output/all_20_replicates_raw.csv)** | Generation-by-generation phenotypic ADG across all 20 replicates (Gen 0–10). |
| **[`expected_output/phenotypic_improvement_20reps_summary.csv`](./expected_output/phenotypic_improvement_20reps_summary.csv)** | Mean, SD, SE, and per-generation phenotypic gain summary. |
| **[`expected_output/gen10_VCE_20reps_with_mean.csv`](./expected_output/gen10_VCE_20reps_with_mean.csv)** | Generation 10 AI-REML variance component estimates (`Va`, `Vc`, `Ve`, `Vp`, `h2`, `c2`, `e2`). |
| **[`expected_output/ADG_curve_20reps.png`](./expected_output/ADG_curve_20reps.png)** | Phenotypic ADG progression curve across generations. |
| **[`expected_output/Gen10_VCE_comparison_plot_5dec.pdf`](./expected_output/Gen10_VCE_comparison_plot_5dec.pdf)** | Comparison of true base variance ratios vs. Generation 10 AI-REML estimates. |
| **[`simulation_blup_vce.R`](./simulation_blup_vce.R)** | Main automated R simulation script integrating `AlphaSimR` and `BLUPF90+`. |
| **[`functions.md`](./functions.md)** | Detailed documentation of all custom R functions (`makenextgen`, `makepheno`, `run_blup_fnc`, `mate_from_ebv`, `estimate_gen10_vce`). |
| **[`parameters.md`](./parameters.md)** | Biological and quantitative genetics input parameters and literature references. |
| **[`parameters_file.md`](./parameters_file.md)** | Line-by-line breakdown of BLUPF90 parameter files (`renum.par` and `bluppar.txt`). |
| **[`.gitignore`](./.gitignore)** | Exclusion rules omitting large intermediate replicate folders (`rep_1/`–`rep_20/`) and third-party `.exe` binaries. |
| **[`LICENSE`](./LICENSE)** | MIT License governing repository usage. |
| **[`README.md`](./README.md)** | Main project overview, workflow, prerequisites, and usage instructions. |

## Simulation Parameters

| Parameter | Symbol | Value | Description |
| :--- | :---: | :---: | :--- |
| **Population Mean** | μ | `26.47` | Base phenotypic mean for ADG |
| **Sex Effect** | Sex_diff | `+5.47` | Male additive phenotypic offset |
| **Phenotypic SD** | σ_p | `11.63` | Base phenotypic standard deviation (Vp = 135.26) |
| **Heritability** | h² | `0.30` | Narrow-sense heritability (Va = 40.58) |
| **Common Maternal Env.** | c² | `0.10` | Dam environmental variance ratio (Vc = 13.53) |
| **Residual Ratio** | e² | `0.60` | Environmental residual ratio (Ve = 81.15) |
| **Selected Sires / Gen** | nMale | `20` | Top 20 EBV-ranked males per generation |
| **Selected Dams / Gen** | nFemale | `200` | Top 200 EBV-ranked females per generation |
| **Progeny per Dam** | noOffspring | `4` | 800 total offspring per generation |
| **Replications** | n_reps | `20` | Independent stochastic simulation runs |


**Note:** Detailed literature sources for the biological parameters are documented in [`parameters.md`](parameters.md).



## Output Directory Structure

```text
blup_selection_output/
├── rep_1/
│   ├── gen4/ ... gen9/
│   │   ├── data.txt          # Cumulative phenotype records
│   │   ├── pedi.txt          # Cumulative pedigree records
│   │   ├── renum.par         # RENUMF90 parameter file
│   │   ├── renf90.par        # Generated BLUPF90 parameter file
│   │   ├── renf90.dat        # Renumbered data file
│   │   ├── renf90.fields     # Field definitions
│   │   ├── renf90.inb        # Inbreeding coefficients
│   │   ├── renf90.tables     # Effect level tables
│   │   ├── renadd02.ped      # Renumbered pedigree mapping
│   │   ├── fspak90.ord       # Sparse matrix ordering file
│   │   ├── solutions         # Animal EBVs & Standard Errors
│   │   ├── renumf90.exe      # RENUMF90 executable
│   │   └── blupf90+.exe      # BLUPF90+ executable
│   └── gen10/
│       ├── ...               # All standard generation files above
│       ├── bluppar.txt       # AI-REML VCE parameter file
│       ├── blupf90.log       # VCE convergence & variance estimates
│       ├── AI_inv.txt        # Asymptotic inverse of AI matrix
│       └── AI_inv.mdb        # AI inverse binary/database output
├── ...
├── rep_20/
├── all_20_replicates_raw.csv                 # Generation-by-generation ADG across all reps
├── phenotypic_improvement_20reps_summary.csv # Mean, SD, SE, and genetic gain per generation
├── gen10_VCE_20reps_with_mean.csv            # Gen 10 AI-REML variance estimates (Va, Vc, Ve, h2, c2, e2)
├── ADG_curve_20reps.png                      # Phenotypic ADG progression plot (Gen 0–10)
└── Gen10_VCE_comparison_plot_5dec.pdf        # Base vs. Gen 10 variance component comparison
```



## Prerequisites & Dependencies

### R Packages
* `AlphaSimR`
* `dplyr`
* `tidyr`
* `ggplot2`

Install required packages in R:
```r
install.packages(c("AlphaSimR", "dplyr", "tidyr", "ggplot2"))
```

### External Binaries
* **BLUPF90 Suite** (`renumf90.exe` and `blupf90+.exe`) — Not included in this repository. Please download the official binaries directly from the [BLUPF90 Official Website](http://nce.ads.uga.edu/wiki/doku.php) (University of Georgia) and place them in your root project directory (`exe_dir`) before running the script.

## Usage

1. Place `renumf90.exe` and `blupf90+.exe` in your working project directory.
2. Update `blup_folder_directory` and `exe_dir` paths in the R script if running outside the default directory.
3. Execute the simulation script in R:
   ```r
   source("simulation_blup_vce.R")
   ```
4. Inspect generated summary `.csv` files and visualization `.png`/`.pdf` outputs in `blup_selection_output/`.



## Repository Exclusions (`.gitignore`)

To keep the repository lightweight and adhere to third-party licensing terms, the following files and directories are excluded from version control via `.gitignore` (and will be generated automatically when you run the R script):

* **BLUPF90 Binaries (`*.exe`):** External executables (`renumf90.exe` and `blupf90+.exe`) are omitted and must be downloaded from the official BLUPF90 website.
* **Replicate Subdirectories (`rep_1/` – `rep_20/`):** All 140 intermediate generation folders (`20 replicates × 7 selection generations`) containing raw generation data, pedigree files, renumbered matrices, and solver logs are excluded to avoid large storage overhead (~8–9 GB).
* **Tracked Outputs:** Final aggregated summary `.csv` tables and summary plots (`.png` and `.pdf`) remain tracked in the repository for direct inspection.

## Author

**Hadeeul Islam**

Undergrade Student of 

Faculty of Animal Husbandry

Bangladesh Agricultural University,Mymensingh,Bangladesh



## License

This project is licensed under the **MIT License** — see the [LICENSE](LICENSE) file for details.
