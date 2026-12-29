# Custom Functions Documentation

This pipeline defines five custom R functions to manage population mating, phenotype simulation with maternal effects, automated BLUPF90 execution, EBV-based selection, and post-selection variance component estimation.

---

### 1. `makenextgen(pop, SP)`
* **Purpose:** To generate the next generation under **random mating** during the initial burn-in phase (Generations 1–3) without applying any genetic selection.
* **How it Works:**
  1. Separates all available males and females in the current population (`pop`) using `isMale()` and `isFemale()`.
  2. Randomly samples `20` sires (`nMale`) and `200` dams (`nFemale`) without replacement.
  3. Constructs a hierarchical mating plan (`crsplan`) where each sire is mated to `10` dams (`1:10` ratio).
  4. Uses `AlphaSimR::makeCross2()` to produce `4` offspring per dam (`noOffspring = 4`), returning a new population of `800` progeny.

---

### 2. `makepheno(pop, mu = 26.47, sex_diff = 5.47)`
* **Purpose:** **AlphaSimR’s built-in phenotype functions (`setPheno`) do not natively support shared litter/maternal common environmental effects (CEE) across full-sibs from the same dam.** Therefore, this custom function was written to manually construct realistic Average Daily Gain (ADG) phenotypes incorporating dam-specific common environmental variance (`c² = 0.10`).
* **How it Works:**
  1. Extracts each individual's true additive genetic value (`A`) from `gv(pop)[, 1]`.
  2. Identifies unique dams (`pop@mother`) and draws one random maternal common environmental effect (`c_dam`) per dam from `N(0, sqrt(Vc))`, assigning the same `C` value to all full-sibs sharing that dam.
  3. Draws individual random residual errors (`E`) from `N(0, sqrt(Ve))` and applies a fixed male sex offset (`+5.47` when `sex == "M"`).
  4. Computes the final phenotype as `ADG = mu + sex_eff + A + C + E` and stores it directly inside the `pop@pheno` slot.

---

### 3. `run_blup_fnc(pop, pop_name, prv_data, prv_ped, base_dir, exe_dir)`
* **Purpose:** To fully automate the interface between R and the external **BLUPF90** executables (`renumf90.exe` and `blupf90+.exe`) during selection generations (Generations 4–10), eliminating manual file preparation and ID matching.
* **How it Works:**
  1. Creates a dedicated directory for the current generation (e.g., `rep_1/gen4`) and appends current phenotype and pedigree records to cumulative historical records (`prv_data`, `prv_ped`).
  2. Exports `data.txt`, `pedi.txt`, and the parameter file `renum.par`, and copies `renumf90.exe` and `blupf90+.exe` into the target folder.
  3. Executes `renumf90.exe` (for pedigree/data renumbering) followed by `blupf90+.exe` (to solve mixed model equations) via `system()` calls.
  4. Reads the output `solutions` file, filters for animal genetic effects (`effect == 2`), maps renumbered IDs back to original `AlphaSimR` animal IDs via `renadd02.ped`, and returns EBV-ranked tables for males and females along with updated cumulative datasets.

---

### 4. `mate_from_ebv(pop, ebv_res, SP)`
* **Purpose:** To execute **directional truncation selection** by mating only the highest EBV-ranked males and females from `run_blup_fnc()` to produce Generations 5 through 11.
* **How it Works:**
  1. Extracts the top `20` males (`head(ebv_res$male$animal_id, nMale)`) and top `200` females (`head(ebv_res$female$animal_id, nFemale)`) sorted in descending order of EBV.
  2. Matches their original IDs back to the `AlphaSimR` population object (`pop`).
  3. Pairs them in a `1:10` sire-to-dam mating matrix (`crsplan`) and generates `4` progeny per dam (`800` total offspring) via `makeCross2()`.

---

### 5. `estimate_gen10_vce(target_dir)`
* **Purpose:** To estimate post-selection variance components (`Va`, `Vc`, `Ve`) at Generation 10 using **AI-REML** in `BLUPF90+`, allowing comparison against base-population parameters to evaluate how 7 generations of EBV selection affect genetic and environmental variances.
* **How it Works:**
  1. Navigates into a replicate's `gen10` folder (which holds the accumulated dataset from Generations 4–10) and writes `bluppar.txt` configured with `OPTION method VCE`.
  2. Removes any old `blupf90.log` file and runs `blupf90+.exe` using `bluppar.txt`.
  3. Parses the final converged estimates for additive genetic variance (`Va`), common maternal environmental variance (`Vc`), and residual variance (`Ve`) from `blupf90.log` using regex pattern matching (`grep`) and returns them as a structured data frame.

---

### Summary Table

| Function Name | Stage Used | Core Role |
| :--- | :--- | :--- |
| **`makenextgen()`** | Gen 1–3 | Random mating of 20 sires × 200 dams (`800` progeny/gen) |
| **`makepheno()`** | Gen 0–10 | Manually adds dam-specific common maternal effect (`c²`) since `AlphaSimR` lacks native CEE support |
| **`run_blup_fnc()`** | Gen 4–10 | Automates file export, `renumf90` + `blupf90+` execution, ID mapping, and EBV ranking |
| **`mate_from_ebv()`** | Gen 4–10 | Truncation selection and mating of top 20 EBV males × top 200 EBV females |
| **`estimate_gen10_vce()`** | Gen 10 | Runs AI-REML (`OPTION method VCE`) in `blupf90+` and extracts converged `Va`, `Vc`, and `Ve` |
