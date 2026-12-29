## Trait Parameterization & Literature Reference

### Source Publication
* **Title:** Genetic analysis of body weights and average daily weight gains of Black Bengal goats
* **Authors:** M. Karunakaran, I. Gayari, Sylvia Lalhmingmawii, D. Sarkar, B. Singh, and Ajoy Mandal
* **Journal:** *Indian Journal of Dairy Science*, Vol. 78, No. 1, pp. 98–102 (2025)
* **DOI:** [10.33785/IJDS.2025.v78i01.015](https://doi.org/10.33785/IJDS.2025.v78i01.015)

---

### Target Trait
* **Trait Name:** Average Daily Weight Gain (**ADG**, in g/day) in Black Bengal Goats
* **Evaluated Growth Intervals:** Pre-weaning (`ADG0-3M`) and post-weaning (`ADG3-6M`, `ADG6-9M`, `ADG9-12M`)

---

### Summary of Extracted Simulation Parameters

| Parameter | Derived Value | Unit |
| :--- | :---: | :---: |
| **Overall Mean ADG** ($\mu$) | **26.47** | g/day |
| **Sex Effect** (Male − Female Difference) | **5.47** | g/day |
| **Phenotypic Standard Deviation** ($\text{SD}_p$) | **11.63** | g/day |

---

### Parameter Derivation Methodology

To establish baseline phenotypic parameters for a single generalized ADG trait across the 12-month growth period, values were aggregated from **Table 2** (Least-squares means) and **Table 3** (Variance components) of Karunakaran et al. (2025):

| Growth Interval | Overall Mean (g/day) | Male Mean (g/day) | Female Mean (g/day) | Sex Diff (M − F, g/day) | Phenotypic Variance ($\sigma_p^2$) | Phenotypic SD ($\sqrt{\sigma_p^2}$, g/day) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **ADG0-3M** (0–3 mo) | 23.68 | 24.59 | 22.78 | 1.81 | 44.15 | 6.64 |
| **ADG3-6M** (3–6 mo) | 31.80 | 35.23 | 28.38 | 6.85 | 138.30 | 11.76 |
| **ADG6-9M** (6–9 mo) | 23.72 | 28.01 | 19.42 | 8.59 | 194.94 | 13.96 |
| **ADG9-12M** (9–12 mo) | 26.68 | 28.99 | 24.36 | 4.63 | 199.91 | 14.14 |
| **Mean Across Intervals** | **26.47** | **29.21** | **23.74** | **5.47** | — | **11.63** |

#### Calculation Steps

1. **Overall Mean ADG** ($\mu = 26.47\text{ g/day}$):  
   Computed as the unweighted arithmetic mean of the four overall least-squares means reported in Table 2:

   $$\mu = \frac{23.68 + 31.80 + 23.72 + 26.68}{4} = 26.47\text{ g/day}$$

2. **Male–Female Average Difference** ($5.47\text{ g/day}$):  
   Calculated by taking the sex difference (Male − Female) within each age interval from Table 2 and averaging across all four intervals:

   $$\Delta_{\text{sex}} = \frac{1.81 + 6.85 + 8.59 + 4.63}{4} = 5.47\text{ g/day}$$

3. **Phenotypic Standard Deviation** ($\text{SD}_p = 11.63\text{ g/day}$):  
   Since the source paper reports phenotypic variance ($\sigma_p^2$) rather than standard deviation in Table 3, each interval's phenotypic variance was first converted to standard deviation ($\text{SD}_p = \sqrt{\sigma_p^2}$), and the resulting four values were averaged:

   $$\text{SD}_p = \frac{\sqrt{44.15} + \sqrt{138.30} + \sqrt{194.94} + \sqrt{199.91}}{4} = \frac{6.64 + 11.76 + 13.96 + 14.14}{4} = 11.63\text{ g/day}$$
