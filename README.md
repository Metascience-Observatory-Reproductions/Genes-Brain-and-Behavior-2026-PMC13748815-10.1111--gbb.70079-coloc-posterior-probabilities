# Reproducing data in "Multi‐Omics Mendelian Randomization Prioritizes Candidate Druggable Genes for Major Depressive Disorder" with a random number generator

**Summary**

- In supplementary Table S12 ("The results of the coloc analysis between candidate gene/protein and GWAS data"), 89 of the 90 posterior-probability cells are reproduced exactly, at the 15 significant digits the workbook stores, by R's default random-number generator after `set.seed(123)`. The 90th cell differs by one unit in the 15th significant digit.
- The recipe is `runif(18, 0.8, 1)` for the `PP.H4.abf` column, then `matrix(runif(72), ncol = 4, byrow = TRUE)` scaled so that each row's four values add up to `1 - PP.H4.abf`, for `PP.H0.abf`–`PP.H3.abf`. The draws run on without a gap: 0–17, then 18–89.
- The paper presents these values as the output of a Bayesian colocalization analysis run with the R package `coloc`, and uses PPH4 > 0.80 as a requirement for every prioritized gene. No statement that they are simulated or illustrative was found.
- Every PPH4 value quoted in the Results (nine values, 0.82–0.99) is a reproduced cell rounded to 2 decimals. The range 0.8–1 of the `runif` call places all 18 values above the paper's 0.80 cut-off.

## Paper

Huijing Zhou, Qiang Liu, Hao Yan, Guixiang Jin, Wei Zhou, Xiaomin Yin, Nai Wang, Minhui Zheng, Haihong Zheng, Yiming Wu. "Multi‐Omics Mendelian Randomization Prioritizes Candidate Druggable Genes for Major Depressive Disorder". *Genes, Brain, and Behavior* 2026; 25(6): e70079. DOI: [10.1111/gbb.70079](https://doi.org/10.1111/gbb.70079). Europe PMC: [PMC13748815](https://europepmc.org/article/PMC/PMC13748815).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Open the article at [https://doi.org/10.1111/gbb.70079](https://doi.org/10.1111/gbb.70079) or [PMC13748815](https://pmc.ncbi.nlm.nih.gov/articles/PMC13748815/) and download its supporting information (`GBB-25-e70079-s001.zip` on PMC, which contains `gbb70079-sup-0002-TableS1-S15.xlsx`). Open the workbook, go to sheet `Table S12`, and look at cells C3:G20: columns `PP.H0.abf`, `PP.H1.abf`, `PP.H2.abf`, `PP.H3.abf` and `PP.H4.abf`, one row per exposure (`MAPK3_blood_eqtl` in row 3 to `SIGLEC9_brain_pqtl` in row 20). `table_s12_coloc.csv` in this repository is a transcription of the whole sheet (sheet row, `exposure`, `probe` and the five columns), so you can check it against the original.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Genes-Brain-and-Behavior-2026-PMC13748815-10.1111--gbb.70079-coloc-posterior-probabilities.git
   cd Genes-Brain-and-Behavior-2026-PMC13748815-10.1111--gbb.70079-coloc-posterior-probabilities
   ```
3. **Install.** You need Python 3 and NumPy:
   ```
   pip install -r requirements.txt
   ```
   `replay.py` re-implements R's default generator (Mersenne-Twister with R's `set.seed` seeding) on top of NumPy's legacy `RandomState`, whose MT19937 stream has not changed between NumPy versions. For `replay.R` you also need R (any recent version).
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   set.seed(123); runif(18, 0.8, 1); matrix(runif(72), ncol = 4, byrow = TRUE)  (R default generator)
   PP.H4.abf: 18 of 18 cells reproduced (uniform draws 0-17)
   PP.H0.abf: 17 of 17 claimed cells reproduced (share of 1 - PP.H4 from uniform draws 18-89, row by row)
   PP.H1.abf: 18 of 18 claimed cells reproduced (share of 1 - PP.H4 from uniform draws 18-89, row by row)
   PP.H2.abf: 18 of 18 claimed cells reproduced (share of 1 - PP.H4 from uniform draws 18-89, row by row)
   PP.H3.abf: 18 of 18 claimed cells reproduced (share of 1 - PP.H4 from uniform draws 18-89, row by row)
   Not claimed: sheet row 3 (MAPK3_blood_eqtl) PP.H0.abf: published 0.0163097441880257, generated 0.016309744188025648 = 0.0163097441880256 at 15 digits (one unit apart in the 15th significant digit)
   89 of 89 claimed Table S12 cells reproduced exactly at the 15 significant digits stored.
   ```
   Success is the last line `89 of 89 ...` and exit status 0. The script writes `compare.csv` with the published value, the exact generated value and their difference for all 90 cells.
5. **Check it by hand, without this repository's code.** Paste this into a plain R session:
   ```r
   set.seed(123)
   h4 <- runif(18, 0.8, 1)                          # PP.H4.abf, rows 1-18
   x <- matrix(runif(72), ncol = 4, byrow = TRUE)   # one row per table row
   cat(sprintf("%.15g", h4[1:3]), "\n")             # cells G3, G4, G5
   cat(sprintf("%.15g", x[2, ] / sum(x[2, ]) * (1 - h4[2])), "\n")   # cells C4:F4
   ```
   It prints:
   ```
   0.857515504024923 0.957661027088761 0.88179538436234
   0.00904244227169417 0.0140367391327431 0.00925701601960597 0.0100027754871955
   ```
   | printed | published cell (sheet `Table S12`) |
   |---|---|
   | 0.857515504024923 | G3, `MAPK3_blood_eqtl`, `PP.H4.abf` = 0.857515504024923 |
   | 0.957661027088761 | G4, `BTN3A1_blood_eqtl`, `PP.H4.abf` = 0.957661027088761 |
   | 0.88179538436234 | G5, `PSMB9_blood_eqtl`, `PP.H4.abf` = 0.88179538436234 |
   | 0.00904244227169417 | C4, `BTN3A1_blood_eqtl`, `PP.H0.abf` = 0.00904244227169417 |
   | 0.0140367391327431 | D4, `BTN3A1_blood_eqtl`, `PP.H1.abf` = 0.0140367391327431 |
6. **The other language.**
   ```
   Rscript replay.R
   ```
   Its last line is `89 of 89 claimed Table S12 cells reproduced exactly at the 15 significant digits stored.` The 90 values `replay.py` generates are bit-identical to R's (checked against `Rscript` while this repository was built).

## Dataset

Sheet `Table S12` of the supplementary workbook holds the colocalization results for the six prioritized genes: 18 rows, one per gene and exposure dataset (5 blood eQTL, 5 brain eQTL, 6 blood pQTL and 2 brain pQTL rows), with the column names `exposure`, `probe`, `PP.H0.abf`, `PP.H1.abf`, `PP.H2.abf`, `PP.H3.abf` and `PP.H4.abf`, the output names of the `coloc` package's `coloc.abf()`.

- **Title in the workbook and in the article's Supporting information.** "Table S12: The results of the coloc analysis between candidate gene/protein and GWAS data."
- **Methods** (2.4 Bayesian Colocalization). "This is achieved by calculating the posterior probabilities for five different hypotheses". "If the posterior probability PPH4 exceeds 80%, it is considered that the potential druggable genes and MDD share the same genetic variant". "We conducted Bayesian colocalization analysis using the “coloc” package in R"
- **Methods** (2.5 Candidate Gene Selection Criteria). "In addition, all prioritized candidate genes were required to pass Bayesian colocalization analysis with a posterior probability of hypothesis 4 (PPH4) > 0.80, indicating that the genetic association signals for gene expression (or protein abundance) and MDD were likely driven by the same underlying causal variant."
- **Results** (3.7 Colocalization Analysis Results). "Strong evidence of colocalization (PPH4 > 0.8) was observed for all six genes across blood and brain eQTL/pQTL datasets (Table S12). For example, BTN3A1 in blood eQTL showed the highest posterior probability (PPH4 = 0.96), TAPBP in brain eQTL reached PPH4 = 0.98, and MST1 in blood eQTL achieved PPH4 = 0.99."
- **Software** (Methods). "All analyses were performed using R software (version 4.1.2)"
- **Data availability.** "Data available on request from the authors."

The article's text, captions and supporting-information list were searched for `simulat`, `random`, `synthetic`, `seed`, `hypothetical`, `illustrat` and `example`. No sentence describes the Table S12 values as simulated, randomly generated or illustrative; "random" appears only in "Mendelian randomization" and "random‐effects model".

## Finding

```r
set.seed(123)                                   # R's default generator (Mersenne-Twister)

# The 18 rows of Table S12 (sheet rows 3-20), in printed order
exposure <- c("MAPK3_blood_eqtl", "BTN3A1_blood_eqtl", "PSMB9_blood_eqtl",
              "TAPBP_blood_eqtl", "MST1_blood_eqtl", "BTN3A1_brain_eqtl",
              "PSMB9_brain_eqtl", "TAPBP_brain_eqtl", "MAPK3_brain_eqtl",
              "SIGLEC9_brain_eqtl", "BTN3A1_blood_pqtl", "MAPK3_blood_pqtl",
              "MST1_blood_pqtl", "PSMB9_blood_pqtl", "SIGLEC9_blood_pqtl",
              "TAPBP_blood_pqtl", "MST1_brain_pqtl", "SIGLEC9_brain_pqtl")
n_rows <- length(exposure)

# Step 1. PP.H4.abf: one uniform between 0.8 and 1 per row (draws 0-17)
pp_h4 <- runif(n_rows, min = 0.8, max = 1)

# Step 2. Four more uniforms per row, filled row by row (draws 18-89)
x <- matrix(runif(4 * n_rows), ncol = 4, byrow = TRUE)

# Step 3. PP.H0.abf-PP.H3.abf: each row's four draws, scaled so they add up to 1 - PP.H4
pp_h0_h3 <- x / rowSums(x) * (1 - pp_h4)

table_s12 <- data.frame(exposure  = exposure,
                        PP.H0.abf = pp_h0_h3[, 1],
                        PP.H1.abf = pp_h0_h3[, 2],
                        PP.H2.abf = pp_h0_h3[, 3],
                        PP.H3.abf = pp_h0_h3[, 4],
                        PP.H4.abf = pp_h4)
print(cbind(exposure, sapply(table_s12[-1], sprintf, fmt = "%.15g")), quote = FALSE)   # 15 significant digits, as stored
```

- **`PP.H4.abf`.** 18 uniform draws between 0.8 and 1, in printed row order (0.8084–0.9914). The workbook stores 15 significant digits, and all 18 cells equal the generated values at that precision.
- **`PP.H0.abf`–`PP.H3.abf`.** The next 72 uniform draws, four per row in row order, each divided by its row's sum and multiplied by `1 - PP.H4.abf` (unrounded). 71 of the 72 cells equal the generated values at 15 significant digits; the 72nd (C3) is one unit apart in the 15th digit (see "Not explained").
- **Stream positions.** One program: draws 0–17, then 18–89, with nothing skipped. `python recipe_variants.py` shows that among start positions 0–299 and both fill orders (row by row, column by column), only start 18, row by row, matches any `PP.H0`–`PP.H3` cell (71 of 72; every other start matches none).
- **Exact arithmetic.** `runif(18, 0.8, 1)` computes `0.8 + (1 - 0.8) * u`, and `1 - 0.8` is not exactly 0.2 in floating point. Written as `0.8 + 0.2 * u`, the same draws still give all 18 `PP.H4.abf` cells but only 61 of 72 `PP.H0`–`PP.H3` cells; the order `x / rowSums(x) * (1 - H4)` gives 71, the other orders tested 68–69 (`python recipe_variants.py`).
- **Columns not generated.** `exposure` and `probe` are labels (gene, tissue and QTL type; Ensembl IDs or protein names).
- The paper does not say that these values were simulated, illustrative or placeholders.

To run the program and check it against the workbook, see "How to reproduce".

## Published vs generated values

Generated values are rounded to the 15 significant digits the workbook stores. The exact generated values and the differences are in `compare.csv`. The one cell that differs is marked `*`.

<table>
<tr><th rowspan="2">row</th><th rowspan="2">exposure</th><th colspan="2">PP.H0.abf</th><th colspan="2">PP.H1.abf</th><th colspan="2">PP.H2.abf</th><th colspan="2">PP.H3.abf</th><th colspan="2">PP.H4.abf</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>3</td><td>MAPK3_blood_eqtl</td><td>0.0163097441880257</td><td>0.0163097441880256 *</td><td>0.0474740064555277</td><td>0.0474740064555277</td><td>0.0442428850544313</td><td>0.0442428850544313</td><td>0.0344578602770924</td><td>0.0344578602770924</td><td>0.857515504024923</td><td>0.857515504024923</td></tr>
<tr><td>4</td><td>BTN3A1_blood_eqtl</td><td>0.00904244227169417</td><td>0.00904244227169417</td><td>0.0140367391327431</td><td>0.0140367391327431</td><td>0.00925701601960597</td><td>0.00925701601960597</td><td>0.0100027754871955</td><td>0.0100027754871955</td><td>0.957661027088761</td><td>0.957661027088761</td></tr>
<tr><td>5</td><td>PSMB9_blood_eqtl</td><td>0.040845902731361</td><td>0.040845902731361</td><td>0.044605371542314</td><td>0.044605371542314</td><td>0.021708744834094</td><td>0.021708744834094</td><td>0.0110445965298911</td><td>0.0110445965298911</td><td>0.88179538436234</td><td>0.88179538436234</td></tr>
<tr><td>6</td><td>TAPBP_blood_eqtl</td><td>0.00672279338003797</td><td>0.00672279338003797</td><td>0.00629887581475087</td><td>0.00629887581475087</td><td>0.00482175704042945</td><td>0.00482175704042945</td><td>0.00555309296379546</td><td>0.00555309296379546</td><td>0.976603480800986</td><td>0.976603480800986</td></tr>
<tr><td>7</td><td>MST1_blood_eqtl</td><td>0.000198381123437093</td><td>0.000198381123437093</td><td>0.00385093509606217</td><td>0.00385093509606217</td><td>0.00611302444705733</td><td>0.00611302444705733</td><td>0.00174420247467436</td><td>0.00174420247467436</td><td>0.988093456858769</td><td>0.988093456858769</td></tr>
<tr><td>8</td><td>BTN3A1_brain_eqtl</td><td>0.0548588593059219</td><td>0.0548588593059219</td><td>0.0399355274682764</td><td>0.0399355274682764</td><td>0.0246207226351574</td><td>0.0246207226351574</td><td>0.0714735907126579</td><td>0.0714735907126579</td><td>0.809111299877986</td><td>0.809111299877986</td></tr>
<tr><td>9</td><td>PSMB9_brain_eqtl</td><td>0.0363625434541519</td><td>0.0363625434541519</td><td>0.0324181052083638</td><td>0.0324181052083638</td><td>0.0133984839948047</td><td>0.0133984839948047</td><td>0.0121997697332788</td><td>0.0121997697332788</td><td>0.905621097609401</td><td>0.905621097609401</td></tr>
<tr><td>10</td><td>TAPBP_brain_eqtl</td><td>0.00275072127162256</td><td>0.00275072127162256</td><td>0.00550019429216965</td><td>0.00550019429216965</td><td>0.00313952593737336</td><td>0.00313952593737336</td><td>0.0101257496200252</td><td>0.0101257496200252</td><td>0.978483808878809</td><td>0.978483808878809</td></tr>
<tr><td>11</td><td>MAPK3_brain_eqtl</td><td>0.00291843398500853</td><td>0.00291843398500853</td><td>0.0281583869319486</td><td>0.0281583869319486</td><td>0.0508738832158912</td><td>0.0508738832158912</td><td>0.00776229297398689</td><td>0.00776229297398689</td><td>0.910287002893165</td><td>0.910287002893165</td></tr>
<tr><td>12</td><td>SIGLEC9_brain_eqtl</td><td>0.0369844537812786</td><td>0.0369844537812786</td><td>0.0136170391102436</td><td>0.0136170391102436</td><td>0.00840842388356806</td><td>0.00840842388356806</td><td>0.0496671361642204</td><td>0.0496671361642204</td><td>0.891322947060689</td><td>0.891322947060689</td></tr>
<tr><td>13</td><td>BTN3A1_blood_pqtl</td><td>0.0038075190389069</td><td>0.0038075190389069</td><td>0.00159296300904443</td><td>0.00159296300904443</td><td>0.00282939712575917</td><td>0.00282939712575917</td><td>0.000403451756313887</td><td>0.000403451756313887</td><td>0.991366669069976</td><td>0.991366669069976</td></tr>
<tr><td>14</td><td>MAPK3_blood_pqtl</td><td>0.0218477263086195</td><td>0.0218477263086195</td><td>0.0156123249863636</td><td>0.0156123249863636</td><td>0.0463527082806503</td><td>0.0463527082806503</td><td>0.0255204091861714</td><td>0.0255204091861714</td><td>0.890666831238195</td><td>0.890666831238195</td></tr>
<tr><td>15</td><td>MST1_blood_pqtl</td><td>0.018286493471658</td><td>0.018286493471658</td><td>0.018338981843061</td><td>0.018338981843061</td><td>0.0179315823669886</td><td>0.0179315823669886</td><td>0.00992881522771897</td><td>0.00992881522771897</td><td>0.935514127090573</td><td>0.935514127090573</td></tr>
<tr><td>16</td><td>PSMB9_blood_pqtl</td><td>0.0307889184490019</td><td>0.0307889184490019</td><td>0.0256775029424608</td><td>0.0256775029424608</td><td>0.0289814022221329</td><td>0.0289814022221329</td><td>2.5495995122625e-05</td><td>2.5495995122625e-05</td><td>0.914526680391282</td><td>0.914526680391282</td></tr>
<tr><td>17</td><td>SIGLEC9_blood_pqtl</td><td>0.0505200185635861</td><td>0.0505200185635861</td><td>0.0233957971813582</td><td>0.0233957971813582</td><td>0.0403695969847289</td><td>0.0403695969847289</td><td>0.0651296507372036</td><td>0.0651296507372036</td><td>0.820584936533123</td><td>0.820584936533123</td></tr>
<tr><td>18</td><td>TAPBP_blood_pqtl</td><td>0.00512747719728937</td><td>0.00512747719728937</td><td>0.00161980597150082</td><td>0.00161980597150082</td><td>0.00355076951387769</td><td>0.00355076951387769</td><td>0.00973695323696737</td><td>0.00973695323696737</td><td>0.979964994080365</td><td>0.979964994080365</td></tr>
<tr><td>19</td><td>MST1_brain_pqtl</td><td>0.0361171174585956</td><td>0.0361171174585956</td><td>0.0681613336990506</td><td>0.0681613336990506</td><td>0.00889549403885503</td><td>0.00889549403885503</td><td>0.0376085079325668</td><td>0.0376085079325668</td><td>0.849217546870932</td><td>0.849217546870932</td></tr>
<tr><td>20</td><td>SIGLEC9_brain_pqtl</td><td>0.0641959912847864</td><td>0.0641959912847864</td><td>0.0582058939850683</td><td>0.0582058939850683</td><td>0.0577768991509407</td><td>0.0577768991509407</td><td>0.0114093088730354</td><td>0.0114093088730354</td><td>0.808411906706169</td><td>0.808411906706169</td></tr>
</table>

## Supporting observations

From `python checks.py`:

1. **Rows sum to 1.** Each row's five posterior probabilities add up to 1 (largest |sum − 1| = 4.4e-16), as `coloc` output does, and as scaling the four draws to `1 - PP.H4.abf` gives by construction.
2. **Cut-off.** `PP.H4.abf` ranges from 0.8084 to 0.9914, so all 18 values are above the 0.80 threshold the Methods require; `1 - PP.H4.abf` ranges from 0.0086 to 0.1916.
3. **Quoted values.** All nine PPH4 values quoted in section 3.7 (BTN3A1 blood eQTL 0.96, TAPBP brain eQTL 0.98, MST1 blood eQTL 0.99, MAPK3 0.86 and 0.91, PSMB9 0.88 and 0.91, SIGLEC9 0.89 and 0.82) equal the corresponding Table S12 cell rounded to 2 decimals.
4. **"Highest".** The Results say BTN3A1 in blood eQTL "showed the highest posterior probability (PPH4 = 0.96)". In Table S12 that row ranks 6th of 18 (0.9577). The highest is `BTN3A1_blood_pqtl` (0.9914), then `MST1_blood_eqtl` (0.9881).
5. **How `1 - PP.H4` is shared.** On average over the 18 rows, H0, H1, H2 and H3 each take about a quarter of `1 - PP.H4` (means 0.253, 0.265, 0.257, 0.226). PP.H0 + PP.H2, the two hypotheses under which the variant is not associated with Trait 1 (gene expression or protein level, as the Methods define the traits), take 27.4% to 76.9% of it (median 51.7%).
6. **Stored precision.** The workbook (saved by Microsoft Excel) stores the 90 cells as 17-digit text, for example C3 = `1.63097441880257E-2`. All 90 equal their own value rounded to 15 significant digits, which is the precision the replay compares at. (This check reads the workbook from `sources/` and is skipped without it.)
7. **Coverage.** The 18 rows cover the six genes the paper prioritizes (BTN3A1, MAPK3, MST1, PSMB9, SIGLEC9, TAPBP) in 5 blood eQTL, 5 brain eQTL, 6 blood pQTL and 2 brain pQTL exposures.

No figure of the article plots the Table S12 values (Figure 1 is a flow chart of the study; Figures 2 and 3 show the blood and brain eQTL/pQTL analyses), so there is no figure comparison.

## Not explained

- **Cell C3** (`MAPK3_blood_eqtl`, `PP.H0.abf`). Published 0.0163097441880257; the recipe gives 0.016309744188025648, which is 0.0163097441880256 at 15 significant digits. The next larger double, 0.01630974418802565, would give the published digits, so the two differ by one unit in the last place of the computation. The three arithmetic orders tested and both forms of the `PP.H4` mapping do not give the published digit (`python recipe_variants.py`). The cell is not counted as reproduced; the other 17 cells of its column and the other four cells of its row are.
- The rngdetect screen tested 2,105 numeric sequences from the workbook's 15 data sheets and matched only `PP.H4.abf` of Table S12. `PP.H0.abf`–`PP.H3.abf` are not an affine map of single draws, so the screen could not match them; the match comes from this repository's `replay.py`. No other sheet was found to follow the same stream.

## Open checks

- No earlier version (preprint, thesis or conference paper) was found by a Europe PMC search for the title words and the first and senior authors.
- The input data for `coloc` (the eQTL/pQTL and FinnGen R9 summary statistics around each gene) are public. Running `coloc.abf()` on them for these 18 gene–dataset pairs and comparing with Table S12 was not done here.
- The MR results in Tables S8–S11 and the Phe-MR results in Table S15 were screened (no match) but not recomputed.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-22).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper presents as data or results exactly from a standard random-number generator with a well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors probably used that language), so you do not need to trust any detection tool: run them and compare the output with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every cell it reports as reproduced equals the published value, and any published cell that does not reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's output. It does not show how they got there. There can be innocent explanations, such as a placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed anonymisation. The sections above state what the paper says about the values and what is still unexplained.

## Technical notes

- R's Mersenne-Twister uses the same MT19937 twist and tempering as NumPy's `RandomState`. Only the seeding differs. `set.seed(s)` applies the step `s <- 69069 * s + 1` 50 times, then fills one index word and 624 state words with the same step and sets the index to 624. Each 32-bit output `y` becomes `y * 2^-32`.
- `runif(n, a, b)` returns `a + (b - a) * u`; with `a = 0.8`, `b = 1` the factor `b - a` is 0.19999999999999996, which matters at the 15th digit of `1 - PP.H4.abf` (see "Finding").
- R's `rowSums` accumulates in long double. For these 18 rows the long-double and double sums round to the same double; `replay.py` asserts this.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | gbb70079-sup-0002-TableS1-S15.xlsx, sheet Table S12, column PP.H4.abf | — (R's generator) | R: `set.seed(123)`, then `runif(18, 0.8, 1.0)` | 0–17 | 18 of 18 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `table_s12_coloc.csv` | sheet `Table S12` transcribed in full (sheet row, `exposure`, `probe`, `PP.H0.abf`–`PP.H4.abf`) |
| `replay.py` | regenerates the five columns with NumPy only (R's generator ported), writes `compare.csv`, exits non-zero on any mismatch |
| `replay.R` | the same recipe in base R |
| `checks.py` | generator-free checks: row sums, cut-off, quoted values, stored precision |
| `recipe_variants.py` | arithmetic variants and stream start positions for `PP.H0.abf`–`PP.H3.abf` |
| `compare.csv` | published, exact generated value and diff for each of the 90 cells, written by `replay.py` |
| `requirements.txt` | `numpy` |
| `sources/` | the supplementary workbook; not committed |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python recipe_variants.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Funding). "This study was supported by Research Project of Yangpu District Technical Committee and Health Commission in Shanghai (YPGWQ202505, YPM202315, YPQ202405)."
