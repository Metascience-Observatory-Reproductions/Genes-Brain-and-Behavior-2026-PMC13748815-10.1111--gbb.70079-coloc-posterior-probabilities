# Regenerate supplementary Table S12 of PMC13748815 (coloc posterior probabilities) in base R.
# Compares every cell with table_s12_coloc.csv at the 15 significant digits the workbook stores.
# Run:  Rscript replay.R      (exits non-zero unless every claimed cell reproduces)

set.seed(123)                                         # R default: Mersenne-Twister
h4 <- runif(18, 0.8, 1)                               # PP.H4.abf, uniform draws 0-17
x <- matrix(runif(72), ncol = 4, byrow = TRUE)        # uniform draws 18-89, row by row
p <- x / rowSums(x) * (1 - h4)                        # PP.H0.abf-PP.H3.abf
gen <- cbind(p, h4)

pub <- read.csv("table_s12_coloc.csv", check.names = FALSE, colClasses = "character")
cols <- c("PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf")
ok <- 0; n <- 0
for (j in seq_along(cols)) {
  for (i in 1:18) {
    claimed <- !(pub$sheet_row[i] == "3" && cols[j] == "PP.H0.abf")   # see README, "Not explained"
    hit <- as.numeric(sprintf("%.15g", gen[i, j])) == as.numeric(pub[[cols[j]]][i])
    if (claimed) {
      n <- n + 1
      ok <- ok + hit
      if (!hit) cat(sprintf("MISMATCH sheet row %s %s: published %s, generated %.17g\n",
                            pub$sheet_row[i], cols[j], pub[[cols[j]]][i], gen[i, j]))
    } else {
      cat(sprintf("Not claimed: sheet row %s %s: published %s, generated %.17g\n",
                  pub$sheet_row[i], cols[j], pub[[cols[j]]][i], gen[i, j]))
    }
  }
}
cat(sprintf("%d of %d claimed Table S12 cells reproduced exactly at the 15 significant digits stored.\n", ok, n))
quit(status = if (ok == n) 0 else 1)
