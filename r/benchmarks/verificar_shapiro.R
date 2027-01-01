r <- read.csv("results/summary_tabela1.csv")
x <- r[r$n == 10000, "shapiro_p"]
cat("n=10000 shapiro_p todos NA?", all(is.na(x)), "\n")