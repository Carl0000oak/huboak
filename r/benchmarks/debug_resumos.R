res <- read.csv("results/resultados_simulacao_r.csv")

cat("=== NAs por cenario (AD) ===\n")
print(tapply(is.na(res$AD), res$cenario, sum))

cat("\n=== NAs por cenario (shapiro_p) ===\n")
print(tapply(is.na(res$shapiro_p), res$cenario, sum))

cat("\n=== NAs por metodo (AD) ===\n")
print(tapply(is.na(res$AD), res$metodo, sum))

cat("\n=== NAs por metodo (shapiro_p) ===\n")
print(tapply(is.na(res$shapiro_p), res$metodo, sum))

cat("\n=== Linhas com AD NA (primeiras 10) ===\n")
print(head(res[is.na(res$AD), c("cenario", "n", "metodo", "AD", "shapiro_p")], 10))