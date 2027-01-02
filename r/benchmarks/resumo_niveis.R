# resumo_niveis.R — gera SÓ o resumo (2 tabelas) a partir dos brutos
res <- read.csv("results/resultados_simulacao_r.csv")

res$nivel <- ifelse(is.na(res$shapiro_p), "—",
             ifelse(res$shapiro_p > 0.05, "A",
             ifelse(res$shapiro_p > 0.01, "B", "C")))

sub <- res[res$n == 10000, ]
t1 <- aggregate(
  shapiro_p ~ cenario + metodo,
  data = sub,
  FUN = function(v) 100 * mean(v > 0.05, na.rm = TRUE)
)
names(t1)[names(t1) == "shapiro_p"] <- "pct_A"

METODOS <- c("BoxCox", "OAK-Q", "OAK-Q*", "OAK-S (K=9)", "ORQ", "YJ")
CENARIOS <- c("Normal", "Lognormal", "Gamma(2)", "Chi2(1)", "t(3)",
              "N + 5% outliers", "Bimodal", "ZeroInflatedGamma",
              "HeavyTies", "ExtremeScale1e6", "ConstantDegenerate")
t1$cenario <- factor(t1$cenario, levels = CENARIOS)
t1$metodo  <- factor(t1$metodo,  levels = METODOS)
t1_wide <- reshape(t1, idvar = "cenario", timevar = "metodo", direction = "wide")
names(t1_wide) <- sub("^pct_A\\.", "", names(t1_wide))
t1_wide <- t1_wide[order(t1_wide$cenario), ]
rownames(t1_wide) <- NULL

t2 <- data.frame(metodo = METODOS, n_cenarios_80 = NA_integer_)
for (m in METODOS) {
  v <- t1_wide[[m]]
  t2$n_cenarios_80[t2$metodo == m] <- sum(v >= 80, na.rm = TRUE)
}
t2 <- t2[order(-t2$n_cenarios_80), ]

write.csv(t1_wide, "results/resumo_tabela1_pctA.csv", row.names = FALSE)
write.csv(t2, "results/resumo_tabela2_ranking.csv", row.names = FALSE)

if (requireNamespace("knitr", quietly = TRUE)) {
  writeLines(knitr::kable(t1_wide, format = "latex", booktabs = TRUE, digits = 1,
                          caption = "Tabela 1 (% de A, Shapiro-Wilk p > 0.05, n = 10000): proporção de replicas por cenario x metodo."),
             "results/resumo_tabela1_pctA.tex")
  writeLines(knitr::kable(t2, format = "latex", booktabs = TRUE, digits = 0,
                          caption = "Tabela 2 (ranking): numero de cenarios com >= 80% A por metodo."),
             "results/resumo_tabela2_ranking.tex")
}

cat("\n=== TABELA 1: % de A (Shapiro-Wilk p > 0.05), n = 10000 ===\n")
print(t1_wide, row.names = FALSE)
cat("\n=== TABELA 2: ranking (nº de cenários com >= 80% A, de 10) ===\n")
print(t2, row.names = FALSE)
cat("\nArquivos salvos: results/resumo_tabela1_pctA.csv, results/resumo_tabela2_ranking.csv\n")