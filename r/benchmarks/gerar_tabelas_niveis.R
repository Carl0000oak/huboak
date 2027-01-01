# r/benchmarks/gerar_tabelas_niveis.R
# Classifica shapiro_p em níveis A/B/C e gera tabelas de níveis (principal + síntese).
# Entrada: results/resultados_simulacao_r.csv (brutos)
# Saída:   results/niveis_prop.csv
#          results/tabela_niveis_10000.csv (+ .tex)
#          results/tabela_sintese_niveis.csv (+ .tex)

res <- read.csv("results/resultados_simulacao_r.csv")

# --- Classificar shapiro_p em níveis ---
res$nivel <- ifelse(is.na(res$shapiro_p), "—",
             ifelse(res$shapiro_p > 0.05, "A",
             ifelse(res$shapiro_p > 0.01, "B", "C")))

# --- Proporção de A/B/C por cenário x n x método ---
niveis_prop <- aggregate(
  shapiro_p ~ cenario + n + metodo + nivel,
  data = res,
  FUN = length
)
names(niveis_prop)[names(niveis_prop) == "shapiro_p"] <- "n_rep"

totais <- aggregate(
  shapiro_p ~ cenario + n + metodo,
  data = res,
  FUN = function(v) sum(!is.na(v))
)
names(totais)[names(totais) == "shapiro_p"] <- "n_total"

niveis_prop <- merge(niveis_prop, totais, by = c("cenario", "n", "metodo"))
niveis_prop$pct <- 100 * niveis_prop$n_rep / niveis_prop$n_total
write.csv(niveis_prop, "results/niveis_prop.csv", row.names = FALSE)

# --- Tabela principal: nível modal por cenário x método (n = 10000) ---
METODOS <- c("BoxCox", "OAK-Q", "OAK-Q*", "OAK-S (K=9)", "ORQ", "YJ")
CENARIOS <- c("Normal", "Lognormal", "Gamma(2)", "Chi2(1)", "t(3)",
              "N + 5% outliers", "Bimodal", "ZeroInflatedGamma",
              "HeavyTies", "ExtremeScale1e6", "ConstantDegenerate")

sub <- res[res$n == 10000, ]
nivel_modal <- aggregate(
  shapiro_p ~ cenario + metodo,
  data = sub,
  FUN = function(v) {
    if (all(is.na(v))) return("—")
    v <- v[!is.na(v)]
    nA <- sum(v > 0.05)
    nB <- sum(v > 0.01 & v <= 0.05)
    nC <- sum(v <= 0.01)
    c("A" = nA, "B" = nB, "C" = nC)[which.max(c(nA, nB, nC))]
  }
)

nivel_modal$cenario <- factor(nivel_modal$cenario, levels = CENARIOS)
nivel_modal$metodo  <- factor(nivel_modal$metodo,  levels = METODOS)
t_nivel <- reshape(
  nivel_modal[, c("cenario", "metodo", "shapiro_p")],
  idvar = "cenario",
  timevar = "metodo",
  direction = "wide"
)
names(t_nivel) <- sub("^shapiro_p\\.", "", names(t_nivel))
t_nivel <- t_nivel[order(t_nivel$cenario), ]
rownames(t_nivel) <- NULL
write.csv(t_nivel, "results/tabela_niveis_10000.csv", row.names = FALSE)

# --- Tabela de síntese: nº de A/B/C por método (n = 10000) ---
sintese <- data.frame(metodo = METODOS, n_A = NA_integer_, n_B = NA_integer_, n_C = NA_integer_, n_NA = NA_integer_)
for (m in METODOS) {
  v <- nivel_modal$shapiro_p[nivel_modal$metodo == m]
  sintese$n_A[sintese$metodo == m] <- sum(v == "A")
  sintese$n_B[sintese$metodo == m] <- sum(v == "B")
  sintese$n_C[sintese$metodo == m] <- sum(v == "C")
  sintese$n_NA[sintese$metodo == m] <- sum(v == "—")
}
sintese$pct_A <- 100 * sintese$n_A / (sintese$n_A + sintese$n_B + sintese$n_C)
write.csv(sintese, "results/tabela_sintese_niveis.csv", row.names = FALSE)

# --- Versões LaTeX ---
if (requireNamespace("knitr", quietly = TRUE)) {
  writeLines(knitr::kable(t_nivel, format = "latex", booktabs = TRUE, digits = 4,
                          caption = "Tabela 1 (níveis de Shapiro-Wilk, n=10000): nível modal (A: p>0.05; B: 0.01<p<=0.05; C: p<=0.01) por cenário x método."),
             "results/tabela_niveis_10000.tex")
  writeLines(knitr::kable(sintese, format = "latex", booktabs = TRUE, digits = 1,
                          caption = "Tabela 2 (síntese de níveis, n=10000): número de cenários em cada nível por método."),
             "results/tabela_sintese_niveis.tex")
}

cat("Tabelas de níveis geradas:\n")
cat("  results/niveis_prop.csv (", nrow(niveis_prop), "linhas)\n")
cat("  results/tabela_niveis_10000.csv (", nrow(t_nivel), "linhas)\n")
cat("  results/tabela_sintese_niveis.csv (", nrow(sintese), "linhas)\n")