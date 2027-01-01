# r/benchmarks/gerar_tabelas_manuscrito.R
res <- read.csv("results/summary_tabela1.csv")
rt  <- read.csv("results/summary_roundtrip.csv")

METODOS <- c("BoxCox", "OAK-Q", "OAK-Q*", "OAK-S (K=9)", "ORQ", "YJ")
CENARIOS <- c("Normal", "Lognormal", "Gamma(2)", "Chi2(1)", "t(3)",
              "N + 5% outliers", "Bimodal", "ZeroInflatedGamma",
              "HeavyTies", "ExtremeScale1e6", "ConstantDegenerate")

pivot_metrica <- function(df, metrica, cenarios, metodos) {
  df$cenario <- factor(df$cenario, levels = cenarios)
  df$metodo  <- factor(df$metodo,  levels = metodos)
  wide <- reshape(
    df[, c("cenario", "n", "metodo", metrica)],
    idvar = c("cenario", "n"),
    timevar = "metodo",
    direction = "wide"
  )
  names(wide) <- sub(paste0("^", metrica, "\\."), "", names(wide))
  wide <- wide[order(wide$cenario, wide$n), ]
  rownames(wide) <- NULL
  wide
}

t1_erro <- pivot_metrica(res, "erro_central", CENARIOS, METODOS)
t1_AD   <- pivot_metrica(res, "AD",           CENARIOS, METODOS)
t1_shap <- pivot_metrica(res, "shapiro_p",    CENARIOS, METODOS)

write.csv(t1_erro, "results/tabela1_erro_central.csv", row.names = FALSE)
write.csv(t1_AD,   "results/tabela1_AD.csv",           row.names = FALSE)
write.csv(t1_shap, "results/tabela1_shapiro_p.csv",    row.names = FALSE)

rt$cenario <- factor(rt$cenario, levels = CENARIOS)
rt$star    <- factor(rt$star,    levels = c("FALSE", "TRUE"))
t2 <- reshape(
  rt[, c("cenario", "n", "star", "erro_rel_max_ida_volta")],
  idvar = c("cenario", "n"),
  timevar = "star",
  direction = "wide"
)
names(t2) <- sub("^erro_rel_max_ida_volta\\.", "roundtrip_", names(t2))
t2 <- t2[order(t2$cenario, t2$n), ]
rownames(t2) <- NULL
write.csv(t2, "results/tabela2_roundtrip.csv", row.names = FALSE)

if (requireNamespace("knitr", quietly = TRUE)) {
  writeLines(knitr::kable(t1_erro, format = "latex", booktabs = TRUE, digits = 4,
                          caption = "Tabela 1 (erro_central): mediana por cenÃ¡rio x n x mÃ©todo."),
             "results/tabela1_erro_central.tex")
  writeLines(knitr::kable(t1_AD, format = "latex", booktabs = TRUE, digits = 4,
                          caption = "Tabela 1 (AD): mediana por cenÃ¡rio x n x mÃ©todo."),
             "results/tabela1_AD.tex")
  writeLines(knitr::kable(t1_shap, format = "latex", booktabs = TRUE, digits = 4,
                          caption = "Tabela 1 (shapiro_p): mediana por cenÃ¡rio x n x mÃ©todo."),
             "results/tabela1_shapiro_p.tex")
  writeLines(knitr::kable(t2, format = "latex", booktabs = TRUE, digits = 4,
                          caption = "Tabela 2 (round-trip): mediana por cenÃ¡rio x n x star."),
             "results/tabela2_roundtrip.tex")
}

cat("Tabelas geradas:\n")
cat("  results/tabela1_erro_central.csv (", nrow(t1_erro), "linhas)\n")
cat("  results/tabela1_AD.csv (", nrow(t1_AD), "linhas)\n")
cat("  results/tabela1_shapiro_p.csv (", nrow(t1_shap), "linhas)\n")
cat("  results/tabela2_roundtrip.csv (", nrow(t2), "linhas)\n")
cat("  + versÃµes .tex (se knitr disponÃ­vel)\n")
