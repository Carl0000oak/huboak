# r/benchmarks/consolidar_resumos.R
# Agrega resultados_simulacao_r.csv por cenario x n x metodo (mediana).
# Usa split + lapply para garantir que TODOS os grupos apareçam (132 = 11 x 2 x 6),
# incluindo ConstantDegenerate (que tem AD/shapiro_p = NA).

res <- read.csv("results/resultados_simulacao_r.csv")
rt  <- read.csv("results/ida_volta_oakq_r.csv")

# --- Tabela 1: erro_central, AD, shapiro_p, falha_pct ---
# split + lapply (garante todos os grupos)
grupos <- split(res, list(res$cenario, res$n, res$metodo), drop = FALSE)
agg <- do.call(rbind, lapply(grupos, function(g) {
  if (nrow(g) == 0) return(NULL)
  data.frame(
    cenario = g$cenario[1],
    n = g$n[1],
    metodo = g$metodo[1],
    erro_central = if (all(is.na(g$erro_central))) NA_real_ else median(g$erro_central, na.rm = TRUE),
    AD = if (all(is.na(g$AD))) NA_real_ else median(g$AD, na.rm = TRUE),
    shapiro_p = if (all(is.na(g$shapiro_p))) NA_real_ else median(g$shapiro_p, na.rm = TRUE),
    falha_pct = 100 * mean(g$falha, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}))
rownames(agg) <- NULL
agg <- agg[order(agg$cenario, agg$n, agg$metodo), ]

write.csv(agg, "results/summary_tabela1.csv", row.names = FALSE)

# --- Tabela 2: round-trip (mediana por cenario x n x star) ---
grupos_rt <- split(rt, list(rt$cenario, rt$n, rt$star), drop = FALSE)
agg_rt <- do.call(rbind, lapply(grupos_rt, function(g) {
  if (nrow(g) == 0) return(NULL)
  data.frame(
    cenario = g$cenario[1],
    n = g$n[1],
    star = g$star[1],
    erro_rel_max_ida_volta = if (all(is.na(g$erro_rel_max_ida_volta))) NA_real_
                             else median(g$erro_rel_max_ida_volta, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}))
rownames(agg_rt) <- NULL
agg_rt <- agg_rt[order(agg_rt$cenario, agg_rt$n, agg_rt$star), ]

write.csv(agg_rt, "results/summary_roundtrip.csv", row.names = FALSE)

cat("Resumos gerados:\n")
cat("  results/summary_tabela1.csv (", nrow(agg), "linhas)\n")
cat("  results/summary_roundtrip.csv (", nrow(agg_rt), "linhas)\n")
cat("Cenarios:", length(unique(res$cenario)), "\n")
cat("Metodos:", length(unique(res$metodo)), "\n")