# EXPLORATÓRIO. Refits do M3 (m3_hier_r1_rs) no braço 2 do piloto 1, via funções de R/pilot.R. NÃO usa run_pilot.R.
# Idempotente: pula ajustes já salvos em diagnostico/fits/. Uso: Rscript diagnostico/run_refits.R
for (f in c("m3_generator.R", "stan_data.R", "fit_models.R", "pilot_config.R", "pilot.R")) source(file.path("R", f))
source("diagnostico/lib.R")
suppressPackageStartupMessages(library(cmdstanr))
cfg <- pilot_budget_cfg(PILOT)
stopifnot(cfg$fit$iter_warmup == 1000L, cfg$fit$iter_sampling == 2000L, cfg$fit$adapt_delta == 0.95, cfg$fit$chains == 4L,
          identical(PILOT$fit$iter_sampling, 1000L))            # PILOT intocado
arm <- PILOT$arms$arm2
mods <- compile_models("stan", m3_file = "m3_hier_r1_rs.stan")
sel <- read.csv("diagnostico/selecao.csv", stringsAsFactors = FALSE)
fal <- sel$rep[sel$grupo == "FALHA"]; ctl <- sel$rep[sel$grupo == "CONTROLE"]
# Ordem: o 1º trabalho é o teste de fumaça (FALHA 1, semente original). Depois, pares (orig, orig+1000) por falha, e 2 controles a cada 5 falhas.
jobs <- list(); ci <- 1L
for (k in seq_along(fal)) {
  jobs[[length(jobs) + 1]] <- list(rep = fal[k], off = 0L, grupo = "FALHA")
  jobs[[length(jobs) + 1]] <- list(rep = fal[k], off = 1000L, grupo = "FALHA")
  if (k %% 5 == 0) for (j in 1:2) if (ci <= length(ctl)) { jobs[[length(jobs) + 1]] <- list(rep = ctl[ci], off = 0L, grupo = "CONTROLE"); ci <- ci + 1L }
}
while (ci <= length(ctl)) { jobs[[length(jobs) + 1]] <- list(rep = ctl[ci], off = 0L, grupo = "CONTROLE"); ci <- ci + 1L }
cat(sprintf("[refits] %d ajustes na fila\n", length(jobs)))

for (jb in jobs) {
  out <- sprintf("diagnostico/fits/%s_rep%03d_s%d.rds", tolower(jb$grupo), jb$rep, jb$off)
  if (file.exists(out)) next
  t0 <- Sys.time()
  sm <- sim_arm(PILOT, arm, jb$rep)
  seed0 <- rep_seed(PILOT, arm$cell_id, jb$rep); seed <- as.integer(seed0 + jb$off)
  sd_ <- build_stan_data_m3(sm$panel, default_priors(PILOT$dt, PILOT$prior_dt_guess)); sd_$grainsize <- 10L
  res <- tryCatch({
    fit <- fit_model(mods$m3, sd_, chains = cfg$fit$chains, iter_warmup = cfg$fit$iter_warmup, iter_sampling = cfg$fit$iter_sampling,
                     seed = seed, adapt_delta = cfg$fit$adapt_delta, threads_per_chain = cfg$fit$threads_per_chain)
    runtime <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    pp <- tryCatch(postprocess(fit, cfg$fit$iter_sampling * cfg$fit$chains, cfg$fit[c("iter_warmup", "iter_sampling", "adapt_delta", "chains", "threads_per_chain")]),
                   error = function(e) { dir.create("/root/fit_raw", showWarnings = FALSE); fit$save_object(sprintf("/root/fit_raw/%s_rep%03d_s%d.rds", jb$grupo, jb$rep, jb$off)); stop(e) })
    c(list(ok = TRUE, grupo = jb$grupo, rep = jb$rep, seed = seed, seed_offset = jb$off, scheme = sm$scheme,
           n_signals = nrow(sm$panel) / cfg$N, n_occ = mean(tapply(sm$panel$y == 1, sm$panel$person, sum)), runtime_s = runtime), pp)
  }, error = function(e) list(ok = FALSE, grupo = jb$grupo, rep = jb$rep, seed = seed, seed_offset = jb$off, error = conditionMessage(e)))
  saveRDS(res, paste0(out, ".tmp")); file.rename(paste0(out, ".tmp"), out)
  cat(sprintf("[%s] %s rep %d off %d: %s %.0fs\n", format(Sys.time(), "%H:%M:%S"), jb$grupo, jb$rep, jb$off,
              if (res$ok) paste("conv_loc =", res$converged_loc) else paste("ERRO", res$error), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
cat("[refits] fim\n")
