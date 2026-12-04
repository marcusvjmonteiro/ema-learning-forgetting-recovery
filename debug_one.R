# Runs one small replication (arm 1) and prints errors with call stack. For debugging only.
for (f in c("m3_generator.R", "stan_data.R", "fit_models.R", "pilot_config.R", "pilot.R")) source(file.path("R", f))
m <- compile_models("stan")
r <- run_replication(MINI, "arm1", 1, m)
print(unique(r$error))
print(dim(r))
