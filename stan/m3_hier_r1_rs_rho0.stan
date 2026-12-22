// M3 R1, reduce_sum form, with the between-person correlation rho FIXED AT 0 (diagonal covariance of alpha, log delta).
// Exploratory refit for manuscript v2 (spec: estudo2/reajuste_rho0.md). Everything else identical to m3_hier_r1_rs.stan:
// likelihood, priors on the other parameters, non-centred parameterisation, data fields. Only rho and its prior are removed.
// Note: the generating value in Studies 2 and 2b is rho = 0, so this model is correctly specified there and favoured.
// M3 R1, computational form of m3_hier_r1.stan (SAME statistical model): within-chain parallelism over persons with reduce_sum.
// Likelihood, priors and parameters identical to m3_hier_r1.stan; only the sum over persons is split into slices
// of whole persons (rows of one person are contiguous because pid is sorted), so the recursion never crosses a slice.
// Without STAN_THREADS (or with 1 thread) it runs serially. Equivalence evidence: docs/equivalencia_rs.md.
// Extra data field: grainsize (computational only). Extra edit vs the efficiency-dev variant: dt_eff (see transformed data).
functions {
  real partial_ll(array[] int person_slice, int start, int end, array[] int row_start, array[] int row_end,
                  array[] int pid, array[] int y, vector dt, vector zprev_v, vector keep,
                  vector beta_p, vector alpha_p, vector delta_p) {
    int r0 = row_start[start];
    int r1 = row_end[end];
    int n = r1 - r0 + 1;
    array[n] int ps = pid[r0:r1];
    vector[n] decay = exp(-(delta_p[ps] .* dt[r0:r1])) .* keep[r0:r1];
    vector[n] aj = alpha_p[ps] .* zprev_v[r0:r1];
    vector[n] hvec;
    real hh = 0;
    for (m in 1:n) {
      hh = (hh + aj[m]) * decay[m];
      hvec[m] = hh;
    }
    return bernoulli_logit_lpmf(y[r0:r1] | beta_p[ps] + hvec);
  }
}
// M3 hierárquico, regime R1 (marcas observadas, sem erro; sem saturação).
// Verossimilhança exata condicional ao histórico etiquetado (formalização v3, Prop. 3.1):
//   logit P(y_m = 1) = beta_i + H_m,   H_m = (H_{m-1} + alpha_i * zprev_m) * exp(-delta_i * dt_m)
// onde zprev_m = 1 se o sinal anterior da mesma pessoa foi ocorrência de j com marca K=1 (alpha(0)=0).
// Equivale à soma  sum_m alpha * exp(-delta (t - tau_m))  (checado em tests/testthat/test_stan_m3.R).
// Parâmetros individuais não centrados; (alpha_i, log delta_i) normal bivariada com correlação rho.
// Os hiperparâmetros das priors vêm como dados para permitir a análise de sensibilidade a prior.
data {
  int<lower=1> N;
  int<lower=1> M;
  array[M] int<lower=1, upper=N> pid;          // ordenado por pessoa e, dentro dela, por tempo
  array[M] int<lower=0, upper=1> y;
  vector<lower=0>[M] dt;                        // tempo desde o sinal anterior da mesma pessoa (0 no primeiro)
  array[M] int<lower=0, upper=1> zprev;
  array[M] int<lower=0, upper=1> is_first;
  real prior_mu_beta_mean;
  real<lower=0> prior_mu_beta_sd;
  real prior_mu_alpha_mean;
  real<lower=0> prior_mu_alpha_sd;
  real prior_mu_logdelta_mean;
  real<lower=0> prior_mu_logdelta_sd;
  real<lower=0> prior_tau_beta_sd;
  real<lower=0> prior_tau_alpha_sd;
  real<lower=0> prior_tau_logdelta_sd;
  int<lower=0, upper=1> prior_only;
  int<lower=0, upper=1> compute_loglik;
  int<lower=1> grainsize;
}
transformed data {
  // computational helpers only (same likelihood): zprev as real, mask that resets H at each person's first signal
  vector[M] zprev_v = to_vector(zprev);
  vector[M] keep = 1.0 - to_vector(is_first);
  // inf*0 fix: at a first signal dt = 0 and keep = 0 already zero the decay. If a warmup proposal overflows delta_p to inf,
  // inf * 0 = NaN. Using dt_eff = 1 at first rows makes the product inf * 1 * 0 = 0 with the same likelihood (decay there is 0 anyway).
  vector[M] dt_eff = dt;
  for (m in 1:M) if (is_first[m] == 1) dt_eff[m] = 1;
  array[N] int row_start;
  array[N] int row_end;
  array[N] int persons;
  for (i in 1:N) persons[i] = i;
  for (m in 1:M) {
    if (m == 1 || pid[m] != pid[m - 1]) row_start[pid[m]] = m;
    if (m == M || pid[m] != pid[m + 1]) row_end[pid[m]] = m;
  }
}
parameters {
  real mu_beta;
  real mu_alpha;
  real mu_logdelta;
  real<lower=0> tau_beta;
  real<lower=0> tau_alpha;
  real<lower=0> tau_logdelta;
  vector[N] z_beta;
  vector[N] z_alpha;
  vector[N] z_delta;
}
transformed parameters {
  vector[N] beta_p = mu_beta + tau_beta * z_beta;
  vector[N] alpha_p = mu_alpha + tau_alpha * z_alpha;
  vector[N] logdelta_p = mu_logdelta + tau_logdelta * z_delta;
  vector[N] delta_p = exp(logdelta_p);
}
model {
  mu_beta ~ normal(prior_mu_beta_mean, prior_mu_beta_sd);
  mu_alpha ~ normal(prior_mu_alpha_mean, prior_mu_alpha_sd);
  mu_logdelta ~ normal(prior_mu_logdelta_mean, prior_mu_logdelta_sd);
  tau_beta ~ normal(0, prior_tau_beta_sd);
  tau_alpha ~ normal(0, prior_tau_alpha_sd);
  tau_logdelta ~ normal(0, prior_tau_logdelta_sd);
  z_beta ~ std_normal();
  z_alpha ~ std_normal();
  z_delta ~ std_normal();
  if (prior_only == 0) {
    target += reduce_sum(partial_ll, persons, grainsize, row_start, row_end, pid, y, dt_eff, zprev_v, keep,
                         beta_p, alpha_p, delta_p);
  }
}
generated quantities {
  vector[compute_loglik == 1 ? M : 0] log_lik;
  real ll_total = 0;
  if (compute_loglik == 1) {
    real hg = 0;
    for (m in 1:M) {
      int i = pid[m];
      if (is_first[m] == 1) {
        hg = 0;
      } else {
        hg = (hg + alpha_p[i] * zprev[m]) * exp(-delta_p[i] * dt[m]);
      }
      log_lik[m] = bernoulli_logit_lpmf(y[m] | beta_p[i] + hg);
      ll_total += log_lik[m];
    }
  }
}
