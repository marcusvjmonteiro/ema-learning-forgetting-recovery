// Comparadores C1 (K=1) e C3 (K=3): logit multinível com a consequência (marca K=1) em K defasagens
// LIVRES por posição de sinal (X[m,k] = 1 se o k-ésimo sinal anterior da pessoa foi ocorrência com K=1).
// Não identifica delta nem alpha separadamente: estima o efeito por defasagem Delta(k) (Prop. 3.1(i)).
data {
  int<lower=1> N;
  int<lower=1> M;
  array[M] int<lower=1, upper=N> pid;
  array[M] int<lower=0, upper=1> y;
  int<lower=1> K;
  matrix[M, K] X;
  real prior_mu_b0_mean;
  real<lower=0> prior_mu_b0_sd;
  real<lower=0> prior_mu_b_sd;
  real<lower=0> prior_tau_b0_sd;
  real<lower=0> prior_tau_b_sd;
}
parameters {
  real mu_b0;
  vector[K] mu_b;
  real<lower=0> tau_b0;
  vector<lower=0>[K] tau_b;
  vector[N] z0;
  matrix[N, K] z;
}
transformed parameters {
  vector[N] b0 = mu_b0 + tau_b0 * z0;
  matrix[N, K] b;
  for (k in 1:K) {
    b[:, k] = mu_b[k] + tau_b[k] * z[:, k];
  }
}
model {
  mu_b0 ~ normal(prior_mu_b0_mean, prior_mu_b0_sd);
  mu_b ~ normal(0, prior_mu_b_sd);
  tau_b0 ~ normal(0, prior_tau_b0_sd);
  tau_b ~ normal(0, prior_tau_b_sd);
  z0 ~ std_normal();
  to_vector(z) ~ std_normal();
  y ~ bernoulli_logit(b0[pid] + rows_dot_product(b[pid], X));
}
