// Comparador C2: logit multinível AR(1) do desfecho com a consequência defasada como covariável
// (o que um leitor de DSEM/mlVAR de 1 defasagem faria com estes dados, escala logit para desfecho binário):
//   logit P(y_m = 1) = a_i + phi_i * y_{m-1} + g_i * zprev_m,    y_{m-1} := 0 no primeiro sinal da pessoa.
// a_i, phi_i, g_i variam entre pessoas (normal independente, parametrização não centrada).
// C2 NÃO produz delta nem alpha: a "falha" é de não identificação, avaliada no ajuste do M3 aos mesmos dados
// (correlação posterior alpha-delta e razão SD posterior/SD prior de delta). Aqui só se mede o que C2 consegue:
// o efeito médio g da consequência na defasagem de uma posição e a autodependência phi.
data {
  int<lower=1> N;
  int<lower=1> M;
  array[M] int<lower=1, upper=N> pid;
  array[M] int<lower=0, upper=1> y;
  array[M] int<lower=0, upper=1> yprev;     // 0 no primeiro sinal da pessoa
  array[M] int<lower=0, upper=1> zprev;     // consequência (K=1) no sinal anterior
  real prior_mu_a_mean;
  real<lower=0> prior_mu_a_sd;
  real<lower=0> prior_mu_slope_sd;
  real<lower=0> prior_tau_a_sd;
  real<lower=0> prior_tau_slope_sd;
}
transformed data {
  vector[M] yprev_v = to_vector(yprev);
  vector[M] zprev_v = to_vector(zprev);
}
parameters {
  real mu_a;
  real mu_phi;
  real mu_g;
  real<lower=0> tau_a;
  real<lower=0> tau_phi;
  real<lower=0> tau_g;
  vector[N] z_a;
  vector[N] z_phi;
  vector[N] z_g;
}
transformed parameters {
  vector[N] a = mu_a + tau_a * z_a;
  vector[N] phi = mu_phi + tau_phi * z_phi;
  vector[N] g = mu_g + tau_g * z_g;
}
model {
  mu_a ~ normal(prior_mu_a_mean, prior_mu_a_sd);
  mu_phi ~ normal(0, prior_mu_slope_sd);
  mu_g ~ normal(0, prior_mu_slope_sd);
  tau_a ~ normal(0, prior_tau_a_sd);
  tau_phi ~ normal(0, prior_tau_slope_sd);
  tau_g ~ normal(0, prior_tau_slope_sd);
  z_a ~ std_normal();
  z_phi ~ std_normal();
  z_g ~ std_normal();
  y ~ bernoulli_logit(a[pid] + phi[pid] .* yprev_v + g[pid] .* zprev_v);
}
