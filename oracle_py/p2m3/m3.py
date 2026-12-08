"""
Gerador do modelo M3 em regime R1 (discreto, visita a visita) -- oráculo Python do P2.

Referência: formalização v3 (Proposta 1), classe 𝔐3 e Prop. 3.1 (= "Proposição 5" do prompt).

Modelo por pessoa (aresta-alvo i->j plástica; alternativa de referência l NÃO plástica):
  - Em cada sinal (probe) no tempo t a pessoa está no estado i e escolhe j (y=1) ou l (y=0).
  - logit P(y=1 | histórico) = L(t) = beta + H(t-),   [beta = log(q_ij/q_il), constante aqui]
  - H(t) = sum_m alpha(K_m) * exp(-delta * (t - tau_m))   (Prop. 3.1, sem saturação).
    Implementação incremental e exata: entre ocorrências H decai como H*exp(-delta*dt);
    a cada ocorrência de j H salta alpha(K) e é truncado em [-hbar, +hbar] (saturação do M3).
  - A marca K da consequência é sorteada K ~ Bernoulli(kappa), independente do passado
    (kappa = κ(1) = 0,7 no modelo de consistência, §3.8). alpha(0) = 0 ("nada"), alpha(1) = alpha.

Esquemas de amostragem (fator de desenho "esquema"):
  - "fixed":  sinais em t_k = k*dt, k=1..T.
  - "jitter": espaçamentos dt*(1+U(-jitter, jitter)), média dt.
  - "twolag": grade fixa MAIS um sinal extra em tau + extra_lag após cada ocorrência de j
              em um sinal REGULAR (sinais extras não geram novos extras; evita cascata).
              É o desenho de duas defasagens da Prop. 3.1(ii).

  - "paired": blocos de DOIS sinais, em b*pair_gap e b*pair_gap+pair_u (b=1..T//2), com pair_gap
              grande (δ·pair_gap alto): a única defasagem entre consequência e escolha é u. É o desenho
              de defasagem ÚNICA PURA da Prop. 3.1(i). Observação de auditoria (Sprint 2): na grade
              "fixed" o histórico contém ocorrências em várias defasagens (dt, 2dt, ...), então a crista
              de Prop. 3.1(i) só vale de fato no desenho "paired" (ou com ocorrências isoladas).

  Estudo 2 (Emenda 4, 2026-12-08):
  - "random":    T sinais com espaçamentos exponenciais independentes de média dt (sinalização de Poisson
                 homogênea).
  - "eventcont": grade fixa MAIS um sinal extra em tau + extra_lag após cada ocorrência de j em sinal
                 REGULAR, como "twolag", mas com extra_lag padrão 0,2*dt (relato logo após o evento).

Convenção: um sinal só "vê" ocorrências em instantes ESTRITAMENTE anteriores (sinais simultâneos não se
influenciam). A saturação é aplicada no instante do salto.

Nesta camada as marcas são registradas SEM erro (R1 exato). Ruído de medida e missing
entram como camada de observação separada (Estágio B), não aqui.

Reprodutibilidade: simulate_panel deriva um fluxo independente por (master_seed, cell_id, rep)
com numpy SeedSequence.spawn; cada pessoa tem o seu fluxo.
"""
from __future__ import annotations

import heapq
import math
from dataclasses import dataclass

import numpy as np


def sigmoid(x):
    """Logística numericamente estável (escalar ou array)."""
    x = np.asarray(x, dtype=float)
    out = np.empty_like(x)
    pos = x >= 0
    out[pos] = 1.0 / (1.0 + np.exp(-x[pos]))
    e = np.exp(x[~pos])
    out[~pos] = e / (1.0 + e)
    return out if out.ndim else float(out)


@dataclass(frozen=True)
class PersonParams:
    beta: float            # log-chance de base de j vs l (alternativa de referência)
    alpha: float           # salto na marca K=1 (escala de log-chance)
    delta: float           # taxa de decaimento da memória (1/unidade de tempo)
    kappa: float = 0.7     # P(K=1 | ocorrência de j)
    hbar: float = math.inf  # saturação |H| <= hbar (inf = sem saturação, caso da Prop. 3.1)


def _jump(p: PersonParams, k: int) -> float:
    return p.alpha if k == 1 else 0.0


def simulate_person(rng, p: PersonParams, times, extra_lag=None, init_events=()):
    """Simula uma pessoa. Devolve dict de arrays alinhados por sinal, em ordem temporal.

    times: tempos dos sinais regulares.
    extra_lag: se não None, agenda sinal extra em tau+extra_lag após ocorrência de j em sinal regular.
    init_events: [(tau, k), ...] ocorrências de j com marca k já ocorridas ANTES do primeiro sinal
                 (usado nos testes da Prop. 3.1 para controlar o histórico).
    Colunas: time, y, mark (-1 se y=0), logit (verdadeiro), h (H antes da escolha), is_extra.
    """
    h = 0.0          # parte VISÍVEL da memória (ocorrências estritamente anteriores ao instante atual)
    pending = 0.0    # saltos ocorridos em t_last, ainda não visíveis (um sinal não vê consequência do mesmo instante)
    t_last = None

    def advance(t):
        nonlocal h, t_last, pending
        if t_last is None:
            t_last = t
        elif t > t_last:
            h = max(-p.hbar, min(p.hbar, h + pending)) * math.exp(-p.delta * (t - t_last))
            pending = 0.0
            t_last = t

    for tau, k in sorted(init_events):
        advance(tau)
        pending += _jump(p, k)

    heap = []
    seq = 0
    for t in times:
        heapq.heappush(heap, (float(t), seq, False))
        seq += 1

    out_t, out_y, out_k, out_L, out_h, out_x = [], [], [], [], [], []
    while heap:
        t, _, is_extra = heapq.heappop(heap)
        if t_last is not None and t < t_last - 1e-12:
            raise ValueError("sinal anterior ao histórico inicial")
        advance(t)
        L = p.beta + h
        y = int(rng.random() < sigmoid(L))
        k = -1
        out_t.append(t); out_h.append(h); out_L.append(L); out_x.append(is_extra)
        if y == 1:
            k = int(rng.random() < p.kappa)
            pending += _jump(p, k)
            if extra_lag is not None and not is_extra:
                heapq.heappush(heap, (t + extra_lag, seq, True))
                seq += 1
        out_y.append(y); out_k.append(k)

    return {
        "time": np.array(out_t), "y": np.array(out_y, dtype=int),
        "mark": np.array(out_k, dtype=int), "logit": np.array(out_L),
        "h": np.array(out_h), "is_extra": np.array(out_x, dtype=bool),
    }


def make_times(rng, T, dt, scheme="fixed", jitter=0.5, pair_u=None, pair_gap=None):
    """Tempos dos sinais regulares. 'twolag' e 'eventcont' usam a mesma grade de 'fixed'.
    'paired': T//2 blocos de 2 sinais (b*pair_gap, b*pair_gap + pair_u)."""
    if scheme == "paired":
        pair_u = dt if pair_u is None else pair_u
        if pair_gap is None:
            raise ValueError("paired exige pair_gap")
        b = np.arange(1, T // 2 + 1, dtype=float) * pair_gap
        return np.sort(np.concatenate([b, b + pair_u]))
    if scheme in ("fixed", "twolag", "eventcont"):
        return dt * np.arange(1, T + 1, dtype=float)
    if scheme == "jitter":
        gaps = dt * (1.0 + rng.uniform(-jitter, jitter, size=T))
        return np.cumsum(gaps)
    if scheme == "random":   # Estudo 2: Poisson homogêneo, espaçamento médio dt
        return np.cumsum(rng.exponential(dt, size=T))
    raise ValueError(f"esquema desconhecido: {scheme}")


def mu_logdelta_from_ratio(delta_dt, dt):
    """Centro de log(delta) para um δ·Δt alvo: δ = (δ·Δt)/Δt."""
    return math.log(delta_dt / dt)


def draw_population(rng, N, mu_alpha, tau_alpha, mu_logdelta, tau_logdelta, rho=0.0,
                    beta=-0.5, tau_beta=0.0):
    """Sorteia parâmetros individuais: (alpha_p, log delta_p) normal bivariada com correlação rho."""
    cov = np.array([[tau_alpha**2, rho * tau_alpha * tau_logdelta],
                    [rho * tau_alpha * tau_logdelta, tau_logdelta**2]])
    z = rng.multivariate_normal([mu_alpha, mu_logdelta], cov, size=N)
    betas = beta + tau_beta * rng.standard_normal(N)
    return {"alpha": z[:, 0], "log_delta": z[:, 1], "beta": betas}


def simulate_panel(master_seed, cell_id, rep, N, T, dt, scheme="fixed", *,
                   mu_alpha=0.7, tau_alpha=0.25, delta_dt=0.5, tau_logdelta=0.5, rho=0.0,
                   beta=-0.5, tau_beta=0.0, kappa=0.7, hbar=math.inf,
                   jitter=0.5, extra_lag=None, pair_u=None, pair_gap=None):
    """Painel completo em formato tidy (uma linha por sinal).

    Colunas: cell_id, rep, person, time, y, mark, logit, h, is_extra, e as verdades
    individuais (alpha_true, delta_true, beta_true) repetidas por linha.
    extra_lag padrão para 'twolag' = 2,5*dt; para 'eventcont' = 0,2*dt (Estudo 2).
    """
    if scheme == "twolag" and extra_lag is None:
        extra_lag = 2.5 * dt   # u2 fora dos múltiplos de dt (evita sinais simultâneos); fator de desenho a fixar no pré-registro
    if scheme == "eventcont" and extra_lag is None:
        extra_lag = 0.2 * dt   # Estudo 2: sinal logo após o evento (perto do ponto t = 0 do desenho ótimo)
    if scheme not in ("twolag", "eventcont"):
        extra_lag = None
    if scheme == "paired" and pair_gap is None:
        pair_gap = 8.0 * dt / delta_dt   # δ·gap ≈ 8 em média: carryover entre blocos ~ e^-8
    ss = np.random.SeedSequence([master_seed, cell_id, rep])
    kids = ss.spawn(N + 1)
    pop = draw_population(np.random.default_rng(kids[0]), N, mu_alpha, tau_alpha,
                          mu_logdelta_from_ratio(delta_dt, dt), tau_logdelta, rho, beta, tau_beta)
    cols = {k: [] for k in ("cell_id", "rep", "person", "time", "y", "mark", "logit", "h",
                            "is_extra", "alpha_true", "delta_true", "beta_true")}
    for i in range(N):
        rng = np.random.default_rng(kids[i + 1])
        p = PersonParams(beta=pop["beta"][i], alpha=pop["alpha"][i],
                         delta=math.exp(pop["log_delta"][i]), kappa=kappa, hbar=hbar)
        r = simulate_person(rng, p, make_times(rng, T, dt, scheme, jitter, pair_u, pair_gap), extra_lag=extra_lag)
        n = len(r["time"])
        cols["cell_id"].append(np.full(n, cell_id)); cols["rep"].append(np.full(n, rep))
        cols["person"].append(np.full(n, i))
        for k in ("time", "y", "mark", "logit", "h", "is_extra"):
            cols[k].append(r[k])
        cols["alpha_true"].append(np.full(n, p.alpha)); cols["delta_true"].append(np.full(n, p.delta))
        cols["beta_true"].append(np.full(n, p.beta))
    return {k: np.concatenate(v) for k, v in cols.items()}


def logit_from_history(beta, alpha, delta, event_times, event_marks, probe_times, hbar=math.inf):
    """Logit determinístico em cada sinal, dado o histórico de ocorrências (tau, K) ESTRITAMENTE
    anteriores ao sinal. Implementação por recursão (mesma da geração); usada para auditar o gerador,
    gerar fixtures para o port em R e calcular verossimilhança."""
    ev = sorted(zip(event_times, event_marks))
    out, h, t_prev, j = [], 0.0, None, 0
    for t in probe_times:
        while j < len(ev) and ev[j][0] < t:
            tau, k = ev[j]
            if t_prev is not None:
                h *= math.exp(-delta * (tau - t_prev))
            t_prev = tau
            h = max(-hbar, min(hbar, h + (alpha if k == 1 else 0.0)))
            j += 1
        out.append(beta + (h * math.exp(-delta * (t - t_prev)) if t_prev is not None else 0.0))
    return np.array(out)


def logit_direct_sum(beta, alpha, delta, event_times, event_marks, probe_times):
    """Forma fechada da Prop. 3.1 (sem saturação): L(t) = beta + sum_m alpha(K_m) exp(-delta (t - tau_m))."""
    out = []
    for t in probe_times:
        s_ = sum((alpha if k == 1 else 0.0) * math.exp(-delta * (t - tau))
                 for tau, k in zip(event_times, event_marks) if tau < t)
        out.append(beta + s_)
    return np.array(out)


def loglik_person(time, y, mark, beta, alpha, delta):
    """Log-verossimilhança Bernoulli exata de uma pessoa em R1 (marcas observadas, sem saturação)."""
    ev_mask = (y == 1)
    L = logit_direct_sum(beta, alpha, delta, time[ev_mask], mark[ev_mask], time)
    return float(np.sum(y * L - np.logaddexp(0.0, L)))
