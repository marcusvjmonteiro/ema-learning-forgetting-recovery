"""Testes do Sprint 1 (plano §5), itens (a)-(f). O item (g) (R vs Python) fica para quando o
port em R existir (R não está instalado no ambiente atual).
"""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "oracle_py"))
from p2m3 import (PersonParams, simulate_person, make_times, simulate_panel, sigmoid,  # noqa: E402
                  mu_logdelta_from_ratio)


def rng(seed=1):
    return np.random.default_rng(seed)


# (a) sem consequência: H == 0 e logit == beta; frequência = sigmoid(beta)
@pytest.mark.parametrize("p", [PersonParams(-0.5, 0.0, 0.3), PersonParams(0.4, 1.0, 0.3, kappa=0.0)])
def test_a_sem_consequencia(p):
    r = simulate_person(rng(2), p, np.arange(1, 4001, dtype=float))
    assert np.all(r["h"] == 0.0) and np.allclose(r["logit"], p.beta)
    phat, n = r["y"].mean(), len(r["y"])
    mcse = math.sqrt(sigmoid(p.beta) * (1 - sigmoid(p.beta)) / n)
    assert abs(phat - sigmoid(p.beta)) < 4 * mcse


# (b) sem novas ocorrências: H(t) = alpha*exp(-delta*t) exatamente (beta=-50 => y=0 sempre)
def test_b_decaimento_exato():
    p = PersonParams(beta=-50.0, alpha=1.3, delta=0.25)
    times = np.array([0.5, 1.0, 2.0, 5.0, 9.0])
    r = simulate_person(rng(3), p, times, init_events=[(0.0, 1)])
    assert r["y"].sum() == 0
    assert np.allclose(r["h"], 1.3 * np.exp(-0.25 * times), rtol=1e-12)


# (c) delta -> grande: memória some; logit == beta (+ tolerância) e frequência = sigmoid(beta)
def test_c_delta_grande_equivale_a_sem_memoria():
    p = PersonParams(beta=-0.3, alpha=1.0, delta=1e3)
    r = simulate_person(rng(4), p, np.arange(1, 4001, dtype=float))
    assert np.max(np.abs(r["logit"] - p.beta)) < 1e-9
    phat, n = r["y"].mean(), len(r["y"])
    assert abs(phat - sigmoid(p.beta)) < 4 * math.sqrt(sigmoid(p.beta) * (1 - sigmoid(p.beta)) / n)


# (d) delta=0, alpha constante (kappa=1): H cresce linear até +-hbar (beta=+50 => y=1 sempre)
def test_d_crescimento_linear_ate_saturacao():
    p = PersonParams(beta=50.0, alpha=0.4, delta=0.0, kappa=1.0, hbar=3.0)
    r = simulate_person(rng(5), p, np.arange(1, 21, dtype=float))
    assert r["y"].all()
    esperado = np.minimum(0.4 * np.arange(0, 20), 3.0)   # H antes da escolha m = min(m*alpha, hbar)
    assert np.allclose(r["h"], esperado, atol=1e-12)
    # sem saturação cresce linear sem teto
    p2 = PersonParams(beta=50.0, alpha=0.4, delta=0.0, kappa=1.0)
    r2 = simulate_person(rng(5), p2, np.arange(1, 21, dtype=float))
    assert np.allclose(r2["h"], 0.4 * np.arange(0, 20), atol=1e-12)


# (e) identidade da Prop. 3.1: P(y=1 | ocorrência isolada marca 1 na defasagem u) = sigmoid(beta + alpha e^{-delta u})
@pytest.mark.parametrize("alpha,delta,u", [(1.0, 0.1, 3.0), (0.741, 0.0, 3.0), (1.0, 0.1, 6.0)])
def test_e_identidade_prop_3_1(alpha, delta, u):
    p = PersonParams(beta=-0.5, alpha=alpha, delta=delta)
    n = 40000
    g = rng(100 + int(10 * alpha) + int(u))
    ys = np.array([simulate_person(g, p, [u], init_events=[(0.0, 1)])["y"][0] for _ in range(n)])
    pi = sigmoid(p.beta + alpha * math.exp(-delta * u))
    mcse = math.sqrt(pi * (1 - pi) / n)
    assert abs(ys.mean() - pi) < 4 * mcse


# (e') a não identificação da Prop. 3.1(i): (1; 0,1) e (0,741; 0) dão o mesmo efeito em u=3 e efeitos distintos em u=6
def test_e_crista_exemplo_numerico():
    d3a, d3b = 1.0 * math.exp(-0.1 * 3), 0.741
    assert abs(d3a - d3b) < 1e-3
    d6a, d6b = 1.0 * math.exp(-0.1 * 6), 0.741
    assert abs(d6a - d6b) > 0.15


# (f) reprodutibilidade por semente e independência entre sementes
def test_f_reprodutibilidade():
    a = simulate_panel(1, 0, 0, N=5, T=30, dt=1.0, scheme="jitter")
    b = simulate_panel(1, 0, 0, N=5, T=30, dt=1.0, scheme="jitter")
    c = simulate_panel(1, 0, 1, N=5, T=30, dt=1.0, scheme="jitter")
    for k in a:
        assert np.array_equal(a[k], b[k])
    assert not np.array_equal(a["y"], c["y"]) or not np.array_equal(a["time"], c["time"])


# esquemas de amostragem
def test_esquemas():
    g = rng(7)
    assert np.allclose(make_times(g, 5, 2.0, "fixed"), [2, 4, 6, 8, 10])
    t = make_times(g, 2000, 1.0, "jitter", 0.5)
    gaps = np.diff(np.concatenate([[0.0], t]))
    assert gaps.min() >= 0.5 - 1e-12 and gaps.max() <= 1.5 + 1e-12 and abs(gaps.mean() - 1.0) < 0.03
    # twolag: cada ocorrência de j em sinal regular gera um sinal extra exatamente em tau + extra_lag
    p = PersonParams(beta=0.0, alpha=0.5, delta=0.1)
    r = simulate_person(g, p, np.arange(1, 201, dtype=float), extra_lag=2.5)
    reg_j = r["time"][(~r["is_extra"]) & (r["y"] == 1)]
    extra = r["time"][r["is_extra"]]
    assert len(extra) == len(reg_j) and np.allclose(np.sort(extra), np.sort(reg_j + 2.5))


# população: média e correlação sorteadas batem com o pedido; delta*dt alvo
def test_populacao_e_razao_delta_dt():
    N = 20000
    pan = simulate_panel(9, 3, 0, N=N, T=1, dt=2.0, scheme="fixed", mu_alpha=0.7, tau_alpha=0.3,
                         delta_dt=1.0, tau_logdelta=0.5, rho=0.5)
    first = {}
    for i, a, d in zip(pan["person"], pan["alpha_true"], pan["delta_true"]):
        first.setdefault(i, (a, d))
    a = np.array([v[0] for v in first.values()]); ld = np.log([v[1] for v in first.values()])
    assert abs(a.mean() - 0.7) < 4 * 0.3 / math.sqrt(N)
    assert abs(ld.mean() - mu_logdelta_from_ratio(1.0, 2.0)) < 4 * 0.5 / math.sqrt(N)
    assert abs(np.corrcoef(a, ld)[0, 1] - 0.5) < 0.03


# ---------------- Sprint 1, complementos (auditoria) ----------------
from p2m3 import logit_from_history, logit_direct_sum, loglik_person  # noqa: E402


def _person_arrays(pan, i):
    m = pan["person"] == i
    return pan["time"][m], pan["y"][m], pan["mark"][m]


# o logit gravado na geração == logit recalculado do histórico realizado (recursão) == soma fechada da Prop. 3.1
@pytest.mark.parametrize("scheme", ["fixed", "jitter", "twolag", "paired", "random", "eventcont"])
def test_logit_gerado_igual_formula_fechada(scheme):
    pan = simulate_panel(11, 1, 0, N=6, T=60, dt=1.0, scheme=scheme, mu_alpha=0.9, delta_dt=0.3)
    for i in range(6):
        t, y, k = _person_arrays(pan, i)
        a, d, b = (pan[c][pan["person"] == i][0] for c in ("alpha_true", "delta_true", "beta_true"))
        ev = y == 1
        rec = logit_from_history(b, a, d, t[ev], k[ev], t)
        dsum = logit_direct_sum(b, a, d, t[ev], k[ev], t)
        gen = pan["logit"][pan["person"] == i]
        assert np.allclose(gen, rec, atol=1e-10) and np.allclose(gen, dsum, atol=1e-10)


# saturação: a recursão com truncamento difere da soma fechada só quando |H| encosta em hbar
def test_saturacao_trunca():
    ev_t = np.arange(1.0, 11.0); ev_k = np.ones(10, dtype=int)
    L = logit_from_history(0.0, 0.8, 0.0, ev_t, ev_k, [11.0], hbar=3.0)
    assert abs(L[0] - 3.0) < 1e-12
    L2 = logit_from_history(0.0, 0.8, 0.0, ev_t, ev_k, [11.0])
    assert abs(L2[0] - 8.0) < 1e-12


# desenho "paired": a única defasagem entre ocorrência e escolha é u; carryover entre blocos é desprezível
def test_paired_defasagem_unica():
    pan = simulate_panel(12, 2, 0, N=40, T=40, dt=3.0, scheme="paired", mu_alpha=1.0, tau_alpha=0.0,
                         delta_dt=0.3, tau_logdelta=0.1)
    t = pan["time"]; per = pan["person"]
    for i in range(40):
        ti = t[per == i]; hi = pan["h"][per == i]; yi = pan["y"][per == i]; ki = pan["mark"][per == i]
        d = pan["delta_true"][per == i][0]; a = pan["alpha_true"][per == i][0]
        assert len(ti) == 40
        first, second = hi[0::2], hi[1::2]
        assert np.all(np.abs(first) < 0.02)                       # início de bloco: memória ~0
        exp2 = np.where((yi[0::2] == 1) & (ki[0::2] == 1), a * np.exp(-d * 3.0), 0.0)
        assert np.all(np.abs(second - exp2) < 0.02)               # só a defasagem u conta


# Prop. 3.1(i) na prática (auditoria): a crista alpha*exp(-delta*u)=const é plana em "paired" QUANDO as duas
# parametrizações têm carryover desprezível entre blocos (delta*gap alto). Com delta'=0 a memória nunca
# decai e o carryover separa os pares: a crista é truncada perto de delta=0. Na grade "fixed" (várias
# defasagens no histórico) nem a alternativa com delta'=0,2 fica na crista. Imprime os números.
def test_crista_paired_vs_fixed(capsys):
    u = 3.0
    def delta_ll(scheme, alt_delta, N=300, T=40):
        pan = simulate_panel(21, 5, 0, N=N, T=T, dt=u, scheme=scheme, mu_alpha=1.0, tau_alpha=0.0,
                             delta_dt=0.3, tau_logdelta=0.0, beta=-0.5, kappa=1.0)
        alt_alpha = 1.0 * math.exp((alt_delta - 0.1) * u)      # mesmo alpha*exp(-delta*u)
        ll1 = ll2 = 0.0
        for i in range(N):
            t_, y, k = _person_arrays(pan, i)
            ll1 += loglik_person(t_, y, k, -0.5, 1.0, 0.1)
            ll2 += loglik_person(t_, y, k, -0.5, alt_alpha, alt_delta)
        return ll1 - ll2
    d_paired_02 = delta_ll("paired", 0.2)
    d_paired_00 = delta_ll("paired", 0.0)
    d_fixed_02 = delta_ll("fixed", 0.2)
    with capsys.disabled():
        print(f"\n[crista] dloglik paired(alt d=0,2)={d_paired_02:.3f}  paired(alt d=0)={d_paired_00:.1f}  "
              f"fixed(alt d=0,2)={d_fixed_02:.1f}")
    assert abs(d_paired_02) < 1.0
    assert abs(d_paired_00) > 20.0
    assert abs(d_fixed_02) > 20.0


# ---- Estudo 2 (Emenda 4, 2026-12-08): esquemas "random" e "eventcont" ----
# Valores geradores do Estudo 2 (= piloto do Estudo 1): N=100, mu_alpha=1, tau_alpha=0,25, delta*dt=0,5,
# tau_logdelta=0,5, rho=0, beta=-0,5, tau_beta=0,2, kappa=0,7; T_reg=61 nos esquemas com sinal extra.
S2 = dict(mu_alpha=1.0, tau_alpha=0.25, delta_dt=0.5, tau_logdelta=0.5, rho=0.0, beta=-0.5, tau_beta=0.2, kappa=0.7)


def test_estudo2_random_tempos():
    t = make_times(rng(31), 20000, 2.0, "random")
    g = np.diff(np.concatenate([[0.0], t]))
    assert len(t) == 20000 and np.all(g > 0)
    # exponencial de média dt: média e DP iguais a dt (erro padrão de ambos ~ dt/sqrt(n))
    assert abs(g.mean() - 2.0) < 4 * 2.0 / math.sqrt(20000)
    assert abs(g.std() - 2.0) < 0.05
    assert abs(np.mean(g > 2.0) - math.exp(-1)) < 0.015       # P(gap > dt) = e^-1


def test_estudo2_eventcont_sinais_extras():
    p = PersonParams(beta=0.0, alpha=0.5, delta=0.1)
    pan = simulate_panel(3, 7, 0, N=30, T=80, dt=1.0, scheme="eventcont", **S2)
    for i in range(30):
        m = pan["person"] == i
        t_, y, ex = pan["time"][m], pan["y"][m], pan["is_extra"][m]
        reg_j = t_[(~ex) & (y == 1)]
        assert np.allclose(np.sort(t_[ex]), np.sort(reg_j + 0.2))   # um extra 0,2*dt após cada y=1 regular
        assert (~ex).sum() == 80                                      # extras não geram extras
        assert np.all(np.diff(t_) >= 0)                               # ordem temporal
    # extra_lag explícito é respeitado; esquemas sem extras descartam extra_lag
    r = simulate_person(rng(9), p, np.arange(1, 50, dtype=float), extra_lag=0.2)
    assert np.allclose(np.sort(r["time"][r["is_extra"]]), np.sort(r["time"][~r["is_extra"] & (r["y"] == 1)] + 0.2))
    pr = simulate_panel(3, 7, 0, N=5, T=40, dt=1.0, scheme="random", extra_lag=0.2, **S2)
    assert not pr["is_extra"].any() and len(pr["time"]) == 5 * 40


def test_estudo2_pareamento_de_sinais():
    # Pré-registro do Estudo 2, seção 3.2: cerca de 100 sinais por pessoa em todos os esquemas.
    # fixed e random: exatamente 100; twolag e eventcont com T_reg=61: média ~101 (calibrate_T).
    for sch, T in [("fixed", 100), ("random", 100), ("twolag", 61), ("eventcont", 61)]:
        pan = simulate_panel(20261208, 900, 1, N=400, T=T, dt=1.0, scheme=sch, **S2)
        n = np.bincount(pan["person"])
        if sch in ("fixed", "random"):
            assert np.all(n == 100)
        else:
            assert 99.0 <= n.mean() <= 104.0, (sch, n.mean())


def test_estudo2_esquemas_antigos_inalterados():
    # Os esquemas do Estudo 1 não mudam com a adição dos novos: mesma semente => mesmo painel que o fixture.
    import csv
    fx = Path(__file__).resolve().parent / "fixtures" / "panel_moments.csv"
    rows = {r["name"]: r for r in csv.DictReader(open(fx))}
    for name in ("fixed", "jitter", "twolag", "paired"):
        s = rows[name]
        kw = dict(mu_alpha=float(s["mu_alpha"]), tau_alpha=float(s["tau_alpha"]), delta_dt=float(s["delta_dt"]),
                  tau_logdelta=float(s["tau_logdelta"]), rho=float(s["rho"]), beta=float(s["beta"]),
                  tau_beta=float(s["tau_beta"]), kappa=float(s["kappa"]))
        pan = simulate_panel(2026, 99, 0, int(s["N"]), int(s["T"]), float(s["dt"]), s["scheme"], **kw)
        ym = np.array([pan["y"][pan["person"] == i].mean() for i in range(int(s["N"]))])
        assert repr(float(ym.mean())) == repr(float(s["mean_y"])) or abs(ym.mean() - float(s["mean_y"])) < 1e-15
