"""SUPERSEDED (2026-12-08). Text of the OSF Preregistration fields for Study 2 as typed into a separate draft
registration that was never submitted. Study 2 was instead added to registration 10.17605/OSF.IO/SMZTQ as RQ4
by Amendment 4, through a registration Update. Kept only as a record of that draft; the registered text is the
SMZTQ Update and estudo2/preregistro_estudo2.md."""
import json

TITLE = ("How much does each EMA sampling scheme tell us about a person's consequence jump and memory decay? "
         "A pre-registered simulation study (Study 2)")

DESCRIPTION = (
    "Study 2 of a pre-registered simulation project (Study 1: OSF DOI 10.17605/OSF.IO/SMZTQ). Model M3 describes a binary "
    "choice whose log-odds rise by a consequence jump (alpha) after each consequential occurrence and decay at a rate "
    "(delta). Study 2 compares four EMA sampling schemes matched on about 100 signals per person (fixed grid, random "
    "Poisson signalling, two-lag probing, event-contingent probing) on per-person recovery of alpha and delta, with "
    "directional hypotheses fixed from an expected-information computation made before any model fit. Designed after "
    "Study 1 (registered result NO-GO / pivot); see Amendment 4 of Study 1 and the disclosure in Other.")

F = {}
F["344-2"] = (
    "Study 2 compares EMA sampling schemes on how much they reveal about a person's consequence jump (alpha_p) and "
    "memory decay (delta_p) in model M3 (regime R1, binary outcome), in one cell: N = 100 simulated persons, about 100 "
    "signals per person, generating values of the Study 1 pilot. Schemes: fixed (regular grid), random (Poisson "
    "signalling), twolag (extra probe 2.5*dt after each target occurrence), eventcont (extra probe 0.2*dt after each "
    "target occurrence).\n"
    "Confirmatory hypotheses (directional; test in Inference criteria):\n"
    "H1. Spearman correlation between true and estimated individual alpha is higher under random than under fixed.\n"
    "H2. Spearman correlation between true and estimated individual alpha is higher under eventcont than under fixed.\n"
    "H3. The posterior correlation of (mu_alpha, mu_logdelta) is lower under random than under fixed.\n"
    "H4. Under every scheme the unconditional mean Spearman correlation of individual alpha is below 0.70 (the "
    "individual-recovery threshold of Study 1).\n"
    "The directions come from the expected per-person Fisher information of each scheme, computed before any fit "
    "(asymptotic SE of alpha: fixed 1.047, twolag 0.641, random 0.531, eventcont 0.513; correlation alpha-log delta: "
    "fixed 0.873, twolag 0.885, random 0.744, eventcont 0.832). Everything else is exploratory.")

F["344-14"] = (
    "The data are simulated and will be generated after this registration by the code described here. No Study 2 "
    "replication has been generated or fitted. What is known before registration, and could influence the plan:\n"
    "(1) Study 1 (OSF 10.17605/OSF.IO/SMZTQ, Amendments 1-4 in the public repository "
    "https://github.com/marcusvjmonteiro/ema-learning-forgetting-recovery, folder OSF) was run in the same cell: its "
    "registered pilot result is NO-GO / pivot (convergence of the lag-diversity arm 0.875; individual alpha Spearman "
    "0.355; posterior ridge of mu_alpha and mu_logdelta about 0.85 with one lag, 0.73-0.76 with lag diversity); its "
    "descriptive ordering of convergence failures across schemes was twolag 6% < jitter 13% < fixed 18%. Study 2 is "
    "planned knowing these results. The cell is kept on purpose so that the studies are comparable; it is not chosen to "
    "make recovery easy.\n"
    "(2) An expected-information computation (estudo2/fisher_info_schemes.py, SHA-256 "
    "b414bfad286aee94f6a36963a53e37de35609a0d72aa0026ccff371670dcde70; results in estudo2/fisher_info_results.csv) "
    "was run before registration. It simulates histories from the generator and fits no model. It fixes the direction "
    "of H1-H4 and the matched regular length T_reg = 61 of the twolag and eventcont schemes.\n"
    "Unintended influences are limited by fixing hypotheses, test rule, replications, seeds, estimator, priors and "
    "convergence rule now; by using new seeds; by not reusing or refitting any Study 1 data; and by reporting all four "
    "confirmatory contrasts whatever their outcome.")

F["344-38"] = ("Not applicable to simulated data. Hypotheses, the test rule, R, seeds, estimator, priors and the "
               "convergence rule are fixed in this registration before any replication is generated.")

F["344-40"] = (
    "Monte Carlo simulation with the ADEMP structure (Morris, White & Crowther, 2019; Siepe et al., 2024), one "
    "manipulated factor (sampling scheme, 4 levels), one cell.\n"
    "Data-generating mechanism: model M3, regime R1 exactly as in Study 1 (generator R/m3_generator.R; strict "
    "visibility; three states, one plastic target edge; marks K in {0, 1}, kappa(1) = 0.7). log-odds of the target "
    "choice at a signal = beta_p + sum over strictly earlier target occurrences with mark 1 of "
    "alpha_p*exp(-delta_p*lag). Generating values (Study 1 pilot): N = 100; mu_alpha = 1.0, tau_alpha = 0.25; "
    "delta*dt = 0.5 with dt = 1, tau_logdelta = 0.5; rho = 0; beta = -0.5, tau_beta = 0.2; no misclassification, "
    "no missing data.\n"
    "Schemes, matched at about 100 signals per person:\n"
    "- fixed: signals at dt, 2dt, ..., 100dt.\n"
    "- random: 100 signals with independent exponential gaps of mean dt (new; not run in Study 1).\n"
    "- twolag: regular signals at dt, ..., 61dt plus one extra probe 2.5*dt after each target occurrence at a regular "
    "signal (as Study 1, which used 70 regular signals).\n"
    "- eventcont: regular signals at dt, ..., 61dt plus one extra probe 0.2*dt after each target occurrence at a "
    "regular signal, standing for a report shortly after the event (new).\n"
    "T_reg = 61 is the smallest regular length with mean signals per person >= 100 at the generating values "
    "(generator-only calibration; seeds 20261208 and 777 gave 61 and 60).\n"
    "Not varied: N, T, delta*dt, heterogeneity, rho, kappa, noise, missingness. Nothing is claimed outside this cell.\n"
    "Full protocol: estudo2/preregistro_estudo2.md in the repository.")

F["344-44"] = ("Not applicable (no random assignment). One master seed (20261208); one independent stream per "
               "(scheme, replication); independent datasets per scheme; seeds stored with the results. No Study 1 "
               "seed or dataset is reused.")

F["344-47"] = (
    "No human participants or real data. Data are generated by the registered generator. Code changes allowed before "
    "the run: the schemes random and eventcont are added to the R generator and the Python oracle, with unit tests "
    "(signal times, signal-count matching, R-Python agreement of logits). No other line of the generator, the Stan "
    "program or the priors changes. The code is frozen under the git tag study2-v1 and its commit hash is recorded as a "
    "dated update of this registration before any replication is fitted. A technical check on 2 replications per "
    "scheme with reduced N and T is allowed only to test the pipeline; it is not analysed or reported as a result. "
    "Software: R 4.6.2, cmdstanr 0.9.0, CmdStan 2.40.0, renv lockfile. Outputs, seeds and code deposited on GitHub and "
    "OSF, with a Zenodo DOI at publication.")

F["344-51"] = ("N = 100 simulated persons per replication, about 100 signals per person. R = 100 replications per "
               "scheme, 4 schemes: 400 datasets, each fitted once with M3 (400 fits).")

F["344-53"] = (
    "R = 100 per scheme gives a Monte Carlo SE of a mean Spearman correlation of about 0.01 (Study 1: 0.005-0.010 with "
    "R = 200), small against the differences implied by the expected-information computation (asymptotic SE of alpha "
    "differs by a factor of about 2 between fixed and random or eventcont). Cost: about 100-150 hours at the Study 1 "
    "benchmark of 12-23 minutes per M3 fit.")

F["344-55"] = ("The study ends when R = 100 replications per scheme have been fitted. R is not increased after results "
               "are seen. No interim analysis. If an execution error prevents a fit, the fit is rerun once with the same "
               "seed; a second error counts as a failed fit.")

F["344-58"] = ("Sampling scheme, 4 levels: fixed, random, twolag, eventcont (definitions in Study design). All other "
               "design values are held at the Study 1 pilot values.")

F["344-62"] = (
    "Estimands (truth known by construction): per person alpha_p and log delta_p; population mu_alpha, mu_logdelta, "
    "tau_alpha, tau_logdelta, rho; and the posterior correlation of (mu_alpha, mu_logdelta) as a measure of the ridge. "
    "Performance measures per scheme, each with its Monte Carlo SE: convergence rate (location rule; strict rule "
    "secondary); individual level: Spearman correlation between true and posterior-mean alpha_p and log delta_p "
    "(computed per replication, then averaged), mean individual 95% interval coverage, normalized RMSE, shrinkage "
    "ratio; population level: bias and 95% coverage of mu_alpha and mu_logdelta, posterior SD of mu_logdelta, "
    "posterior correlation of (mu_alpha, mu_logdelta). All measures reported conditional on converged fits and "
    "unconditionally (a non-converged fit counts as no estimate and non-coverage; for the unconditional Spearman a "
    "non-converged replication contributes a Spearman of 0).")

F["344-66"] = ("delta_p = exp(log delta_p); Spearman per replication over the N persons; difference between schemes = "
               "difference of means over replications, with MCSE sqrt(MCSE1^2 + MCSE2^2); MCSE of a mean = SD/sqrt(R).")

F["344-71"] = (
    "One estimator: M3, the hierarchical Bayesian model of Study 1 (Stan program stan/m3_hier_r1_rs.stan, reduce_sum "
    "form of Study 1 Amendment 2), non-centered parameterization, same priors as Study 1 (mu_beta, mu_alpha ~ "
    "N(0, 1.5^2); mu_logdelta ~ N(log 0.5, 1.5^2); tau_beta, tau_alpha ~ half-N(0, 0.5^2); tau_logdelta ~ half-N(0, 1); "
    "rho ~ N(0, 0.5^2) on (-1, 1)). 4 chains, warmup 1000, sampling 2000, adapt_delta 0.95. No comparators.\n"
    "Convergence (Study 1 after its Amendment 1): a fit converges if, for mu_beta, mu_alpha and mu_logdelta, R-hat <= "
    "1.01, bulk and tail ESS >= 400 and divergent transitions <= 0.5% of iterations, with no execution error. The strict "
    "rule (all seven population parameters) is reported as secondary. Convergence is an outcome, not a gate: no go/no-go "
    "rule.")

F["344-75"] = "delta on the log scale; alpha on the log-odds scale; time in units of dt. No other transformations."

F["344-77"] = (
    "Each confirmatory hypothesis is a directional contrast of the mean over replications of a measure between two "
    "schemes (H1-H3) or a bound on a mean (H4), using the unconditional measures. A contrast is supported if the 95% "
    "Monte Carlo interval of the difference (difference +- 1.96*sqrt(MCSE1^2 + MCSE2^2)) lies wholly on the predicted "
    "side of zero, refuted if it lies wholly on the other side, inconclusive otherwise. H4 is supported if the upper end "
    "of the 95% Monte Carlo interval of the mean Spearman of individual alpha is below 0.70 for all four schemes, and "
    "refuted for a scheme whose lower end is at or above 0.70. No multiplicity correction; all four results are "
    "reported together whatever their outcome. If H1 and H2 are refuted, the paper states that the information "
    "computation does not predict finite-sample recovery under M3.")

F["344-79"] = ("All replications are kept and reported. No scheme is excluded for failing to converge. No outlier "
               "removal.")

F["344-81"] = "Not applicable: the generated data are complete by design."

F["344-83"] = (
    "Exploratory, reported without a test decision: all other pairwise contrasts between schemes (including eventcont "
    "versus random and twolag versus fixed); all measures for log delta; population bias and coverage; the rank "
    "agreement across schemes between the asymptotic SE of alpha from the information computation and the observed "
    "Spearman of alpha; convergence rates and divergences by scheme. Any analysis not listed here is labelled "
    "exploratory; changes are logged as dated updates of this registration.")

F["344-86"] = (
    "Relation to Study 1. Study 1 is OSF registration 10.17605/OSF.IO/SMZTQ with Amendments 1-4 (repository folder "
    "OSF). Its pilot is the registered result (NO-GO / pivot). Its Amendment 3 states that no second pilot and no full "
    "grid of Study 1 will be run; that decision stands. Study 2 is not a second pilot of Study 1 and not its grid: it "
    "asks a different question (which sampling schemes carry information about alpha and delta separately), includes "
    "two schemes Study 1 never ran (random and event-contingent), has its own hypotheses and new seeds, has no go/no-go "
    "rule, and cannot change any result or decision of Study 1.\n"
    "Disclosure: designed after Study 1. Study 2 was planned on 2026-12-08, after the Study 1 pilot was run, analysed "
    "and diagnosed. It was motivated by (a) the project's literature review (version 1.3, 2026-12-08), which found the "
    "comparison of EMA sampling schemes for per-person alpha and delta with a binary outcome to be open, and (b) the "
    "expected-information computation described in Foreknowledge. Study 1 already used the non-centered "
    "parameterization, so its convergence failure is not attributed to centering (Amendment 4 of Study 1).\n"
    "Background. For a*exp(-b*t), the locally optimal design for the parameters has support at t = 0 and t ~ 1.28/b "
    "(Dette, Melas & Pepelyshev, 2006, Annals of the Institute of Statistical Mathematics, doi:10.1007/s10463-006-0031-2): "
    "observations close to the event and at about 1.3 decay-times carry most of the information. EMA schemes differ in "
    "where they place lags relative to these points.\n"
    "Authorship and use of AI. As Study 1: study planned and conducted by the registering author; a language model "
    "(Claude, Anthropic) assisted with planning documents, code and the information computation; all code is checked by "
    "the author.\n"
    "References. Morris, White and Crowther (2019), Statistics in Medicine 38, 2074-2102, doi:10.1002/sim.8086. Siepe "
    "et al. (2024), Psychological Methods, doi:10.1037/met0000695. Dette, Melas and Pepelyshev (2006), doi:"
    "10.1007/s10463-006-0031-2.")

if __name__ == "__main__":
    print(json.dumps({"title": TITLE, "description": DESCRIPTION, "fields": F}))
