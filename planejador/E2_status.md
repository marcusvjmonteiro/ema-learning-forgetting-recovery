# Planejador: estado da implementação (2026-12-08)

O pacote `emaconsequence` foi implementado num repositório próprio (local, commit 5561ef6 em `main`;
ainda sem remoto). Esta branch guarda só a especificação (E1, commit 952cd6f) e este registro.

- Verificações da seção 7 da especificação: V1a, V1b, V1c, V1d, V1e, V2, V3 e V4 passam. O V5 fica pendente
  (Estudo 1 braço 2 agora; Estudo 2 só depois do passo 22).
- Resultados e decisões tomadas antes de computar: `inst/validation/README.md` do pacote.
- Uma escolha não fixada na especificação, tomada antes de computar e registrada em
  `inst/validation/V1d_selection.R`: o contraste primário do V1d é random vs fixed. Os outros três esquemas
  são secundários e só reportados.
- Nenhum arquivo congelado foi alterado. Nenhum shard nem saída do Estudo 2 foi lido.

## Desvios e interpretações da especificação (para a auditoria)

1. **V1d, contraste primário.** A especificação não nomeia o esquema. A escolha foi fixada antes de computar
   (ver acima).
2. **`jitter` em cronogramas diários.** A tabela da §3.2 diz "`fixed` ± 50% do intervalo". Implementado como
   deslocamento de cada prompt em até ±25% do intervalo, de modo que os intervalos consecutivos variem cerca de
   ±50%. É a mesma semântica do `jitter` dos Estudos 1–2 (intervalos dt·(1 + U(−0,5; 0,5))).
3. **Índice de carga e caixa validada em cronogramas diários.** Δt = intervalo planejado / `opportunity` (o
   intervalo entre prompts respondidos dentro do dia). A especificação diz "mean within-day gap" sem tratar o
   thinning.
4. **Teste V2.** A primeira versão do teste usava tolerância mais estreita que a da especificação e falhou por
   ruído (0,308 contra 0,300). Foi alinhada aos 3 MCSE da especificação, sem afrouxar além dela.
5. **Bug corrigido durante o V1d:** `m3_elicit()` recusava κ = 1, que está dentro da caixa C13g.
6. **Documentação.** O roxygen2 não pôde ser instalado no contêiner. Os arquivos Rd são gerados por
   `tools/roxy_lite.R` a partir dos comentários roxygen.
7. **Laplace (camada 2b) em cronogramas diários, noite e `opportunity`:** sem referência externa. Apenas o
   caminho dos esquemas do artigo foi validado (V1e).
