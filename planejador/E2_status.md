# Planejador: estado da implementação (2026-12-08)

O pacote `emaconsequence` foi implementado num repositório próprio (local, commit ff620e2 em `main`;
ainda sem remoto). Esta branch guarda só a especificação (E1, commit 952cd6f) e este registro.

- Verificações da seção 7 da especificação: V1a, V1b, V1c, V1d, V1e, V2, V3 e V4 passam. O V5 fica pendente
  (Estudo 1 braço 2 agora; Estudo 2 só depois do passo 22).
- Resultados e decisões tomadas antes de computar: `inst/validation/README.md` do pacote.
- Uma escolha não fixada na especificação, tomada antes de computar e registrada em
  `inst/validation/V1d_selection.R`: o contraste primário do V1d é random vs fixed. Os outros três esquemas
  são secundários e só reportados.
- Nenhum arquivo congelado foi alterado. Nenhum shard nem saída do Estudo 2 foi lido.
