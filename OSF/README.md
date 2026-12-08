# OSF: amendments to the registration

Registration: OSF DOI [10.17605/OSF.IO/SMZTQ](https://doi.org/10.17605/OSF.IO/SMZTQ). The registered protocol is in `docs/pre_registro_osf_p2.md`.

| File | Date | Status | Deposited on OSF |
|---|---|---|---|
| `emenda_01_2026-12-05.md` | 2026-12-05 | In force | Yes, registration Update approved 2026-12-08 |
| `emenda_02_2026-12-06.md` | 2026-12-06 | In force | Yes, registration Update approved 2026-12-08 |
| `emenda_03_2026-12-07.md` | 2026-12-07 | In force | Yes, registration Update approved 2026-12-08 |
| `emenda_04_RASCUNHO.md` | 2026-12-07 | Draft of scope, superseded by Amendment 4 | No |
| `emenda_04_2026-12-08.md` | 2026-12-08 | In force (commit `9deb9b4`, merged into `main`) | Yes, registration Update approved 2026-12-08 |

Amendments 1 to 3 were first committed under `docs/` (Amendment 3 at commit `51e52a8`) and moved to this folder without changes to their text; `git log --follow` shows their full history. An amendment is in force from the date of its commit.

How they are deposited: the registration was created without an OSF project, so files cannot be attached to it. The amendments are deposited through a registration Update (OSF "Update", with a revision justification): an "AMENDMENTS" section listing Amendments 1 to 4 with their dates and commits was appended to the registration's last field, and the Study 2 text was appended, marked "[ADDED BY AMENDMENT 4, 2026-12-08, AFTER THE PILOT RESULT]", to the fields it concerns. The Update was submitted and approved by the registration's admin on 2026-12-08. The full texts stay in this folder.

Study 2 (added to this registration as RQ4 by Amendment 4): protocol in `estudo2/preregistro_estudo2.md`, expected-information computation in `estudo2/fisher_info_schemes.py`. Code: `R/study2_config.R`, `R/study2_analysis.R`, `run_study2.R`, `analyze_study2.R`. Before any Study 2 replication is fitted, the code is frozen under the git tag `study2-v1` and its commit hash is recorded in a further dated Update of the registration.
