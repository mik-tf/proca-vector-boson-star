# Provenance

This file records how the paper was made. Certificates and checks can be repeated from `code/`.

## Timeline

| Date | Step |
|---|---|
| 2026-12-25 | Numerical exploration of the branch and of the pulsation operator with mpmath |
| 2026-12-25 | Interval certificate `code/proca_cert.c`, run at -O2 and -O0 with identical output |
| 2026-12-25 | Independent mpmath check: 311 tests, 0 violations |
| 2026-12-25 | Paper and companion introduction, version 1.0 |
| 2026-12-25 | AI referee round 1 (Gemini) on commit ee3d94dd: 0 fatal, 3 major, 6 minor points |
| 2026-12-25 | Revision answering all nine points; certificate and mpmath check run again |
| 2026-12-25 | AI referee round 2 (Claude) on commit ed6260c1: minor revisions, 1 major and 2 minor points |
| 2026-12-25 | AI writing review (Claude) of the same commit: changes asked in wording, captions and layout |
| 2026-12-25 | Second revision; the eigenvalues of Figure 3(b) recomputed with `code/lowest_mode.py`, replacing values typed in by hand that were 5 to 20 percent off |
| 2026-12-25 | Third mathematical round (Claude, fresh context) on commit 01779b57: minor revisions |
| 2026-12-25 | Second writing review and gate assessment (Claude) on commit 01779b57: writing review not passed, corrections requested |
| 2026-12-25 | Third revision: tail lemma for the Jacobian written out, sign check on whole subcells, uniqueness data printed by the certifier, both records and the `mpmath` cross-check run again, writing corrected |
| 2026-12-25 | Third writing review and gate assessment (Claude) on commit 20aca362: writing review not passed; title range, reused symbols, record names and audit wording to correct |
| 2026-12-25 | Fourth revision: wording, notation and titles corrected; no theorem, proof step, code or result changed |
| 2026-12-25 | AI referee round 4 (Gemini, independent cross-family) and writing review on commit a30be226: 0 fatal, 0 major, 0 minor, ACCEPT; independent -O0/-O2 certificate replay and algebra checks matched archived records |
| 2026-12-25 | Residual-risk audit: printed decimals rounded outward (three decimals in the paper were inward in the last digit and one binding value was over-rounded), 12 paired sabotage controls and a 1347-point edge scan added; receipt in `results/residual_risk_audit_2026-12-25.txt` |
| 2026-12-25 | AI referee round 5 and writing review (Claude, fresh context, not cross-family) on commit 94e9c643: 0 fatal, 0 major, 0 minor, ACCEPT; part of the certificate rerun by the reviewer |

## Not done

No human referee has examined the proof. The boundary scan is a floating-point search, not a proof. There is no Lean formalization.

## Authorship

The author is Michaël Perreault. The use of AI is stated in the paper.

`zmcheck.py` reads the file `puls.pkl` that `puls.py` writes in the current directory, so run `puls.py` first.
