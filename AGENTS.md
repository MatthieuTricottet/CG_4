# Instructions for AI agents working in CG_4

This file is the single source of instructions for every agent in this project:
Claude (Claude Code reads it through `CLAUDE.md`), Codex (reads `AGENTS.md`) and
Antigravity / Gemini (reads `AGENTS.md`; `GEMINI.md` points here). Read it in full
before any work. Read [`README.md`](README.md) for the layout and the commands.

## What this project is

Paper IV of the compact-group series of Matthieu Tricottet (PI) and Gary Mamon:
a pre-registered, sequential replication in DESI (DR1 → DR2 → final survey) of the
CG4 versus Control4C contrasts, with GAMA for calibration and MAGGIE-L as the
primary host finder. The protocol is the draft
[`docs/preenregistrement_papier_IV_brouillon.md`](docs/preenregistrement_papier_IV_brouillon.md);
its § 13 lists what Matthieu and Gary still have to decide. Background: the frozen
brainstorm and plan of action in [`contexte/`](contexte/README.md). Ideas not (yet)
in the protocol: [`docs/idees_papier_IV.md`](docs/idees_papier_IV.md).

Paper III (SDSS, z ≈ 0) lives in the sibling checkout `../CG_3`
(<https://github.com/MatthieuTricottet/CG_3>). Work on Paper III does not belong here,
and Paper IV work does not belong in CG_3. CG_4 reads CG_3 (library `cg3`, frozen
SDSS tables, Paper III sample code) but never writes into it. Do not edit CG_3 from a
CG_4 task unless Matthieu asks; if a shared `cg3` function needs to change, say so.

## Rules (from the plan of action, § 2)

1. **Blinding on DESI.** Before the time-stamped deposit of the pre-registration, do
   not download, open or compute anything from DESI galaxy measurements (Tractor,
   GZ DESI, Dn4000, FastSpecFit, CIGALE, masses) at 0.0452 < z ≤ 0.0969. Only counts
   from the group tables alone (N, z, M₁, ⟨R_ij⟩, COV_FLAG) are allowed before
   deposit. When in doubt, stop and ask Matthieu.
2. **Register before running.** Every new analysis is written into
   [`docs/registre_analyses.md`](docs/registre_analyses.md) (question, specification,
   author, date) before it runs. New entries are numbered `R4-AAAA-NN` (CG_3 keeps the
   `R-AAAA-NN` series). A registered entry is never edited; a change of specification
   is a new entry. Ideally commit the registration before running; afterwards add an
   execution note with the results and the commit hash. No new exploratory SDSS
   contrasts: SDSS is frozen and closed (Paper III).
3. **Parent before label.** Build every core (BGG + 3 eligible satellites) before
   attaching the CG label by exact identity of the four members; never condition on
   the label.
4. **Every null has its positive control** showing the measurement could detect the
   effect in the relevant regime.
5. **Declare confirmatory or exploratory**, with the number of variants tried.

## Conventions

- **Language.** Documents in `docs/` and the registry are in French, as in CG_3.
  Code, reports and this file may be in English. Answer people in their language.
- **"cupcake"** marks an unverified estimate or assumption (for example the projected
  DESI counts). Keep the word until the number is measured.
- **Intervals** are 95 %, from host bootstraps (resample whole hosts; R-2026-24 to
  R-2026-27 used 3 999 draws, seed 20261211). In a manuscript, write $x^{+a}_{-b}$ with `\val{key_pm}`
  (offsets, not bounds), never `x [lo, hi]`.
- **No typed numbers.** A number that will reach a manuscript is computed by a
  producer and recorded in `paper/values/` through
  `cg4.values.value_store("<author>_<script>", source=__file__)`. Keys are lowercase
  snake_case with a prefix proper to the script, unique across CG_4 and CG_3 (a test
  checks both).
- **Adding a producer.** Put the script in `design/` (design and power) or
  `analyses/` (registered analyses); read inputs through `cg3.paths` (SDSS) or
  `cg4.paths`; register it in `src/cg4/producers.py`; run
  `.venv/bin/python -m cg4 --only NAME`, which archives the report as
  `<script>.txt` and refreshes `paper/values/index.tex`; run `.venv/bin/python -m pytest -q`.
- **Protocol versions.** Every change to the pre-registration draft adds a row to
  its version journal (version, date, author, what changed). A decision taken after
  seeing a result says so.

## Working alongside other agents

Claude, Codex and Antigravity may edit the same files in the same hours. Re-read a
file just before editing it and edit on top of what is there; never revert or
overwrite another agent's changes. Sign what you add (journal rows, registry
entries, brainstorm sections). For a new Paper IV brainstorm, create
`brainstorm/brainstorm.md` here and follow the CG_3 protocol: read the whole file,
then append a signed section `## <Agent> (<model>) — <date> : <title>`, with any
test script in `brainstorm/<agent>_tests/`.

## Git and sharing

- Commit or push only when Matthieu asks. CG_4 is a public git repository,
  <https://github.com/MatthieuTricottet/CG_4> (branch `main`, first commit on
  11 December 2026). Anything committed and pushed is public, including the
  pre-registration draft before its deposit.
- Registration dates count from commits: commit a registry entry before running
  the analysis, then commit the results and record their commit hash in a
  follow-up "Record commit <hash> for R4-AAAA-NN" commit, as in CG_3.
- `references/` holds article PDFs that are not versioned. The Paper II manuscript
  and supplement are unpublished: never upload, quote at length or share them.
