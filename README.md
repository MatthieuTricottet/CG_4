# CG4: compact groups of galaxies, Paper IV

Pre-registration, design calculations and, later, analyses of the fourth paper of
the series on compact groups (CGs) of galaxies (Tricottet, Mamon et al.). Paper IV
is a pre-registered, sequential replication in DESI (DR1, then DR2, then the final
survey) of the contrasts between the satellites of compact quartets (CG4) and those
of ordinary group cores (Control4C), with GAMA as the calibration survey.

**Status (11 December 2026).** The protocol is a draft,
[`docs/preenregistrement_papier_IV_brouillon.md`](docs/preenregistrement_papier_IV_brouillon.md)
(v0.6, in French), awaiting the decisions of Matthieu Tricottet and Gary Mamon
listed in its § 13. It has not been deposited. Until it is, **no DESI galaxy
measurement may be downloaded or looked at** (see [`AGENTS.md`](AGENTS.md)).

Repository: <https://github.com/MatthieuTricottet/CG_4>. It was split from
[CG_3](https://github.com/MatthieuTricottet/CG_3)
(Paper III) on 11 December 2026. CG_3 commit `2f1dce9` holds the last state in which
both papers shared one repository.

## Layout

```
CG_4/
├── AGENTS.md           instructions for every AI agent (Claude, Codex, Antigravity)
├── docs/               pre-registration draft, ideas, Paper IV analysis registry
├── design/             design and power calculations of the pre-registration
├── analyses/           registered calibrations (R-2026-27 on SDSS) and future DESI/GAMA analyses
├── src/cg4/            paths, value store and producer runner (python -m cg4)
├── tests/              pytest suite of the cg4 layer
├── paper/values/       numbers written by the producers (\defval fragments, versioned)
├── contexte/           frozen copies of the CG_3 brainstorm and plan of action
└── references/         articles (PDFs, not versioned)
```

## Dependence on CG_3

CG_4 does not copy the SDSS data or the shared library. It imports the `cg3`
package from the sibling checkout `../CG_3` (editable install) and reads the frozen
SDSS tables through `cg3.paths`; the R-2026-27 calibration also imports the Paper III
sample code in `CG_3/analyses/`. CG_4 never writes into CG_3. Set `CG3_ROOT` if the
checkout is elsewhere.

## Quick start

```bash
git clone https://github.com/MatthieuTricottet/CG_3 ../CG_3   # if not already there
python3.13 -m venv .venv
.venv/bin/pip install -r ../CG_3/requirements.lock
.venv/bin/pip install --no-deps -e ../CG_3 -e .
.venv/bin/python -m cg4 --list         # the producers and what they compute
.venv/bin/python -m cg4                # run them all (about 40 s), rewrite paper/values/
.venv/bin/python -m pytest -q          # tests of the cg4 layer
```

`python -m cg4 --only NAME ...` runs some producers; `--index-only` only rewrites
`paper/values/index.tex`. Each producer prints a report, archived next to its script
as `<script>.txt`, and writes `paper/values/<producer>.tex`; logs go to
`output/logs/` (not versioned). The values use the `\defval`/`\val` macros of
`paper/cgvalues.sty`, copied from CG_3.
