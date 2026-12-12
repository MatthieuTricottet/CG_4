"""Registry of the CG4 producers, in run order.

A producer is a script that prints a report (archived next to it as
``<script>.txt``) and writes its numbers to ``paper/values/<name>.tex`` through
``cg4.values.value_store``. Every SDSS input is read from the CG3 checkout.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from cg3 import paths as cg3

from cg4 import paths


@dataclass(frozen=True)
class Producer:
    """One producer script.

    name: unique, also the name of its value fragment; author: LLM or person who
    wrote it; script: run as ``python <script>`` from the CG4 root; inputs: files
    that must exist; description: one line for ``python -m cg4 --list``.
    """

    name: str
    author: str
    script: Path
    inputs: tuple[Path, ...] = field(default_factory=tuple)
    description: str = ""

    @property
    def output(self) -> Path:
        """Archived report: the script's stdout, next to the script."""
        return self.script.with_suffix(".txt")

    @property
    def values_path(self) -> Path:
        return paths.VALUES_DIR / f"{self.name}.tex"


_SDSS_SATELLITES = (cg3.PARENT_CORES, cg3.PARENT_SATELLITES, cg3.PARENT_GALAXIES, cg3.TRACTOR_PARENT,
                    cg3.PAPER2_DATA / "galspecindx_dr12.csv", cg3.WP0_FETCHED / "sdss_photo_shape.csv",
                    cg3.PAPER2_DATA / "CG4_Groups.csv", cg3.PAPER2_DATA / "Control4C_Groups.csv")

PRODUCERS: tuple[Producer, ...] = (
    Producer("claude_tour4_preenregistrement_plan", "claude", paths.DESIGN_DIR / "tour4_preenregistrement_plan.py",
             inputs=(cg3.WP0_GALAXIES_MASTER,),
             description="Brainstorm round 4: design numbers of the pre-registration (GZ DESI depth, "
                         "sequential bounds, power)."),
    Producer("claude_centroid_dn4000", "claude", paths.ANALYSES_DIR / "centroid_dn4000.py",
             inputs=_SDSS_SATELLITES,
             description="R-2026-27: SDSS Dn4000 reference of test (iv) (EMI and SE)."),
    # Reads the R-2026-27 fragment, so it runs after it.
    Producer("claude_tour5_test_iv_puissance", "claude", paths.DESIGN_DIR / "tour5_test_iv_puissance.py",
             inputs=(cg3.WP0_GALAXIES_MASTER, paths.VALUES_DIR / "claude_centroid_dn4000.tex"),
             description="Round 5: fibre apertures and power of tests (i)-(iv) with test (iv) weighted."),
    # Reads the tour 4, tour 5 and R-2026-27 fragments, so it runs after them. No data.
    Producer("claude_tour6_validation_sequentielle", "claude", paths.DESIGN_DIR / "tour6_validation_sequentielle.py",
             inputs=(paths.VALUES_DIR / "claude_tour4_preenregistrement_plan.tex",
                     paths.VALUES_DIR / "claude_tour5_test_iv_puissance.tex",
                     paths.VALUES_DIR / "claude_centroid_dn4000.tex"),
             description="R4-2026-01: Monte-Carlo validation of the sequential plan (family-wise error, "
                         "power, stopping by release)."),
    Producer("claude_tour6_kappa_sfsm", "claude", paths.DESIGN_DIR / "tour6_kappa_sfsm.py",
             inputs=(cg3.PARENT_SATELLITES, cg3.WP0_FETCHED / "gz_desi.tsv",
                     cg3.PROJECT_ROOT / "paper" / "values" / "gemini_desi_baselines.tex",
                     paths.VALUES_DIR / "claude_centroid_dn4000.tex"),
             description="R4-2026-03: SFSM scale kappa and continuous EMI and power of tests (i) and (ii)."),
)


def by_name(names: list[str] | tuple[str, ...]) -> list[Producer]:
    """Producers named in *names*, in registry order; unknown names raise KeyError."""
    known = {p.name for p in PRODUCERS}
    unknown = sorted(set(names) - known)
    if unknown:
        raise KeyError(f"unknown producer(s): {', '.join(unknown)}")
    return [p for p in PRODUCERS if p.name in names]
