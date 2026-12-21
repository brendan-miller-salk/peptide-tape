"""Cross-check peptape.ladder against the atlas's prosit_pipeline.py functions
(theoretical_by_ladder, match_ladder, coverage_stats), loaded by AST without
importing the module. Skipped when the atlas repo is not next to this package.

    ATLAS=../Github pytest tests/test_ladder_vs_atlas.py
"""
import ast
import os
from pathlib import Path

import numpy as np
import pytest

from peptape import ladder as ld

SRC = Path(os.environ.get("ATLAS", Path(__file__).resolve().parents[2] / "Github")) / \
    "Code/Peptide_TMT_analysis/prosit/prosit_pipeline.py"
pytestmark = pytest.mark.skipif(not SRC.exists(), reason="atlas repo not found")


@pytest.fixture(scope="module")
def atlas():
    tree = ast.parse(SRC.read_text())
    want = {"theoretical_by_ladder", "match_ladder", "_longest_run", "coverage_stats"}
    consts = {"PROTON_MASS", "H2O_MASS", "CLEAR_MZ_LO", "CLEAR_MZ_HI"}
    body = [n for n in tree.body if (isinstance(n, ast.FunctionDef) and n.name in want) or
            (isinstance(n, ast.Assign) and any(getattr(t, "id", None) in consts for t in n.targets))]
    ns = {"np": np}
    exec(compile(ast.Module(body=body, type_ignores=[]), str(SRC), "exec"), ns)
    return ns


def test_random_psms_agree(atlas):
    rng = np.random.default_rng(0)
    aas = list("ACDEFGHKLMNPQRSTVWY")
    for _ in range(300):
        n = rng.integers(6, 25)
        pep = "".join(rng.choice(aas, n))
        z = int(rng.integers(2, 5))
        mods = {i: 57.02146 for i, a in enumerate(pep) if a == "C"}
        mods.update({i: 229.16293 for i, a in enumerate(pep) if a == "K"})
        nterm = 229.16293 if rng.random() < 0.5 else 0.0
        theo = [x["theo_mz"] for x in atlas["theoretical_by_ladder"](pep, mods, nterm, z)]
        # spectrum: a random subset of true ions, jittered within +/-25 ppm, plus noise peaks
        keep = rng.random(len(theo)) < rng.uniform(0.2, 1.0)
        obs = np.array(theo)[keep] * (1 + rng.uniform(-25e-6, 25e-6, keep.sum()))
        obs = np.concatenate([obs, rng.uniform(100, 2000, 200)])
        lad = atlas["match_ladder"](atlas["theoretical_by_ladder"](pep, mods, nterm, z), obs,
                                    np.ones_like(obs), 20.0, 125.5, 131.5)
        b = {x["ordinal"] for x in lad if x["matched"] and x["ion_type"] == "b"}
        y = {x["ordinal"] for x in lad if x["matched"] and x["ion_type"] == "y"}
        ref = atlas["coverage_stats"](b, y, len(pep))
        new = ld.score_psm(pep, mods, nterm, 0.0, z, obs, ppm=20.0, window=(125.5, 131.5))
        for k_ref, k_new in [("b_coverage_pct",) * 2, ("y_coverage_pct",) * 2, ("by_union_coverage_pct",) * 2,
                             ("longest_by_run",) * 2, ("full_b_ladder", "full_b"), ("full_y_ladder", "full_y"),
                             ("full_by_union",) * 2, ("consec5",) * 2]:
            assert ref[k_ref] == new[k_new], (pep, z, k_ref, ref[k_ref], new[k_new])
        assert sum(x["matched"] for x in lad) == new["n_ions_matched"]
