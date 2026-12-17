"""Donor-level paired pathway testing: pairing, the n=8 resolution limit, and BH."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from pbatlas import donorlevel as D


def counts_frame(n_donors=8, n_genes=200, effect=0.0, seed=0) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Pseudobulk counts for n donors under two conditions, with 20 'pathway' genes raised in the
    stimulated arm by ``effect`` on the log scale.

    200 genes rather than 40, so the set is 10% of the panel. set_score subtracts the mean over
    all tested genes, so a set covering half the panel drags the background with it and every
    other set appears to move in the opposite direction. Real Hallmark sets are a few per cent of
    a filtered pseudobulk panel; a 50% fixture tests arithmetic that cannot occur.
    """
    rng = np.random.default_rng(seed)
    idx, rows, meta = [], [], []
    for d in range(n_donors):
        base = rng.lognormal(mean=5.0, sigma=0.4, size=n_genes)
        for cond in ("ctrl", "stim"):
            x = base * rng.lognormal(0, 0.05, size=n_genes)
            if cond == "stim" and effect:
                x[:20] *= 2 ** effect
            idx.append(f"D{d}_{cond}")
            rows.append(x)
            meta.append({"donor": f"D{d}", "condition": cond})
    counts = pd.DataFrame(np.array(rows), index=idx,
                          columns=[f"G{i:03d}" for i in range(n_genes)])
    return counts, pd.DataFrame(meta, index=idx)


SETS = {"pathway": [f"G{i:03d}" for i in range(20)],
        "unrelated": [f"G{i:03d}" for i in range(20, 40)]}
ALL_GENES = [f"G{i:03d}" for i in range(200)]
KW = dict(donor_key="donor", condition_key="condition", test="stim", ref="ctrl")


class TestResolutionLimit:
    @pytest.mark.parametrize("n,floor", [(8, 0.0078125), (6, 0.03125), (5, 0.0625)])
    def test_the_signed_rank_floor_is_two_over_two_to_the_n(self, n, floor):
        assert D.p_floor(n) == pytest.approx(floor)

    def test_below_six_donors_nothing_can_reach_0_05(self):
        """Reporting a null at n=5 would be reporting the test's own resolution."""
        assert D.p_floor(5) > 0.05

    def test_the_published_floors_match_the_formula(self):
        for n, f in D.SIGNED_RANK_P_FLOOR.items():
            assert D.p_floor(n) == pytest.approx(f)

    def test_the_floor_is_reported_on_every_row(self):
        counts, meta = counts_frame()
        out = D.test_all_sets(counts, meta, SETS, **KW)
        assert np.allclose(out["p_floor"].to_numpy(), 0.0078125)
        assert (out["p_signed_rank"] >= out["p_floor"] - 1e-12).all()


class TestPairing:
    def test_an_unpaired_donor_is_dropped_not_averaged(self):
        """An unpaired donor folded into a paired test is the exact mistake at the cell level
        that this module exists to avoid at the donor level."""
        counts, meta = counts_frame(n_donors=8)
        counts = counts.drop(index="D7_stim")
        meta = meta.drop(index="D7_stim")
        diffs = D.paired_differences(D.set_score(counts, SETS["pathway"]), meta, **KW)
        assert len(diffs) == 7 and "D7" not in diffs.index

    def test_a_missing_condition_entirely_gives_no_pairs(self):
        counts, meta = counts_frame(n_donors=4)
        keep = meta.condition == "ctrl"
        diffs = D.paired_differences(D.set_score(counts[keep.to_numpy()], SETS["pathway"]),
                                     meta[keep], **KW)
        assert diffs.empty

    def test_the_difference_is_stim_minus_ctrl(self):
        counts, meta = counts_frame(effect=1.0, seed=3)
        diffs = D.paired_differences(D.set_score(counts, SETS["pathway"]), meta, **KW)
        assert (diffs > 0).all(), "a raised pathway must give positive differences"


class TestDetection:
    def test_a_real_paired_effect_is_detected(self):
        counts, meta = counts_frame(effect=1.0, seed=1)
        out = D.test_all_sets(counts, meta, SETS, **KW).set_index("term")
        assert out.loc["pathway", "p_signed_rank"] == pytest.approx(0.0078125)
        assert out.loc["pathway", "n_positive"] == 8

    def test_an_unaffected_set_is_separated_by_effect_size_not_by_significance(self):
        """The discriminator here is the median difference, not the FDR.

        Raising one set shifts the all-gene mean that set_score subtracts, so every other set
        picks up a small opposite shift. It is small but highly consistent across donors, and a
        consistent small shift is detectable - the unaffected set reaches FDR < 0.05 too. What
        separates them is magnitude: an order of magnitude in the median difference. Any reading
        of these results that ranks by p-value alone will call the echo a discovery.
        """
        counts, meta = counts_frame(effect=1.0, seed=1)
        out = D.test_all_sets(counts, meta, SETS, **KW).set_index("term")
        real = out.loc["pathway", "median_diff"]
        echo = out.loc["unrelated", "median_diff"]
        assert real > 0 > echo
        assert abs(real) > 8 * abs(echo)

    def test_no_effect_gives_no_calls(self):
        counts, meta = counts_frame(effect=0.0, seed=2)
        out = D.test_all_sets(counts, meta, SETS, **KW)
        assert (out["fdr_ttest"] > 0.05).all()

    def test_sets_with_too_few_measured_genes_are_skipped(self):
        counts, meta = counts_frame()
        out = D.test_all_sets(counts, meta, {"tiny": ["G000", "G001"]}, min_genes=10, **KW)
        assert out.empty


class TestBenjaminiHochberg:
    def test_matches_a_worked_example(self):
        got = D.benjamini_hochberg([0.01, 0.02, 0.03, 0.3])
        assert got == pytest.approx([0.04, 0.04, 0.04, 0.3])

    def test_is_monotone_in_the_sorted_p_values(self):
        rng = np.random.default_rng(0)
        p = rng.uniform(size=50)
        adj = D.benjamini_hochberg(p)
        assert np.all(np.diff(adj[np.argsort(p)]) >= -1e-12)

    def test_nans_are_carried_through_not_called_significant(self):
        """A set the test could not evaluate must not become a discovery."""
        got = D.benjamini_hochberg([0.001, np.nan, 0.5])
        assert np.isnan(got[1]) and got[0] < 0.05

    def test_all_nan_input_returns_all_nan(self):
        assert np.isnan(D.benjamini_hochberg([np.nan, np.nan])).all()


class TestComparisonWithPooled:
    def test_counts_the_overlap_and_what_only_pooling_found(self):
        donor = pd.DataFrame({"term": ["a", "b", "c"], "fdr_ttest": [0.01, 0.01, 0.9]})
        out = D.compare_with_pooled(donor, ["a", "c", "d"], fdr=0.25)
        assert out["n_donor_level"] == 2 and out["n_pooled"] == 3
        assert out["n_both"] == 1
        assert out["n_pooled_only"] == 2        # c and d
        assert out["n_donor_only"] == 1         # b

    def test_pooled_only_examples_are_named(self):
        donor = pd.DataFrame({"term": ["a"], "fdr_ttest": [0.9]})
        out = D.compare_with_pooled(donor, ["x", "y"])
        assert out["pooled_only_examples"] == ["x", "y"]

class TestScoreIsRelativeToBackground:
    """set_score is a *relative* score: a set's value depends on what the other genes do.

    This is a property of the method, not a defect, and it is the reason the fixture above keeps
    the set to 10% of the panel. Encoding it here so nobody later 'fixes' a test by widening the
    set and quietly turns every unrelated pathway into a discovery.
    """

    def test_raising_half_the_panel_pushes_the_other_half_down(self):
        counts, meta = counts_frame(n_genes=40, effect=1.0, seed=1)
        out = D.test_all_sets(counts, meta, SETS, **KW).set_index("term")
        assert out.loc["pathway", "median_diff"] > 0
        assert out.loc["unrelated", "median_diff"] < 0
        assert out.loc["pathway", "median_diff"] == pytest.approx(
            -out.loc["unrelated", "median_diff"], rel=1e-6)

    def test_at_a_realistic_set_size_the_background_barely_moves(self):
        counts, meta = counts_frame(n_genes=200, effect=1.0, seed=1)
        out = D.test_all_sets(counts, meta, SETS, **KW).set_index("term")
        assert out.loc["pathway", "median_diff"] > 0.8
        assert abs(out.loc["unrelated", "median_diff"]) < 0.15
