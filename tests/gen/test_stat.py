"""
Tests for edms.gen.stat

Hand-computed expected values on small inputs where feasible, cross-checked
against scipy/numpy for the statistical-test wrappers.
"""
import numpy as np
import pandas as pd
import pytest
from scipy.stats import (
    ttest_ind, ttest_rel, f_oneway, mannwhitneyu, wilcoxon, fisher_exact,
)

from edms.gen import stat as st


# --------------------------------------------------------------------------- #
# describe()
# --------------------------------------------------------------------------- #

def test_describe_basic_stats():
    df = pd.DataFrame({"a": [1.0, 2.0, 3.0, 4.0]})
    out = st.describe(df, cols=["a"])
    row = out.iloc[0]
    assert row["mean"] == pytest.approx(2.5)
    assert row["median"] == pytest.approx(2.5)
    assert row["min"] == 1.0
    assert row["max"] == 4.0
    assert row["range"] == pytest.approx(3.0)
    assert row["count"] == 4
    assert row["sum"] == pytest.approx(10.0)


def test_describe_from_file(tmp_path):
    df = pd.DataFrame({"a": [1.0, 2.0, 3.0]})
    pt = tmp_path / "data.csv"
    df.to_csv(pt, index=False)
    out = st.describe(str(pt), cols=["a"])
    assert out.iloc[0]["mean"] == pytest.approx(2.0)


def test_describe_save(tmp_path):
    df = pd.DataFrame({"a": [1.0, 2.0, 3.0]})
    st.describe(df, cols=["a"], file=str(tmp_path / "out.csv"))
    assert (tmp_path / "out.csv").exists()


# --------------------------------------------------------------------------- #
# difference()
# --------------------------------------------------------------------------- #

def test_difference_ttest_ind_two_groups():
    df = pd.DataFrame({
        "val": [1, 2, 3, 10, 11, 12],
        "grp": ["a", "a", "a", "b", "b", "b"],
    })
    out = st.difference(df, data_col="val", compare_col="grp", compare=["a", "b"],
                         same=False, para=True)
    expected_t, expected_p = ttest_ind(df[df.grp == "a"]["val"], df[df.grp == "b"]["val"])
    assert out.iloc[0]["p_value"] == pytest.approx(expected_p)
    assert out.iloc[0]["test"] == "Student's T-test"


def test_difference_ttest_rel_two_groups():
    df = pd.DataFrame({
        "val": [1, 2, 3, 2, 3, 4],
        "grp": ["a", "a", "a", "b", "b", "b"],
    })
    out = st.difference(df, data_col="val", compare_col="grp", compare=["a", "b"],
                         same=True, para=True)
    expected_t, expected_p = ttest_rel(df[df.grp == "a"]["val"], df[df.grp == "b"]["val"])
    assert out.iloc[0]["p_value"] == pytest.approx(expected_p)
    assert out.iloc[0]["test"] == "Paired Student's T-test"


def test_difference_anova_three_groups():
    df = pd.DataFrame({
        "val": [1, 2, 3, 10, 11, 12, 20, 21, 22],
        "grp": ["a"] * 3 + ["b"] * 3 + ["c"] * 3,
    })
    out = st.difference(df, data_col="val", compare_col="grp", compare=["a", "b", "c"],
                         same=False, para=True)
    expected_f, expected_p = f_oneway(
        df[df.grp == "a"]["val"], df[df.grp == "b"]["val"], df[df.grp == "c"]["val"]
    )
    anova_row = out[out["test"] == "1-way Anova Test"].iloc[0]
    assert anova_row["p_value"] == pytest.approx(expected_p)


def test_difference_mannwhitney():
    df = pd.DataFrame({
        "val": [1, 2, 3, 10, 11, 12],
        "grp": ["a", "a", "a", "b", "b", "b"],
    })
    out = st.difference(df, data_col="val", compare_col="grp", compare=["a", "b"],
                         same=False, para=False)
    expected_u, expected_p = mannwhitneyu(
        df[df.grp == "a"]["val"], df[df.grp == "b"]["val"], alternative="two-sided"
    )
    assert out.iloc[0]["p_value"] == pytest.approx(expected_p)


def test_difference_wilcoxon():
    df = pd.DataFrame({
        "val": [1, 2, 3, 4, 2, 3, 5, 6],
        "grp": ["a"] * 4 + ["b"] * 4,
    })
    out = st.difference(df, data_col="val", compare_col="grp", compare=["a", "b"],
                         same=True, para=False)
    expected_w, expected_p = wilcoxon(
        df[df.grp == "a"]["val"], df[df.grp == "b"]["val"]
    )
    assert out.iloc[0]["p_value"] == pytest.approx(expected_p)


def test_difference_invalid_compare_length_raises():
    # `compare` with fewer than 2 entries (para=True, same=False) has no
    # valid statistical test to run, so difference() should raise a clear,
    # catchable ValueError rather than crash with UnboundLocalError.
    df = pd.DataFrame({"val": [1, 2], "grp": ["a", "a"]})
    with pytest.raises(ValueError, match="Invalid compare"):
        st.difference(df, data_col="val", compare_col="grp", compare=["a"], same=False, para=True)


def test_difference_invalid_compare_length_raises_same_true():
    # Same bug/fix applies to the same=True, para=True branch.
    df = pd.DataFrame({"val": [1, 2], "grp": ["a", "a"]})
    with pytest.raises(ValueError, match="Invalid compare"):
        st.difference(df, data_col="val", compare_col="grp", compare=["a"], same=True, para=True)


# --------------------------------------------------------------------------- #
# correlation()
# --------------------------------------------------------------------------- #

def test_correlation_non_tidy_matches_pandas_corr():
    df = pd.DataFrame({"x": [1, 2, 3, 4], "y": [2, 4, 6, 9]})
    out = st.correlation(df, value_cols=["x", "y"], plot=False)
    expected = df[["x", "y"]].corr(method="pearson")
    pd.testing.assert_frame_equal(out, expected)


def test_correlation_tidy_pivot():
    df = pd.DataFrame({
        "sample": ["s1", "s1", "s2", "s2"],
        "gene": ["g1", "g2", "g1", "g2"],
        "val": [1.0, 2.0, 3.0, 4.0],
    })
    out = st.correlation(df, var_cols=["sample", "gene"], value_cols=["val"], plot=False)
    # pivot uses index=sample, columns=gene -> corr() then correlates the
    # resulting *columns*, i.e. the gene columns (g1, g2), each with one
    # value per sample.
    assert set(out.columns) == {"g1", "g2"}


def test_correlation_save(tmp_path):
    df = pd.DataFrame({"x": [1, 2, 3], "y": [1, 2, 3]})
    st.correlation(df, value_cols=["x", "y"], plot=False, file_data=str(tmp_path / "corr.csv"))
    assert (tmp_path / "corr.csv").exists()


# --------------------------------------------------------------------------- #
# weighted_correlation()
# --------------------------------------------------------------------------- #

def test_weighted_correlation_unweighted_matches_numpy_pearson():
    df = pd.DataFrame({"x": [1.0, 2.0, 3.0, 4.0], "y": [2.0, 1.0, 4.0, 3.0]})
    out = st.weighted_correlation(df, x="x", y="y", method="pearson")
    expected = np.corrcoef(df["x"], df["y"])[0, 1]
    assert out == pytest.approx(expected)


def test_weighted_correlation_all_equal_weights_matches_unweighted():
    df = pd.DataFrame({
        "x": [1.0, 2.0, 3.0, 4.0],
        "y": [2.0, 1.0, 4.0, 3.0],
        "w": [2.0, 2.0, 2.0, 2.0],
    })
    weighted = st.weighted_correlation(df, x="x", y="y", weight="w", method="pearson")
    unweighted = st.weighted_correlation(df, x="x", y="y", method="pearson")
    assert weighted == pytest.approx(unweighted)


def test_weighted_correlation_extreme_weight_dominates():
    # Point 0 given overwhelming weight should pull the correlation toward
    # whatever a 2-point correlation involving mostly that point implies;
    # here we just check the weighted correlation differs from unweighted
    # when weights are highly skewed and non-trivial.
    df = pd.DataFrame({
        "x": [1.0, 2.0, 3.0, -10.0],
        "y": [1.0, 2.0, 3.0, 10.0],
        "w": [1.0, 1.0, 1.0, 1000.0],
    })
    weighted = st.weighted_correlation(df, x="x", y="y", weight="w", method="pearson")
    unweighted = st.weighted_correlation(df, x="x", y="y", method="pearson")
    assert weighted != pytest.approx(unweighted)


def test_weighted_correlation_invalid_method_raises():
    df = pd.DataFrame({"x": [1.0, 2.0], "y": [1.0, 2.0]})
    with pytest.raises(ValueError):
        st.weighted_correlation(df, x="x", y="y", method="bogus")


# --------------------------------------------------------------------------- #
# corr_line() / weighted_corr_line()
# --------------------------------------------------------------------------- #

def test_corr_line_matches_polyfit():
    df = pd.DataFrame({"x": [1.0, 2.0, 3.0, 4.0], "y": [2.0, 4.0, 6.0, 8.0]})
    a, b = st.corr_line(df, x="x", y="y")
    expected_b, expected_a = np.polyfit(df["x"], df["y"], 1)
    assert a == pytest.approx(expected_a)
    assert b == pytest.approx(expected_b)
    # y = 2x exactly
    assert b == pytest.approx(2.0)
    assert a == pytest.approx(0.0, abs=1e-9)


def test_corr_line_draws_on_provided_axis():
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots()
    df = pd.DataFrame({"x": [1.0, 2.0, 3.0], "y": [1.0, 2.0, 3.0]})
    n_lines_before = len(ax.lines)
    st.corr_line(df, x="x", y="y", ax=ax)
    assert len(ax.lines) == n_lines_before + 1
    plt.close(fig)


def test_weighted_corr_line_equal_weights_matches_corr_line():
    df = pd.DataFrame({"x": [1.0, 2.0, 3.0, 4.0], "y": [1.0, 3.0, 2.0, 5.0], "w": [1.0] * 4})
    a1, b1 = st.corr_line(df, x="x", y="y")
    a2, b2 = st.weighted_corr_line(df, x="x", y="y", weight="w")
    assert a1 == pytest.approx(a2)
    assert b1 == pytest.approx(b2)


# --------------------------------------------------------------------------- #
# compare()
# --------------------------------------------------------------------------- #

def _compare_input_df():
    # 2 samples per condition, 2 variables. Condition 'ctrl' is the baseline.
    rows = []
    for cond, samples in [("ctrl", ["s1", "s2"]), ("treat", ["s3", "s4"])]:
        for s in samples:
            for var, count in [("v1", 100), ("v2", 50)]:
                rows.append({"sample": s, "cond": cond, "var": var, "count": count})
    return pd.DataFrame(rows)


def test_compare_aggregate_fc_is_one_when_counts_identical():
    df = _compare_input_df()
    out = st.compare(df, sample="sample", cond="cond", cond_comp="ctrl", var="var",
                      count="count", column_prefix="raw")
    # counts are identical between conditions -> FC should be ~1 for every variable
    assert out["raw_FC"].apply(lambda v: v == pytest.approx(1.0, abs=1e-6)).all()
    assert set(out["var"]) == {"v1", "v2"}
    assert (out["raw_compare"] == "ctrl").all()


def test_compare_replicate_mode_runs_and_has_fc():
    rows = []
    for cond in ["ctrl", "treat"]:
        for rep in ["r1", "r2"]:
            for var, count in [("v1", 100), ("v2", 50)]:
                rows.append({"sample": f"{cond}_{rep}", "cond": cond, "replicate": rep,
                             "var": var, "count": count})
    df = pd.DataFrame(rows)
    out = st.compare(df, sample="sample", cond="cond", cond_comp="ctrl", var="var",
                      count="count", replicate="replicate", column_prefix="raw")
    # The replicate-mode summary step names its FC/variability columns
    # without the column_prefix (unlike the aggregate-mode branch), so the
    # actual output column is 'FC_mean', not 'raw_FC'.
    assert "FC_mean" in out.columns
    assert (out["cond"] == "treat").all()
    # counts are identical across replicates/conditions -> FC should be ~1
    assert out["FC_mean"].apply(lambda v: v == pytest.approx(1.0, abs=1e-6)).all()


def test_compare_column_prefix_conflict_raises():
    df = _compare_input_df()
    df["pre_count"] = 1
    with pytest.raises(ValueError):
        st.compare(df, sample="sample", cond="cond", cond_comp="ctrl", var="var",
                   count="count", column_prefix="pre")


def test_compare_negative_pseudocount_raises():
    df = _compare_input_df()
    with pytest.raises(ValueError):
        st.compare(df, sample="sample", cond="cond", cond_comp="ctrl", var="var",
                   count="count", column_prefix="raw", pseudocount=-1)


def test_compare_default_column_prefix_works():
    # Using the documented default column_prefix='' should work for
    # ordinary, valid input (previously always raised ValueError because
    # the rename-collision check compared the count column's own name
    # against itself).
    df = _compare_input_df()
    out = st.compare(df, sample="sample", cond="cond", cond_comp="ctrl", var="var", count="count")
    assert out["FC"].apply(lambda v: v == pytest.approx(1.0, abs=1e-6)).all()
    assert set(out["var"]) == {"v1", "v2"}
    assert (out["compare"] == "ctrl").all()


# --------------------------------------------------------------------------- #
# replicate_variance() / group_variance() / icc_oneway() / shrink_estimates()
#
# One fixture throughout, small enough to do by hand:
#   A = [10, 12]  -> mean 11, variance 2
#   B = [20, 24]  -> mean 22, variance 8
#   C = [5]       -> singleton
# Pooled within-entity variance = (1*2 + 1*8) / 2 = 5, so within SD = sqrt(5).
# --------------------------------------------------------------------------- #

def _rep_df():
    return pd.DataFrame({"e": ["A", "A", "B", "B", "C"],
                         "v": [10.0, 12.0, 20.0, 24.0, 5.0]})


def test_replicate_variance_pools_by_degrees_of_freedom():
    summary, _ = st.replicate_variance(_rep_df(), var_col="e", value_col="v")
    row = summary.iloc[0]
    assert row["entities_total"] == 3
    assert row["entities_replicated"] == 2      # C is a singleton
    assert row["dof"] == 2                      # (2-1) + (2-1), not the row count
    assert row["pooled_variance"] == pytest.approx(5.0)
    assert row["within_std_dev"] == pytest.approx(np.sqrt(5.0))
    # 95% of replicate pairs differ by less than 2.77 * within SD
    assert row["repeatability_coef"] == pytest.approx(2.77 * np.sqrt(5.0))


def test_replicate_variance_ignores_singletons_when_pooling():
    """A singleton carries 0 degrees of freedom, so it must not move the pooled value."""
    with_c = st.replicate_variance(_rep_df(), var_col="e", value_col="v")[0]
    without_c = st.replicate_variance(_rep_df().query("e != 'C'"),
                                      var_col="e", value_col="v")[0]
    assert with_c["pooled_variance"].iloc[0] == pytest.approx(
        without_c["pooled_variance"].iloc[0])
    assert with_c["entities_total"].iloc[0] == 3
    assert without_c["entities_total"].iloc[0] == 2


def test_replicate_variance_per_entity_table():
    _, per = st.replicate_variance(_rep_df(), var_col="e", value_col="v")
    per = per.set_index("e")
    assert per.loc["A", "n"] == 2
    assert per.loc["A", "mean"] == pytest.approx(11.0)
    assert per.loc["A", "variance"] == pytest.approx(2.0)
    assert per.loc["B", "range"] == pytest.approx(4.0)
    # ddof=1 on a single observation is undefined, which is the honest answer
    assert np.isnan(per.loc["C", "variance"])


def test_replicate_variance_cv_is_nan_when_values_cross_zero():
    """CV is a ratio-scale statistic; it means nothing once the values straddle 0."""
    crosses = pd.DataFrame({"e": ["A", "A", "B", "B"], "v": [-4.0, -2.0, 2.0, 4.0]})
    summary, _ = st.replicate_variance(crosses, var_col="e", value_col="v")
    assert np.isnan(summary["cv"].iloc[0])
    # ... but it is reported for strictly positive values
    assert not np.isnan(
        st.replicate_variance(_rep_df(), var_col="e", value_col="v")[0]["cv"].iloc[0])


def test_replicate_variance_writes_the_per_entity_table(tmp_path):
    pt = tmp_path / "per.csv"
    st.replicate_variance(_rep_df(), var_col="e", value_col="v", file=str(pt))
    written = pd.read_csv(pt)
    assert len(written) == 3                     # 1 row per entity, not the summary
    assert set(written.columns) >= {"e", "n", "mean", "variance"}


def test_group_variance_moderates_toward_the_pooled_variance():
    """variance_mod = ((n-1)*variance + d0*pooled) / ((n-1) + d0); pooled = 5, d0 = 2."""
    per = st.group_variance(_rep_df(), var_col="e", value_col="v").set_index("e")
    assert per.loc["A", "variance_mod"] == pytest.approx((1 * 2 + 2 * 5) / 3)   # 4.0
    assert per.loc["B", "variance_mod"] == pytest.approx((1 * 8 + 2 * 5) / 3)   # 6.0
    assert per.loc["A", "std_dev_mod"] == pytest.approx(np.sqrt(4.0))


def test_group_variance_singleton_falls_back_to_the_pooled_variance():
    """With 0 degrees of freedom of its own, a singleton's moderated variance IS the pooled one."""
    per = st.group_variance(_rep_df(), var_col="e", value_col="v").set_index("e")
    assert per.loc["C", "variance_mod"] == pytest.approx(5.0)
    # its raw variance stays undefined, so the two cannot be confused
    assert np.isnan(per.loc["C", "variance"])


def test_group_variance_leaves_singletons_undefined_not_zero():
    """A group measured once has unknown spread. Zero would rank it as the most precise."""
    per = st.group_variance(_rep_df(), var_col="e", value_col="v").set_index("e")
    for col in ("variance", "std_dev", "range"):
        assert np.isnan(per.loc["C", col]), col


def test_group_variance_ddof_zero_describes_observed_spread():
    per1 = st.group_variance(_rep_df(), var_col="e", value_col="v", ddof=1).set_index("e")
    per0 = st.group_variance(_rep_df(), var_col="e", value_col="v", ddof=0).set_index("e")
    assert per1.loc["A", "variance"] == pytest.approx(2.0)   # ddof=1: /(n-1)
    assert per0.loc["A", "variance"] == pytest.approx(1.0)   # ddof=0: /n


def test_icc_oneway_hand_computed_on_an_unbalanced_design():
    # N=5, k=3, grand mean 14.2
    # SSB = 2(11-14.2)^2 + 2(22-14.2)^2 + 1(5-14.2)^2 = 226.8 -> MSB = 113.4
    # SSW = 1+1+4+4 = 10                                       -> MSW = 10/2 = 5
    # n0  = (5 - (4+4+1)/5) / 2 = 1.6
    # var_between = (113.4 - 5) / 1.6 = 67.75
    out = st.icc_oneway(_rep_df(), var_col="e", value_col="v").iloc[0]
    assert out["observations"] == 5
    assert out["entities"] == 3
    assert out["n0"] == pytest.approx(1.6)
    assert out["var_within"] == pytest.approx(5.0)
    assert out["var_between"] == pytest.approx(67.75)
    assert out["icc_1_1"] == pytest.approx(67.75 / (67.75 + 5.0))


def test_icc_oneway_floors_negative_variance_components_at_zero():
    """MSB < MSW gives a negative between-entity variance, which cannot be real."""
    # Both entities have the same mean, so all the spread is within.
    same = pd.DataFrame({"e": ["A", "A", "B", "B"], "v": [1.0, 3.0, 1.0, 3.0]})
    out = st.icc_oneway(same, var_col="e", value_col="v").iloc[0]
    assert out["var_between"] == 0.0
    assert out["icc_1_1"] == pytest.approx(0.0)


def test_icc_oneway_returns_nan_when_nothing_is_replicated():
    """With N == k there are no within-entity degrees of freedom and the MSW division is
    0/0. The component is unestimable, not an error: the table comes back with NaN in it."""
    singles = pd.DataFrame({"e": ["A", "B", "C"], "v": [1.0, 2.0, 3.0]})
    out = st.icc_oneway(singles, var_col="e", value_col="v").iloc[0]
    assert out["observations"] == 3 and out["entities"] == 3
    assert np.isnan(out["var_within"])
    assert np.isnan(out["var_between"])     # cannot split between from within with neither
    assert np.isnan(out["icc_1_1"])


def test_icc_oneway_reports_what_it_can_with_a_single_entity():
    """k == 1 kills the between-entity contrast but not the within-entity spread, so the
    half that is estimable is still reported."""
    one = pd.DataFrame({"e": ["A", "A", "A"], "v": [1.0, 2.0, 3.0]})
    out = st.icc_oneway(one, var_col="e", value_col="v").iloc[0]
    assert out["var_within"] == pytest.approx(1.0)   # SSW = 2 over N-k = 2
    assert np.isnan(out["var_between"])
    assert np.isnan(out["n0"])
    assert np.isnan(out["icc_1_1"])


def test_shrink_estimates_hand_computed():
    # var_between = 67.75, var_within = 5, grand mean 14.2 (see the ICC test)
    out = st.shrink_estimates(_rep_df(), var_col="e", value_col="v").set_index("e")
    grand = 14.2
    k_a = 67.75 / (67.75 + 5.0 / 2)      # n = 2
    k_c = 67.75 / (67.75 + 5.0 / 1)      # n = 1
    assert out.loc["A", "shrink_factor"] == pytest.approx(k_a)
    assert out.loc["A", "shrunk"] == pytest.approx(grand + k_a * (11.0 - grand))
    assert out.loc["C", "shrink_factor"] == pytest.approx(k_c)
    assert out.loc["C", "shrunk"] == pytest.approx(grand + k_c * (5.0 - grand))


def test_shrink_estimates_never_moves_past_the_grand_mean():
    """The whole point of shrinkage: the estimate lands between the group mean and the
    grand mean, never beyond either."""
    out = st.shrink_estimates(_rep_df(), var_col="e", value_col="v")
    grand = _rep_df()["v"].mean()
    for _, r in out.iterrows():
        lo, hi = sorted((r["mean"], grand))
        assert lo - 1e-9 <= r["shrunk"] <= hi + 1e-9
        assert abs(r["shrunk"] - grand) <= abs(r["mean"] - grand) + 1e-9


def test_shrink_estimates_shrinks_thin_groups_harder():
    """A group measured once is pulled further toward the grand mean than one measured twice."""
    out = st.shrink_estimates(_rep_df(), var_col="e", value_col="v").set_index("e")
    assert out.loc["C", "shrink_factor"] < out.loc["A", "shrink_factor"]
    assert out.loc["A", "n"] == 2 and out.loc["C", "n"] == 1


def test_shrink_estimates_collapses_to_the_grand_mean_without_between_variance():
    """If entities do not differ, every estimate is the grand mean and nothing is ranked."""
    same = pd.DataFrame({"e": ["A", "A", "B", "B"], "v": [1.0, 3.0, 1.0, 3.0]})
    out = st.shrink_estimates(same, var_col="e", value_col="v")
    assert (out["shrink_factor"] == 0.0).all()
    assert out["shrunk"].apply(lambda v: v == pytest.approx(2.0)).all()


def test_shrink_estimates_gives_a_singleton_an_error_bar():
    """`se` comes from the pooled within-entity noise, so a group with no replicates of
    its own still gets one -- which its own 0 degrees of freedom could never supply."""
    out = st.shrink_estimates(_rep_df(), var_col="e", value_col="v").set_index("e")
    assert out.loc["C", "se"] == pytest.approx(np.sqrt(5.0 / 1))
    assert out.loc["A", "se"] == pytest.approx(np.sqrt(5.0 / 2))
    assert out.loc["C", "ci_upper"] > out.loc["C", "ci_lower"]


def test_shrink_estimates_survives_an_unreplicated_table():
    """Nothing is measured twice, so there is no noise estimate and no shrinkage -- but the
    raw means are still well defined and still come back."""
    singles = pd.DataFrame({"e": ["A", "B", "C"], "v": [1.0, 2.0, 3.0]})
    out = st.shrink_estimates(singles, var_col="e", value_col="v").set_index("e")
    assert list(out["mean"]) == [1.0, 2.0, 3.0]
    assert out["se"].isna().all()
    assert out["shrink_factor"].isna().all()
    assert out["shrunk"].isna().all()


def test_shrink_estimates_does_not_read_unestimable_as_no_difference():
    """The distinction that matters: shrink_factor 0 means the entities genuinely do not
    differ, so every estimate IS the grand mean. NaN means nobody can tell. Collapsing an
    unreplicated table onto its grand mean would be the loudest claim from the least data."""
    singles = pd.DataFrame({"e": ["A", "B", "C"], "v": [1.0, 2.0, 3.0]})
    unestimable = st.shrink_estimates(singles, var_col="e", value_col="v")
    assert not (unestimable["shrink_factor"] == 0.0).any()

    # ... whereas replicated entities that really do agree give 0 and the grand mean
    agree = pd.DataFrame({"e": ["A", "A", "B", "B"], "v": [1.0, 3.0, 1.0, 3.0]})
    estimated = st.shrink_estimates(agree, var_col="e", value_col="v")
    assert (estimated["shrink_factor"] == 0.0).all()
    assert estimated["shrunk"].apply(lambda v: v == pytest.approx(2.0)).all()


def test_shrink_estimates_keeps_the_error_bar_it_can_still_compute():
    """One entity measured 3 times: the within-entity noise is estimable even though the
    between-entity variance is not, so `se` survives while the shrinkage does not."""
    one = pd.DataFrame({"e": ["A", "A", "A"], "v": [1.0, 2.0, 3.0]})
    out = st.shrink_estimates(one, var_col="e", value_col="v").iloc[0]
    assert out["se"] == pytest.approx(np.sqrt(1.0 / 3))
    assert out["ci_upper"] > out["ci_lower"]
    assert np.isnan(out["shrink_factor"])
    assert np.isnan(out["shrunk"])


# --------------------------------------------------------------------------- #
# replication_bias()
# --------------------------------------------------------------------------- #

def test_replication_bias_separates_singletons_from_replicated():
    summary, _ = st.replication_bias(_rep_df(), var_col="e", value_col="v")
    row = summary.iloc[0]
    assert row["n_singleton"] == 1          # C
    assert row["n_replicated"] == 2         # A, B
    assert row["mean_singleton"] == pytest.approx(5.0)
    assert row["mean_replicated"] == pytest.approx((11.0 + 22.0) / 2)


def test_replication_bias_f_test_only_with_two_replicate_strata():
    """The F-test compares exactly 2 strata; with every group at n=2 there is only 1."""
    one_stratum = pd.DataFrame({"e": ["A", "A", "B", "B"], "v": [10.0, 12.0, 20.0, 24.0]})
    summary, by_n = st.replication_bias(one_stratum, var_col="e", value_col="v")
    assert list(by_n["n"]) == [2]
    assert np.isnan(summary["f_stat"].iloc[0])

    two_strata = pd.DataFrame({"e": ["A", "A", "B", "B", "B"],
                               "v": [10.0, 12.0, 20.0, 24.0, 22.0]})
    summary2, by_n2 = st.replication_bias(two_strata, var_col="e", value_col="v")
    assert sorted(by_n2["n"]) == [2, 3]
    assert summary2["f_stat"].iloc[0] >= 1.0        # larger variance over smaller


# --------------------------------------------------------------------------- #
# compare_designs()
#
# E1 carries 2 designs, d1 deep and d2 shallow; E2 carries d3 alone. Counts are the
# same in both samples of a condition, so the reads per design are exactly 2x each.
# --------------------------------------------------------------------------- #

def _designs_df():
    counts = {("ctrl", "d1"): 90, ("ctrl", "d2"): 10, ("ctrl", "d3"): 40,
              ("treat", "d1"): 180, ("treat", "d2"): 20, ("treat", "d3"): 40}
    group = {"d1": "E1", "d2": "E1", "d3": "E2"}
    rows = []
    for cond, samples in [("ctrl", ["s1", "s2"]), ("treat", ["s3", "s4"])]:
        for s in samples:
            for d, g in group.items():
                rows.append({"sample": s, "cond": cond, "design": d,
                             "edit": g, "count": counts[(cond, d)]})
    return pd.DataFrame(rows)


def _designs_out(**kw):
    return st.compare_designs(_designs_df(), sample="sample", cond="cond",
                              cond_comp="ctrl", var="design", group="edit",
                              count="count", **kw)


def test_compare_designs_returns_the_three_levels_and_a_summary():
    out = _designs_out()
    assert set(out) == {"unit", "pooled", "mean", "summary"}
    assert len(out["unit"]) == 3        # 1 row per design
    assert len(out["pooled"]) == 2      # 1 row per entity
    assert len(out["mean"]) == 2
    assert list(out["summary"]["level"]) == ["unit", "pooled"]


def test_compare_designs_counts_reads_at_both_levels():
    out = _designs_out()
    unit = out["unit"].set_index("design")
    assert unit.loc["d1", "reads"] == 540       # (90 + 180) * 2 samples
    assert unit.loc["d2", "reads"] == 60
    pooled = out["pooled"].set_index("edit")
    assert pooled.loc["E1", "reads"] == 600     # d1 + d2
    assert pooled.loc["E2", "reads"] == 160


def test_compare_designs_read_floor_flags_rather_than_drops():
    """A shallow design stays in the table with enough_reads False, so nothing vanishes."""
    out = _designs_out(min_count=100)
    unit = out["unit"].set_index("design")
    assert unit.loc["d2", "enough_reads"] == False      # 60 reads
    assert unit.loc["d1", "enough_reads"] == True       # 540
    assert len(out["unit"]) == 3                        # still all 3 designs
    # pooling d2 in with d1 lifts E1 over the floor
    assert out["pooled"].set_index("edit").loc["E1", "enough_reads"] == True
    assert int(out["summary"].set_index("level").loc["unit", "n_below_min_count"]) == 1
    assert int(out["summary"].set_index("level").loc["pooled", "n_below_min_count"]) == 0


def test_compare_designs_top_design_share_exposes_a_lone_deep_design():
    """E1 looks like 2 designs but d1 holds 540 of its 600 reads, so pooling bought little."""
    pooled = _designs_out()["pooled"].set_index("edit")
    assert pooled.loc["E1", "top_design_share"] == pytest.approx(540 / 600)
    assert pooled.loc["E1", "n_design"] == 2
    # a lone design trivially holds all of its entity's reads
    assert pooled.loc["E2", "top_design_share"] == pytest.approx(1.0)
    assert pooled.loc["E2", "n_design"] == 1


def test_compare_designs_summary_share_excludes_single_design_entities():
    """Including E2's trivial 1.0 would drag the median up and say nothing; the summary
    reports 0.9 (E1 alone), not the median of 0.9 and 1.0."""
    summary = _designs_out()["summary"]
    assert summary["median_top_design_share"].iloc[0] == pytest.approx(0.9)


def test_compare_designs_mean_level_has_no_sd_for_a_lone_design():
    mean = _designs_out()["mean"].set_index("edit")
    assert mean.loc["E1", "n_design"] == 2
    assert not np.isnan(mean.loc["E1", "log2FC_sd"])
    assert mean.loc["E2", "n_design"] == 1
    assert np.isnan(mean.loc["E2", "log2FC_sd"])        # SD of 1 value is undefined


def _lopsided_df():
    """E1's 2 designs disagree and differ 250-fold in depth: d1 is deep and up, d2 is a
    4-read design that is down. E2 is a flat single-design entity."""
    counts = {("ctrl", "d1"): 1000, ("treat", "d1"): 2000,
              ("ctrl", "d2"): 4,    ("treat", "d2"): 2,
              ("ctrl", "d3"): 500,  ("treat", "d3"): 500}
    group = {"d1": "E1", "d2": "E1", "d3": "E2"}
    rows = []
    for cond, samples in [("ctrl", ["s1", "s2"]), ("treat", ["s3", "s4"])]:
        for s in samples:
            for d, g in group.items():
                rows.append({"sample": s, "cond": cond, "design": d,
                             "edit": g, "count": counts[(cond, d)]})
    return pd.DataFrame(rows)


def test_compare_designs_pools_by_summing_counts():
    """Pooling adds an entity's designs together. Averaging them instead would leave every
    fold change untouched, so the counts themselves are what pins this down."""
    out = st.compare_designs(_lopsided_df(), sample="sample", cond="cond", cond_comp="ctrl",
                             var="design", group="edit", count="count")
    e1 = out["pooled"].set_index("edit").loc["E1"]
    assert list(e1["count_list"]) == [2002, 2002]           # 2000 + 2, per sample
    assert list(e1["count_list_ctrl"]) == [1004, 1004]      # 1000 + 4


def test_compare_designs_pooled_is_depth_weighted_but_mean_is_not():
    """The reason 'pooled' is the recommended level and 'mean' is only a diagnostic: a
    4-read design is enough to drag the simple mean across zero, while pooling lets the
    1,000-read design carry the entity."""
    out = st.compare_designs(_lopsided_df(), sample="sample", cond="cond", cond_comp="ctrl",
                             var="design", group="edit", count="count")
    unit = out["unit"].set_index("design")["log2(FC)"]
    pooled = out["pooled"].set_index("edit").loc["E1", "log2(FC)"]
    mean = out["mean"].set_index("edit").loc["E1", "log2FC_mean"]

    assert unit["d1"] > 0 and unit["d2"] < 0            # the designs disagree
    # pooled lands on the deep design, not between the two
    assert pooled == pytest.approx(unit["d1"], abs=0.05)
    # the simple mean ends up on the wrong side of zero
    assert mean < 0 < pooled
    # and the SD across designs is the flag that says so
    assert out["mean"].set_index("edit").loc["E1", "log2FC_sd"] > 1.0


def test_compare_designs_missing_column_raises():
    df = _designs_df().drop(columns=["edit"])
    with pytest.raises(ValueError):
        st.compare_designs(df, sample="sample", cond="cond", cond_comp="ctrl",
                           var="design", group="edit", count="count")


def test_compare_designs_writes_all_four_tables(tmp_path):
    _designs_out(dir=str(tmp_path), file_prefix="x_")
    for name in ("unit", "pooled", "mean", "summary"):
        pt = tmp_path / f"x_{name}.csv"
        assert pt.exists(), name
        assert len(pd.read_csv(pt)) > 0


# --------------------------------------------------------------------------- #
# odds_ratio()
# --------------------------------------------------------------------------- #

def test_odds_ratio_matches_fisher_exact_manual():
    # Simple 2-condition, 2-variable (mut vs WT) table.
    df = pd.DataFrame({
        "cond": ["ctrl", "ctrl", "treat", "treat"],
        "var": ["WT", "mut", "WT", "mut"],
        "count": [100, 10, 80, 40],
    })
    out = st.odds_ratio(df, cond="cond", cond_comp="ctrl", var="var", var_comp="WT",
                         count="count", pseudocount=1)
    row = out[out["var"] == "mut"].iloc[0]

    pc = 1
    table = [[40 + pc, 80 + pc], [10 + pc, 100 + pc]]
    expected_or, expected_p = fisher_exact(table)
    assert row["fisher_exact_odds_ratio"] == pytest.approx(expected_or)
    assert row["fisher_exact_pval"] == pytest.approx(expected_p)
    assert row["log2_fisher_exact_odds_ratio"] == pytest.approx(np.log2(expected_or))


def test_odds_ratio_missing_var_comp_raises():
    df = pd.DataFrame({
        "cond": ["ctrl", "treat"],
        "var": ["mut", "mut"],
        "count": [10, 20],
    })
    with pytest.raises(ValueError):
        st.odds_ratio(df, cond="cond", cond_comp="ctrl", var="var", var_comp="WT", count="count")


# --------------------------------------------------------------------------- #
# zscore()
# --------------------------------------------------------------------------- #

def test_zscore_manual_computation():
    df = pd.DataFrame({
        "cond": ["a", "a", "a", "a", "b", "b", "b", "b"],
        "kind": ["base", "base", "other", "other", "base", "base", "other", "other"],
        "val": [1.0, 3.0, 5.0, 7.0, 10.0, 20.0, 30.0, 40.0],
    })
    out = st.zscore(df, val="val", cond_col="cond", var_col="kind", var="base")

    base_a = df[(df.cond == "a") & (df.kind == "base")]["val"]
    mu_a, sigma_a = base_a.mean(), base_a.std(ddof=1)
    expected_a_other = (5.0 - mu_a) / sigma_a
    got_a_other = out[(out.cond == "a") & (out.kind == "other")]["val_z"].iloc[0]
    assert got_a_other == pytest.approx(expected_a_other)

    base_b = df[(df.cond == "b") & (df.kind == "base")]["val"]
    mu_b, sigma_b = base_b.mean(), base_b.std(ddof=1)
    expected_b_other = (30.0 - mu_b) / sigma_b
    got_b_other = out[(out.cond == "b") & (out.kind == "other")]["val_z"].iloc[0]
    assert got_b_other == pytest.approx(expected_b_other)


def test_zscore_no_baseline_rows_gives_nan():
    df = pd.DataFrame({
        "cond": ["a", "a"],
        "kind": ["other", "other"],
        "val": [1.0, 2.0],
    })
    out = st.zscore(df, val="val", cond_col="cond", var_col="kind", var="base")
    assert out["val_z"].isna().all()


def test_zscore_missing_columns_raises_keyerror():
    df = pd.DataFrame({"cond": ["a"], "val": [1.0]})
    with pytest.raises(KeyError):
        st.zscore(df, val="val", cond_col="cond", var_col="missing_col", var="base")


def test_zscore_custom_out_col_and_save(tmp_path):
    df = pd.DataFrame({
        "cond": ["a", "a"],
        "kind": ["base", "other"],
        "val": [1.0, 3.0],
    })
    out = st.zscore(df, val="val", cond_col="cond", var_col="kind", var="base",
                     out_col="z_custom", file=str(tmp_path / "z.csv"))
    assert "z_custom" in out.columns
    assert (tmp_path / "z.csv").exists()


# --------------------------------------------------------------------------- #
# gmean()
# --------------------------------------------------------------------------- #

def test_gmean_hand_computed():
    # exp(mean(log([1, 10, 100]))) = 10
    assert st.gmean([1, 10, 100]) == pytest.approx(10.0)
    assert st.gmean(pd.Series([2.0, 8.0])) == pytest.approx(4.0)


def test_gmean_drops_non_positive_and_reports(capsys):
    """The geometric mean is only defined over x > 0, so the count left out has to be visible."""
    assert st.gmean([1, 10, 100, 0, -5, np.nan]) == pytest.approx(10.0)
    out = capsys.readouterr().out
    assert 'dropped 3 of 6' in out


def test_gmean_quiet_when_asked(capsys):
    st.gmean([1, 0], warn=False)
    assert capsys.readouterr().out == ''


def test_gmean_all_non_positive_is_nan(capsys):
    assert np.isnan(st.gmean([0, -1, -2]))
    assert 'no positive values' in capsys.readouterr().out


def test_gmean_empty_is_nan():
    assert np.isnan(st.gmean([], warn=False))


def test_group_stats_gmean_and_count(capsys):
    """group_stats() carries gmean, with gmean_n showing how many events it used."""
    df = pd.DataFrame({'Line': ['A'] * 3 + ['B'] * 3,
                       'PE-A': [1.0, 10.0, 100.0, 2.0, 8.0, -1.0]})
    out = st.group_stats(df=df, group='Line', value_cols=['PE-A'],
                         stats=['count', 'gmean', 'gmean_n'], dedupe=True)
    out = out.set_index('Line')
    assert out.loc['A', 'gmean_PE-A'] == pytest.approx(10.0)
    assert out.loc['B', 'gmean_PE-A'] == pytest.approx(4.0)
    assert out.loc['A', 'count_PE-A'] == 3 and out.loc['A', 'gmean_n_PE-A'] == 3
    # count - gmean_n is the number the geometric mean left out.
    assert out.loc['B', 'count_PE-A'] == 3 and out.loc['B', 'gmean_n_PE-A'] == 2
    assert capsys.readouterr().out == ''  # Quiet per group
