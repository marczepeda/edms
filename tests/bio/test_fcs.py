"""
Tests for edms.bio.fcs

Covers fcs_read(), the counterpart to fcs_write(): the FCS 3.x layout it parses (HEADER
offsets, the TEXT delimiter, $DATATYPE and $PnB), the keywords it hands back, and the files
it refuses rather than reading wrongly.

Covers fcs_summary() and fcs_glitch(), the per-well QC pass: the table one folder of exports
reduces to, and the FSC/SSC trigger glitch it flags there -- inflated scatter together with a
collapsed event count, judged against the other wells of the same group rather than against
a threshold in instrument units.

Covers the gating viewer's Python half: the manifest a run reduces to (a specimen per
folder, a sample per file, in human order), the gate files it reads, the rule that spreads
a list of gates over the samples ('normal_bubble' off fcs_glitch(), or round-robin per
specimen or per sample), and the local server that hands the page its files and takes back
what it saves -- including what it refuses to serve or write.

Covers reading a NovoExpress .nct template: the gates it holds and the plots they are drawn
on, and the three of them the viewer opens with. The two halves meet at the stain, since
NovoExpress names a detector by laser and position (RL1-H) while its FCS export names it by
emission wavelength (R660-H); the templates here are built by novo_template in conftest.py.

Covers offset_summary(), the half-offset distribution + statistic + % difference figure:
- the panel arithmetic it owns (how many statistic panels a stat/ref combination asks for,
  and the figure size that keeps every distribution panel the same width as the grid grows)
- the axis names it fills in (gMFI for a geometric mean of a log scaled channel; the
  '% diff. vs <ref>' label for one reference versus several)
- flooring non-positive events before a log scale, and leaving them alone on a linear one
- the caller-owns-the-figure contract it inherits from plot.dist()

The expected figure sizes are the hand-tuned sizes from the figures this function was
factored out of: a 2 facet column figure is 13 x 7 inches with no statistic panel,
19.5 x 7 with one and 26 x 7 with two.
"""
import base64
import json
import os
import http.server as server
import socketserver
import threading
import urllib.error
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd
import pytest
import matplotlib.pyplot as plt

from conftest import TEMPLATE_GATES
from edms.bio import fcs


@pytest.fixture
def events():
    """3 replicates x 3 samples x 2 cell lines of a lognormal channel."""
    rng = np.random.default_rng(0)
    frames = [
        pd.DataFrame({'PE-A': 10 ** rng.normal(mu, 0.25, 200), 'Line': line,
                      'Sample': sample, 'Replicate': rep})
        for line in ('A', 'B')
        for sample, mu in (('ctrl', 4.0), ('s1', 4.3), ('s2', 4.6))
        for rep in '123'
    ]
    return pd.concat(frames, ignore_index=True)


def _summary(events, **kwargs):
    kwargs.setdefault('facetx', 'Line')
    fig, axes = fcs.offset_summary(df=events, x='PE-A', cols='Sample',
                                   cols_order=['ctrl', 's1', 's2'], reps='Replicate',
                                   show=False, **kwargs)
    return fig, axes


# --------------------------------------------------------------------------- #
# Panel arithmetic
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize('kwargs, panels_per_facet, figsize', [
    (dict(stat=None), 1, (13.0, 7.0)),            # distribution only
    (dict(), 2, (19.5, 7.0)),                     # + the statistic
    (dict(ref='ctrl'), 3, (26.0, 7.0)),           # + the % difference
])
def test_panel_count_and_figsize_per_stat_combination(events, kwargs, panels_per_facet, figsize):
    fig, axes = _summary(events, **kwargs)
    assert len(fig.axes) == panels_per_facet * 2  # 2 facet columns
    assert axes.shape == (1, 2)                   # dist() hands back the distribution panels
    assert tuple(fig.get_size_inches()) == figsize
    plt.close(fig)


def test_ref_turns_the_statistic_panel_on_by_itself(events):
    """A % difference is of a statistic, so ref alone still buys both panels."""
    fig, _ = _summary(events, stat=None, ref='ctrl')
    assert len(fig.axes) == 3 * 2
    assert tuple(fig.get_size_inches()) == (26.0, 7.0)
    plt.close(fig)


def test_facety_grows_the_figure_down_instead_of_across(events):
    fig, axes = _summary(events, ref='ctrl', facetx=None, facety='Line')
    assert axes.shape == (2, 1)
    assert tuple(fig.get_size_inches()) == (13.0, 14.0)  # 1 column of panels, 2 rows
    plt.close(fig)


def test_stat_width_widens_only_the_statistic_panels(events):
    """The distribution panel keeps its width; a wider statistic panel grows the figure."""
    fig, _ = _summary(events, ref='ctrl', stat_width=1.0)
    assert tuple(fig.get_size_inches()) == (6.5 * 3 * 2, 7.0)
    plt.close(fig)


def test_panel_sets_the_distribution_panel_size(events):
    fig, _ = _summary(events, ref='ctrl', panel=(4.0, 5.0))
    assert tuple(fig.get_size_inches()) == (4.0 * 2 * 2, 5.0)
    plt.close(fig)


# --------------------------------------------------------------------------- #
# Axis names
# --------------------------------------------------------------------------- #
def test_log_geometric_mean_panel_is_labeled_gMFI(events):
    fig, _ = _summary(events, ref='ctrl')
    assert [ax.get_xlabel() for ax in fig.axes[:3]] == ['PE-A', 'gMFI', '% diff. vs ctrl']
    plt.close(fig)


def test_linear_scale_does_not_claim_a_gMFI(events):
    """gMFI is a geometric mean of a log scaled channel; an arithmetic mean is not one."""
    fig, _ = _summary(events, ref='ctrl', x_axis_scale='linear')
    assert fig.axes[1].get_xlabel().lower() == 'mean'
    plt.close(fig)


def test_several_references_are_named_as_a_group(events):
    fig, _ = _summary(events, ref=['ctrl', 's1'])
    assert fig.axes[2].get_xlabel() == '% diff. vs references'
    plt.close(fig)


def test_axis_names_can_be_overridden(events):
    fig, _ = _summary(events, ref='ctrl', stat_axis='gMFI (PE)',
                      ref_axis='% diff. vs controls', x_axis='APC- (Singlet) PE-A')
    assert [ax.get_xlabel() for ax in fig.axes[:3]] == [
        'APC- (Singlet) PE-A', 'gMFI (PE)', '% diff. vs controls']
    plt.close(fig)


# --------------------------------------------------------------------------- #
# Flooring
# --------------------------------------------------------------------------- #
def test_non_positive_events_are_floored_not_dropped(events, capsys):
    """A compensated channel holds negatives; dropping them would thin the lowest baselines."""
    events.loc[events.index[:5], 'PE-A'] = -3.0
    before = len(events)
    fig, _ = _summary(events, ref='ctrl', floor=1)
    assert 'Floored 5' in capsys.readouterr().out
    assert len(events) == before          # the caller's frame is untouched
    assert (events['PE-A'] < 0).sum() == 5
    plt.close(fig)


def test_linear_scale_leaves_negative_events_alone(events, capsys):
    events.loc[events.index[:5], 'PE-A'] = -3.0
    fig, _ = _summary(events, x_axis_scale='linear', floor=1)
    assert 'Floored' not in capsys.readouterr().out
    plt.close(fig)


def test_floor_none_skips_flooring(events, capsys):
    """Opting out hands the negatives to log10, which is the footgun floor exists for."""
    events.loc[events.index[:5], 'PE-A'] = -3.0
    with pytest.warns(RuntimeWarning, match='invalid value encountered in log10'):
        fig, _ = _summary(events, floor=None)
    assert 'Floored' not in capsys.readouterr().out
    plt.close(fig)


# --------------------------------------------------------------------------- #
# Figure ownership & validation
# --------------------------------------------------------------------------- #
def test_owning_the_figure_writes_the_file(events, tmp_path):
    out = tmp_path / 'summary.png'
    fig, _ = _summary(events, ref='ctrl', file=str(out))
    assert out.exists() and out.stat().st_size > 0
    plt.close(fig)


def test_a_supplied_figure_is_drawn_into_and_left_to_the_caller(events, tmp_path):
    """Matching plot.dist(): a caller-supplied figure is not sized, laid out or saved here."""
    out = tmp_path / 'not_written.png'
    fig = plt.figure(figsize=(3, 2))
    returned, _ = _summary(events, ref='ctrl', fig=fig, file=str(out), panel=(99, 99))
    assert returned is fig
    assert tuple(fig.get_size_inches()) == (3.0, 2.0)  # panel ignored
    assert len(fig.axes) == 6                          # but the panels were drawn
    assert not out.exists()
    plt.close(fig)


def test_unknown_cols_column_is_rejected_by_name(events):
    with pytest.raises(ValueError, match="cols 'Nope' is not a column"):
        fcs.offset_summary(df=events, x='PE-A', cols='Nope', show=False)


# --------------------------------------------------------------------------- #
# Metric panels
# --------------------------------------------------------------------------- #
@pytest.fixture
def measures():
    """1 row per sample & replicate of 2 per-sample metrics on very different scales."""
    return pd.DataFrame([
        {'Line': line, 'Sample': sample, 'Replicate': rep,
         'Edit %': edit + i, 'Cut %': (edit + i) / 25}
        for line in ('A', 'B')
        for sample, edit in (('ctrl', 0.4), ('s1', 31.0), ('s2', 62.0))
        for i, rep in enumerate('123')
    ])


def _rows(fig):
    """Visible panels grouped into facet rows, each ordered left to right."""
    rows = {}
    for ax in fig.axes:
        if ax.get_visible():
            rows.setdefault(round(ax.get_position().y0, 6), []).append(ax)
    return [sorted(axs, key=lambda ax: ax.get_position().x0)
            for _, axs in sorted(rows.items(), reverse=True)]


def test_metric_panels_are_added_after_the_statistic_panels(events, measures):
    fig, _ = _summary(events, ref='ctrl', metrics=['Edit %', 'Cut %'], metrics_df=measures)
    assert len(fig.axes) == 5 * 2                                  # 2 facet columns of 5 panels
    assert tuple(fig.get_size_inches()) == (6.5 * (1 + 0.5 * 4) * 2, 7.0)
    first, second = _rows(fig)[0][:5], _rows(fig)[0][5:]
    assert [ax.get_xlabel() for ax in first] == ['PE-A', 'gMFI', '% diff. vs ctrl', 'Edit %', 'Cut %']
    assert [ax.get_xlabel() for ax in second] == [ax.get_xlabel() for ax in first]
    plt.close(fig)


def test_each_metric_autoscales_over_its_own_zero_anchored_window(events, measures):
    """2 metrics on 1 scale would hide whichever is smaller, & a bar has to start at the axis."""
    fig, _ = _summary(events, ref='ctrl', metrics=['Edit %', 'Cut %'], metrics_df=measures)
    edit, cut = _rows(fig)[0][3], _rows(fig)[0][4]
    assert edit.get_xlim() == (0, 65)   # 64 at the top of the error bar, rounded to a 5 tick
    assert cut.get_xlim() == (0, 3)     # 2.56, rounded to a 0.5 tick
    assert _rows(fig)[0][8].get_xlim() == edit.get_xlim()  # & the same window in the other facet
    plt.close(fig)


def test_metric_window_can_be_set_outright(events, measures):
    fig, _ = _summary(events, ref='ctrl', metrics_df=measures,
                      metrics=[{'x': 'Edit %', 'dims': (0, 100)}])
    assert _rows(fig)[0][3].get_xlim() == (0, 100)
    plt.close(fig)


def test_metric_spec_forms_agree(events, measures):
    """A column name, a (column, axis) pair & a dictionary are the same panel."""
    for spec, axis in [('Edit %', 'Edit %'), (('Edit %', 'Editing (%)'), 'Editing (%)'),
                       ({'x': 'Edit %', 'axis': 'Editing (%)'}, 'Editing (%)')]:
        fig, _ = _summary(events, ref='ctrl', metrics=[spec], metrics_df=measures)
        panel = _rows(fig)[0][3]
        assert panel.get_xlabel() == axis
        assert panel.get_xlim() == (0, 65)
        plt.close(fig)


def test_only_the_bottom_facet_row_names_the_metric_axis(events, measures):
    fig, _ = _summary(events, ref='ctrl', facetx=None, facety='Line',
                      metrics=['Edit %'], metrics_df=measures)
    top, bottom = _rows(fig)
    assert top[3].get_xlabel() == ''
    assert bottom[3].get_xlabel() == 'Edit %'
    # dist() shares x down each column, so the tick labels are the bottom row's; the metric panel
    # is outside that grid & follows whatever its distribution panel does.
    def labeled(ax):
        return bool(ax.xaxis.get_tick_params(which='major').get('labelbottom', True))
    assert [labeled(top[3]), labeled(bottom[3])] == [labeled(top[0]), labeled(bottom[0])]
    assert [labeled(top[3]), labeled(bottom[3])] == [False, True]
    plt.close(fig)


def test_metric_panel_shares_the_distribution_panel_baselines(events, measures):
    """The marks sit on the ridges they belong to, so a row reads across the whole figure."""
    fig, _ = _summary(events, ref='ctrl', metrics=['Edit %'], metrics_df=measures)
    dist_ax, metric_ax = _rows(fig)[0][0], _rows(fig)[0][3]
    assert metric_ax.get_ylim() == dist_ax.get_ylim()
    assert len(metric_ax.patches) == 3  # 1 bar per baseline
    assert sorted(round(patch.get_y() + patch.get_height() / 2, 6) for patch in metric_ax.patches) == [
        0.125, 0.625, 1.125]  # (n-1-k) * 0.5 spacing, raised by 0.25 of it
    plt.close(fig)


def test_a_baseline_the_metric_has_nothing_for_is_marked(events, measures):
    """A blank would read as 0, which is a measurement rather than a missing one."""
    fig, _ = _summary(events, ref='ctrl', metrics=['Edit %'],
                      metrics_df=measures[~((measures['Line'] == 'A') & (measures['Sample'] == 's2'))])
    missing, drawn = _rows(fig)[0][3], _rows(fig)[0][7]
    assert [text.get_text() for text in missing.texts] == ['n.d.']
    assert len(missing.patches) == 2 and len(drawn.patches) == 3
    plt.close(fig)


def test_metric_width_widens_only_that_panel(events, measures):
    fig, _ = _summary(events, ref='ctrl', metrics_df=measures,
                      metrics=[{'x': 'Edit %', 'width': 1.0}])
    assert tuple(fig.get_size_inches()) == (6.5 * (1 + 0.5 + 0.5 + 1.0) * 2, 7.0)
    plt.close(fig)


def test_every_panel_lands_on_one_grid(events, measures):
    """tight_layout cannot see the added panels, so margins & gaps place all of them in inches."""
    fig, _ = _summary(events, ref='ctrl', facetx=None, facety='Line',
                      metrics=['Edit %', 'Cut %'], metrics_df=measures)
    width, height = fig.get_size_inches()
    rows = _rows(fig)
    assert [len(row) for row in rows] == [5, 5]
    for row in rows:
        assert len({round(ax.get_position().y0, 6) for ax in row}) == 1       # 1 baseline per row
        assert len({round(ax.get_position().height, 6) for ax in row}) == 1
        for left, right in zip(row, row[1:]):                                 # no overlap, 1 gap
            assert round((right.get_position().x0 - left.get_position().x1) * width, 6) == 0.29
    assert round(rows[0][0].get_position().x0 * width, 6) == 2.2              # the left margin
    assert round((1 - rows[0][-1].get_position().x1) * width, 6) == 0.13
    assert round((rows[0][0].get_position().y0 - rows[1][0].get_position().y1) * height, 6) == 0.75
    plt.close(fig)


def test_metrics_are_drawn_into_a_supplied_figure_but_not_saved(events, measures, tmp_path):
    out = tmp_path / 'not_written.png'
    fig = plt.figure(figsize=(12, 6))
    returned, _ = _summary(events, ref='ctrl', metrics=['Edit %'], metrics_df=measures,
                           fig=fig, file=str(out))
    assert returned is fig
    assert len(fig.axes) == 4 * 2
    assert tuple(fig.get_size_inches()) == (12.0, 6.0)
    assert not out.exists()
    plt.close(fig)


@pytest.mark.parametrize('metrics, kwargs, match', [
    (['Nope'], {}, "Metric panel x 'Nope' is not a column"),
    ([{'x': 'Edit %', 'colour': 'red'}], {}, r"Invalid metric panel setting\(s\) \['colour'\]"),
    ([('Edit %', 'Editing (%)', 'extra')], {}, 'Invalid metric panel'),
    ([42], {}, 'Invalid metric panel'),
    (['Edit %'], {'metrics_df': None}, "has no dataframe"),
])
def test_metric_specs_are_checked(events, measures, metrics, kwargs, match):
    kwargs = {'metrics_df': measures, **kwargs}
    with pytest.raises(ValueError, match=match):
        _summary(events, metrics=metrics, **kwargs)


def test_metric_dataframe_must_carry_the_baselines_and_facets(events, measures):
    with pytest.raises(ValueError, match=r"is missing column\(s\) \['Line'\]"):
        _summary(events, metrics=['Edit %'], metrics_df=measures.drop(columns='Line'))


def test_metric_dims_round_out_to_a_readable_tick():
    """_metric_dims() keeps 0 in view & rounds to a half decade, on either side of it."""
    def stats(*values, reps=()):
        return {(0, 0): {str(i): {'center': value, 'lower': None, 'upper': None,
                                  'reps': {str(k): rep for k, rep in enumerate(reps)}}
                         for i, value in enumerate(values)}}
    assert fcs._metric_dims(stats(79.7)) == (0, 80)
    # A swarm draws every replicate, so one outside its own error bar still has to fit
    assert fcs._metric_dims(stats(5.1, reps=(5.1, 5.6))) == (0, 6)
    assert fcs._metric_dims(stats(5.1)) == (0, 5.5)
    assert fcs._metric_dims(stats(-12.0, 4.0)) == (-15, 5)
    assert fcs._metric_dims(stats(0.0)) == (0, 1)        # nothing to scale over
    assert fcs._metric_dims(stats(240.0, 3e4), scale='log') == (100, 1e5)  # whole decades


# --------------------------------------------------------------------------- #
# spillover() & compensate()
# --------------------------------------------------------------------------- #

def _spillover_keyword(detectors, matrix):
    """Build a $SPILLOVER value the way FCS3.1 3.3.3 writes it: n, names, then row-major values."""
    flat = [f'{value:g}' for row in matrix for value in row]
    return ','.join([str(len(detectors))] + list(detectors) + flat)


@pytest.fixture
def spill_events():
    """2 detectors that spill into each other, plus columns compensation must not touch."""
    matrix = [[1.0, 0.2], [0.1, 1.0]]
    true = np.array([[100.0, 0.0], [0.0, 100.0], [50.0, 50.0]])
    observed = true @ np.array(matrix)      # Detectors read S x the true signal
    df = pd.DataFrame({'B530-A': observed[:, 0], 'Y586-A': observed[:, 1],
                       'FSC-A': [1.0, 2.0, 3.0], 'Time': [10, 20, 30]})
    df.attrs['fcs'] = {'$SPILLOVER': _spillover_keyword(['B530-A', 'Y586-A'], matrix),
                       '$TOT': '3'}
    return df, true


def test_spillover_parses_matrix(spill_events):
    df, _ = spill_events
    matrix = fcs.spillover(df)
    assert list(matrix.columns) == ['B530-A', 'Y586-A']
    assert list(matrix.index) == ['B530-A', 'Y586-A']
    assert np.allclose(matrix.to_numpy(), [[1.0, 0.2], [0.1, 1.0]])


def test_compensate_recovers_the_true_signal(spill_events):
    df, true = spill_events
    out = fcs.compensate(df)
    assert np.allclose(out[['B530-A', 'Y586-A']].to_numpy(), true)
    # Columns the matrix does not name pass through untouched, as do the keywords.
    assert out['FSC-A'].tolist() == [1.0, 2.0, 3.0]
    assert out['Time'].tolist() == [10, 20, 30]
    assert out.attrs['fcs']['$TOT'] == '3'
    assert out.attrs['fcs_compensated'] == ['B530-A', 'Y586-A']
    # The input is left alone.
    assert not np.allclose(df['B530-A'].to_numpy(), true[:, 0])


def test_compensate_identity_matrix_warns_and_changes_nothing(capsys):
    """NovoExpress writes $SPILLOVER even when it compensated nothing."""
    df = pd.DataFrame({'B530-A': [1.0, 2.0], 'Y586-A': [3.0, 4.0]})
    df.attrs['fcs'] = {'$SPILLOVER': _spillover_keyword(['B530-A', 'Y586-A'],
                                                        [[1.0, 0.0], [0.0, 1.0]])}
    out = fcs.compensate(df)
    assert 'identity' in capsys.readouterr().out
    assert out['B530-A'].tolist() == [1.0, 2.0]
    assert out['Y586-A'].tolist() == [3.0, 4.0]


def test_compensate_accepts_an_explicit_matrix(spill_events):
    """A matrix passed in wins over the file's own, so a shared control can compensate a run."""
    df, true = spill_events
    matrix = pd.DataFrame([[1.0, 0.2], [0.1, 1.0]],
                          index=['B530-A', 'Y586-A'], columns=['B530-A', 'Y586-A'])
    out = fcs.compensate(df.drop(columns=[]), matrix=matrix)
    assert np.allclose(out[['B530-A', 'Y586-A']].to_numpy(), true)


def test_spillover_missing_keyword_raises():
    df = pd.DataFrame({'B530-A': [1.0]})
    df.attrs['fcs'] = {'$TOT': '1'}
    with pytest.raises(ValueError, match='No spillover matrix'):
        fcs.spillover(df)


@pytest.mark.parametrize('raw, match', [
    ('2,B530-A,Y586-A,1,0,0', 'needs'),            # Too few coefficients
    ('B530-A,Y586-A,1,0,0,1', 'detector count'),   # No leading count
    ('2,B530-A,Y586-A,1,0,oops,1', 'non numeric'),
])
def test_spillover_malformed_raises(raw, match):
    df = pd.DataFrame({'B530-A': [1.0], 'Y586-A': [1.0]})
    df.attrs['fcs'] = {'$SPILLOVER': raw}
    with pytest.raises(ValueError, match=match):
        fcs.spillover(df)


def test_compensate_unknown_detector_raises(spill_events):
    df, _ = spill_events
    df = df.drop(columns=['Y586-A'])
    with pytest.raises(KeyError, match='Y586-A'):
        fcs.compensate(df)


def test_compensate_singular_matrix_raises():
    df = pd.DataFrame({'A': [1.0], 'B': [1.0]})
    df.attrs['fcs'] = {'$SPILLOVER': _spillover_keyword(['A', 'B'], [[1.0, 1.0], [1.0, 1.0]])}
    with pytest.raises(ValueError, match='singular'):
        fcs.compensate(df)


# --------------------------------------------------------------------------- #
# fcs_read()
# --------------------------------------------------------------------------- #
@pytest.fixture
def written(tmp_path):
    """A 3 channel, 50 event FCS file on disk, with the keywords a NovoCyte export carries."""
    rng = np.random.default_rng(1)
    df = pd.DataFrame({'FSC-A': rng.normal(2.6e6, 2e5, 50).astype('float32'),
                       'SSC-A': rng.normal(2.4e5, 2e4, 50).astype('float32'),
                       'B530-A': (10 ** rng.normal(4.7, 0.2, 50)).astype('float32')})
    file = tmp_path / 'well.fcs'
    fcs.fcs_write(df, str(file), keywords={'$WELLID': 'A01', '$SMNO': 'Sample1',
                                           '$SRC': 'Plate 1', '$BTIM': '12:14:50'},
                  originals={'B530-A': 'FITC-A'})
    return df, file


def test_read_round_trips_what_write_wrote(written):
    df, file = written
    back = fcs.fcs_read(str(file))
    pd.testing.assert_frame_equal(back, df, check_dtype=False)
    assert back.attrs['keywords']['$WELLID'] == 'A01'
    assert back.attrs['keywords']['$TOT'] == '50'
    assert back.attrs['originals'] == {'B530-A': 'FITC-A'}   # $PnS, as fcs_write() takes it back


def test_read_keeps_only_the_channels_asked_for_in_that_order(written):
    _, file = written
    back = fcs.fcs_read(str(file), channels=['B530-A', 'FSC-A'])
    assert list(back.columns) == ['B530-A', 'FSC-A']
    assert back.attrs['keywords']['$WELLID'] == 'A01'        # attrs survive the subset


def test_read_names_the_channels_a_file_does_not_hold(written):
    _, file = written
    with pytest.raises(ValueError, match=r"has no channel\(s\) \['PE-A'\]"):
        fcs.fcs_read(str(file), channels=['FSC-A', 'PE-A'])


def _handmade(path, text_keywords, data=b'', version=b'FCS3.1', offsets_in_text=False):
    """Write an FCS file byte by byte, to reach layouts fcs_write() never produces.

    offsets_in_text puts the real DATA offsets in $BEGINDATA/$ENDDATA & zeros in the HEADER,
    the way a file whose DATA starts past 8 digits has to be written.
    """
    keywords = dict(text_keywords)
    if offsets_in_text:
        keywords = {'$BEGINDATA': '0' * 8, '$ENDDATA': '0' * 8, **keywords}

    text = '/' + '/'.join(f'{k}/{v}' for k, v in keywords.items()) + '/'
    text_start, text_end = 58, 58 + len(text) - 1
    data_start, data_end = text_end + 1, text_end + len(data)

    if offsets_in_text: # 8 digit values, so filling them in cannot move DATA
        text = (text.replace('/$BEGINDATA/' + '0' * 8, f'/$BEGINDATA/{data_start:08d}')
                    .replace('/$ENDDATA/' + '0' * 8, f'/$ENDDATA/{data_end:08d}'))
        assert text_end == 58 + len(text) - 1

    def field(n):
        return str(n).rjust(8).encode()
    header = (version + b' ' * 4 + field(text_start) + field(text_end) +
              field(0 if offsets_in_text else data_start) +
              field(0 if offsets_in_text else data_end) + field(0) + field(0))
    path.write_bytes(header + text.encode('latin1') + data)
    return path


def test_read_falls_back_to_begindata_when_the_header_offset_is_zero(tmp_path):
    """A DATA segment past 8 digits is reported as 0 in HEADER & read from TEXT instead."""
    values = np.array([[1.0, 2.0], [3.0, 4.0]], dtype='<f4')
    file = _handmade(tmp_path / 'offsets.fcs',
                     {'$BYTEORD': '1,2,3,4', '$DATATYPE': 'F', '$MODE': 'L', '$PAR': '2',
                      '$TOT': '2', '$P1N': 'FSC-A', '$P1B': '32', '$P2N': 'SSC-A', '$P2B': '32'},
                     values.tobytes(), offsets_in_text=True)
    assert file.read_bytes()[26:42] == b'       0' * 2        # HEADER really does say 0

    back = fcs.fcs_read(str(file))
    assert list(back.columns) == ['FSC-A', 'SSC-A']
    np.testing.assert_allclose(back.to_numpy(), values)


@pytest.mark.parametrize('keywords, data, match', [
    ({'$BYTEORD': '1,2,3,4', '$DATATYPE': 'F', '$MODE': 'C', '$PAR': '1', '$TOT': '1',
      '$P1N': 'FSC-A', '$P1B': '32'}, b'\x00\x00\x00\x00', 'is not list mode'),
    ({'$BYTEORD': '1,2,3,4', '$DATATYPE': 'A', '$MODE': 'L', '$PAR': '1', '$TOT': '1',
      '$P1N': 'FSC-A', '$P1B': '32'}, b'\x00\x00\x00\x00', "'A' is not supported"),
    ({'$BYTEORD': '1,2,3,4', '$DATATYPE': 'F', '$MODE': 'L', '$PAR': '2', '$TOT': '1',
      '$P1N': 'A', '$P1B': '32', '$P2N': 'B', '$P2B': '16'}, b'\x00' * 6, r'mixed \$PnB widths'),
    ({'$BYTEORD': '1,2,3,4', '$DATATYPE': 'I', '$MODE': 'L', '$PAR': '1', '$TOT': '1',
      '$P1N': 'A', '$P1B': '12'}, b'\x00\x00', 'not a whole number of bytes'),
    ({'$BYTEORD': '1,2,3,4', '$DATATYPE': 'F', '$MODE': 'L', '$PAR': '2', '$TOT': '4',
      '$P1N': 'A', '$P1B': '32', '$P2N': 'B', '$P2B': '32'}, b'\x00' * 8, 'DATA holds 8 bytes'),
])
def test_read_refuses_what_it_cannot_read_rather_than_reading_it_wrongly(tmp_path, keywords,
                                                                        data, match):
    file = _handmade(tmp_path / 'bad.fcs', keywords, data)
    with pytest.raises(ValueError, match=match):
        fcs.fcs_read(str(file))


def test_read_rejects_a_file_that_is_not_fcs3(tmp_path):
    file = _handmade(tmp_path / 'old.fcs', {'$PAR': '1'}, version=b'FCS2.0')
    with pytest.raises(ValueError, match='is not an FCS 3.x file'):
        fcs.fcs_read(str(file))


def test_read_takes_integer_data_in_either_byte_order(tmp_path):
    for order, code in (('1,2,3,4', '<u2'), ('4,3,2,1', '>u2')):
        values = np.array([[7, 9], [11, 13]], dtype=code)
        keywords = {'$BYTEORD': order, '$DATATYPE': 'I', '$MODE': 'L', '$PAR': '2', '$TOT': '2',
                    '$P1N': 'A', '$P1B': '16', '$P2N': 'B', '$P2B': '16'}
        file = _handmade(tmp_path / f'int_{code[0]}.fcs', keywords, values.tobytes())
        np.testing.assert_array_equal(fcs.fcs_read(str(file)).to_numpy(), values)


# --------------------------------------------------------------------------- #
# fcs_summary()
# --------------------------------------------------------------------------- #
@pytest.fixture
def plate(tmp_path):
    """2 sources x 4 wells of a 3 channel export, 200 events each."""
    rng = np.random.default_rng(2)
    for source in ('Plate 1', 'Plate 2'):
        for well in ('A01', 'A02', 'A03', 'A04'):
            df = pd.DataFrame({'FSC-A': rng.normal(2.6e6, 1e5, 200).astype('float32'),
                               'B530-A': (10 ** rng.normal(4.7, 0.2, 200)).astype('float32'),
                               'Time': np.arange(200, dtype='float32')})
            fcs.fcs_write(df, str(tmp_path / f'{source}_{well}.fcs'),
                          keywords={'$WELLID': well, '$SRC': source, '$SMNO': f'Sample{well}'})
    return tmp_path


def test_summary_reduces_a_folder_to_one_row_per_file(plate):
    out = fcs.fcs_summary(str(plate), show=False)
    assert len(out) == 8
    assert set(out['Source']) == {'Plate 1', 'Plate 2'}
    assert (out['Events'] == 200).all()
    assert out['WellID'].tolist()[:4] == ['A01', 'A02', 'A03', 'A04']


def test_summary_measures_every_channel_but_time_by_default(plate):
    out = fcs.fcs_summary(str(plate), show=False)
    assert 'FSC-A median' in out.columns and 'B530-A gMFI' in out.columns
    assert not [c for c in out.columns if c.startswith('Time ')]


def test_summary_takes_the_channels_and_stats_it_is_given(plate):
    out = fcs.fcs_summary(str(plate), channels=['B530-A'], stats=['gMFI'], show=False)
    measured = [c for c in out.columns if ' ' in c and c.split(' ')[0].endswith('-A')]
    assert measured == ['B530-A gMFI']


def test_summary_computes_the_statistics_it_claims_to(plate):
    one = sorted(plate.glob('*.fcs'))[0]
    events = fcs.fcs_read(str(one))['B530-A'].to_numpy(dtype='float64')
    row = fcs.fcs_summary([str(one)], channels=['B530-A'], show=False).iloc[0]
    assert row['B530-A gMFI'] == pytest.approx(10 ** np.log10(events).mean())
    assert row['B530-A median'] == pytest.approx(np.median(events))
    assert row['B530-A log SD'] == pytest.approx(np.log10(events).std(ddof=1))
    assert row['B530-A % nonpositive'] == 0


def test_summary_lifts_extra_keywords_and_refuses_a_missing_channel(plate):
    out = fcs.fcs_summary(str(plate), keywords={'Events declared': '$TOT'}, show=False)
    assert (out['Events declared'] == '200').all()
    with pytest.raises(ValueError, match=r"has no channel\(s\) \['PE-A'\]"):
        fcs.fcs_summary(str(plate), channels=['PE-A'], show=False)


def test_summary_says_so_when_it_finds_nothing(tmp_path):
    with pytest.raises(ValueError, match='No FCS files found'):
        fcs.fcs_summary(str(tmp_path), show=False)


# --------------------------------------------------------------------------- #
# fcs_glitch()
# --------------------------------------------------------------------------- #
def _wells(n=20, **overrides):
    """n ordinary wells, then one row per override of {WellID: (scatter, events)}."""
    rng = np.random.default_rng(3)
    df = pd.DataFrame({'WellID': [f'W{i:02d}' for i in range(n)],
                       'FSC-A median': rng.normal(2.6e6, 3e4, n),
                       'Events': rng.integers(9000, 11000, n)})
    extra = pd.DataFrame([{'WellID': well, 'FSC-A median': scatter, 'Events': events}
                          for well, (scatter, events) in overrides.items()])
    return pd.concat([df, extra], ignore_index=True)


def test_glitch_flags_inflated_scatter_with_a_collapsed_count():
    out = fcs.fcs_glitch(_wells(glitched=(5.6e6, 30)), show=False)
    assert out.set_index('WellID').loc['glitched', 'Verdict'] == 'glitch'
    assert (out[out['WellID'] != 'glitched']['Verdict'] == 'clean').all()


@pytest.mark.parametrize('well, scatter, events', [
    ('big_cells', 5.6e6, 10000),   # scatter inflated, but the well still filled up
    ('seeded_thin', 2.6e6, 30),    # emptied, but the scatter it did record is ordinary
])
def test_glitch_asks_for_both_halves_of_the_signature(well, scatter, events):
    out = fcs.fcs_glitch(_wells(**{well: (scatter, events)}), show=False)
    assert out.set_index('WellID').loc[well, 'Verdict'] == 'clean'


def test_glitch_will_not_judge_a_well_with_too_few_events():
    """1 event gives a scatter median of 1 number, which can read high or low by luck."""
    out = fcs.fcs_glitch(_wells(barely_there=(2.4e6, 1)), show=False).set_index('WellID')
    assert out.loc['barely_there', 'Verdict'] == 'too few events'
    assert (out['Verdict'] == 'clean').sum() == 20


def test_glitch_reads_its_thresholds_off_each_group_separately():
    """A scatter ordinary for one group is inflated against a group that runs dimmer."""
    low = _wells(10, odd=(3.0e6, 20)).assign(Source='low')
    high = _wells(10).assign(Source='high')
    high['FSC-A median'] = high['FSC-A median'] * 1.3          # ~3.4e6, so 'odd' fits right in
    both = pd.concat([low, high], ignore_index=True)

    grouped = fcs.fcs_glitch(both, group='Source', show=False)
    assert (grouped[grouped['WellID'] == 'odd']['Verdict'] == 'glitch').all()
    pooled = fcs.fcs_glitch(both, show=False)
    assert (pooled[pooled['WellID'] == 'odd']['Verdict'] == 'clean').all()


def test_glitch_reports_the_margin_it_judged_on():
    out = fcs.fcs_glitch(_wells(glitched=(5.6e6, 30)), show=False).set_index('WellID')
    assert out.loc['glitched', 'Scatter z'] > 5
    assert out.loc['glitched', 'Events ratio'] < 0.01
    assert abs(out.loc['W00', 'Scatter z']) < 5


def test_glitch_leaves_a_group_alone_when_its_scatter_does_not_vary():
    """A MAD of 0 gives no scale to divide by, so nothing is called against it."""
    flat = pd.DataFrame({'WellID': list('abcd'), 'FSC-A median': [2.6e6] * 4,
                         'Events': [10000, 10000, 10000, 20]})
    out = fcs.fcs_glitch(flat, show=False)
    assert (out['Scatter z'] == 0).all()
    assert (out['Verdict'] == 'clean').all()


def _vol_wells(n=20, vol=35000, **overrides):
    """n ordinary wells at one volume, then {WellID: (scatter, events, volume)} rows."""
    rng = np.random.default_rng(3)
    df = pd.DataFrame({'WellID': [f'W{i:02d}' for i in range(n)],
                       'FSC-A median': rng.normal(2.6e6, 3e4, n),
                       'Events': rng.integers(9000, 11000, n), 'Volume': vol})
    extra = pd.DataFrame([{'WellID': w, 'FSC-A median': sc, 'Events': ev, 'Volume': vl}
                          for w, (sc, ev, vl) in overrides.items()])
    return pd.concat([df, extra], ignore_index=True)


def test_glitch_does_not_call_a_run_cut_short_an_emptied_well():
    """200 of 35,000 units drawn at the group's own density: few events, no cells lost."""
    out = fcs.fcs_glitch(_vol_wells(short=(5.6e6, 57, 200)), show=False).set_index('WellID')
    assert out.loc['short', 'Verdict'] == 'clean'
    assert out.loc['short', 'Events ratio'] < 0.01      # the raw count still says 'empty'
    assert 0.9 < out.loc['short', 'Density ratio'] < 1.1  # the density says otherwise


def test_glitch_still_flags_a_well_that_lost_its_cells_at_full_volume():
    out = fcs.fcs_glitch(_vol_wells(glitched=(5.6e6, 30, 35000)), show=False).set_index('WellID')
    assert out.loc['glitched', 'Verdict'] == 'glitch'
    assert out.loc['glitched', 'Density ratio'] < 0.01


def test_glitch_falls_back_to_raw_counts_when_no_volume_is_known():
    """The older reading, kept for a table that never carried $VOL."""
    short = _vol_wells(short=(5.6e6, 57, 200))
    assert fcs.fcs_glitch(short.drop(columns='Volume'),
                          show=False).set_index('WellID').loc['short', 'Verdict'] == 'glitch'
    blank = short.assign(Volume=0)
    assert fcs.fcs_glitch(blank, show=False).set_index('WellID').loc['short', 'Verdict'] == 'glitch'
    assert fcs.fcs_glitch(blank, show=False)['Density ratio'].isna().all()


def test_glitch_reads_density_off_each_group_separately():
    """One specimen run at half the volume is not emptied against the other."""
    small = _vol_wells(8, vol=5000).assign(Source='small')
    small['Events'] = small['Events'] // 7                  # same density, less volume
    big = _vol_wells(8, vol=35000, glitched=(5.6e6, 30, 35000)).assign(Source='big')
    both = pd.concat([small, big], ignore_index=True)
    out = fcs.fcs_glitch(both, group='Source', show=False)
    assert (out[out['Source'] == 'small']['Verdict'] == 'clean').all()
    assert out.set_index('WellID').loc['glitched', 'Verdict'] == 'glitch'


def test_glitch_says_which_basis_it_judged_on(capsys):
    fcs.fcs_glitch(_vol_wells(glitched=(5.6e6, 30, 35000)), show=True)
    assert 'cells per unit volume' in capsys.readouterr().out
    fcs.fcs_glitch(_wells(glitched=(5.6e6, 30)), show=True)
    assert 'raw event counts' in capsys.readouterr().out


def test_glitch_names_the_columns_it_cannot_find():
    with pytest.raises(ValueError, match="No 'FSC-A median' column"):
        fcs.fcs_glitch(pd.DataFrame({'Events': [1, 2]}), show=False)


# --------------------------------------------------------------------------- #
# ngs_pair()
# --------------------------------------------------------------------------- #
KEYS = ['Cell Line Abbreviation', 'Virus, uL', 'Replicate']


@pytest.fixture
def flow():
    """A gates row, 3 untransduced wells, and the 3 wells that were sequenced."""
    names = ['normal', 'MTP-0-1', 'MTP-0-2', 'MTP-0-3', 'MTP-2.5-1', 'MTP-10-1', 'MTP-40-1']
    return pd.DataFrame({'Sample': names,
                         'EGFP+ %': [0.0, 1.31, 1.31, 1.06, 17.34, 42.66, 48.69]})


@pytest.fixture
def samples():
    """The NGS plan's Samples tab: 1 row per sequenced well."""
    return pd.DataFrame({'NGS ID': ['MUZ383-2001', 'MUZ383-2002', 'MUZ383-2003'],
                         'Cell Line Abbreviation': ['MTP'] * 3,
                         'Virus, uL': [2.5, 10.0, 40.0],
                         'Replicate': [1, 1, 1],
                         'Locus': ['PEGO Green'] * 3})


@pytest.fixture
def counts():
    """1 row per NGS sample, named the way the sequencer hands the fastq back."""
    return pd.DataFrame({'fastq_file': [f'MUZ383-200{n}_S8{n + 1}_L001_R1_001.fastq'
                                        for n in (1, 2, 3)],
                         'Precise edit %': [14.8, 19.2, 19.3]})


def test_pair_reaches_the_ngs_sample_the_well_was_taken_from(flow, samples):
    df = fcs.ngs_pair(flow, samples, KEYS, show=False)
    paired = df.set_index('Sample')['NGS ID']
    assert paired['MTP-2.5-1'] == 'MUZ383-2001'
    assert paired['MTP-10-1'] == 'MUZ383-2002'
    assert paired['MTP-40-1'] == 'MUZ383-2003'


def test_pair_leaves_a_well_with_no_ngs_sample_alone(flow, samples):
    df = fcs.ngs_pair(flow, samples, KEYS, show=False)
    assert df['NGS ID'].notna().sum() == 3
    assert df[df['Sample'] == 'MTP-0-1']['NGS ID'].isna().all()
    assert len(df) == len(flow) # no well is dropped, none is multiplied


def test_pair_keeps_a_row_whose_name_spells_out_nothing(flow, samples):
    df = fcs.ngs_pair(flow, samples, KEYS, show=False)
    gates = df[df['Sample'] == 'normal']
    assert len(gates) == 1
    assert gates['NGS ID'].isna().all()


def test_pair_reads_a_numeric_key_as_the_plan_holds_it(flow, samples):
    df = fcs.ngs_pair(flow, samples, KEYS, show=False)
    assert df['Virus, uL'].tolist()[4:] == [2.5, 10.0, 40.0]
    assert pd.api.types.is_numeric_dtype(df['Virus, uL'])


def test_pair_splits_the_name_from_the_right(samples):
    flow = pd.DataFrame({'Sample': ['MT-P-2.5-1']}) # the cell line holds the separator
    samples['Cell Line Abbreviation'] = ['MT-P'] * 3
    df = fcs.ngs_pair(flow, samples, KEYS, show=False)
    assert df['NGS ID'].tolist() == ['MUZ383-2001']


def test_pair_carries_the_plan_columns_it_is_asked_for(flow, samples):
    df = fcs.ngs_pair(flow, samples, KEYS, cols='Locus', show=False)
    assert df[df['Sample'] == 'MTP-10-1']['Locus'].tolist() == ['PEGO Green']


def test_pair_brings_the_ngs_metrics_onto_the_well(flow, samples, counts):
    df = fcs.ngs_pair(flow, samples, KEYS, df_ngs=counts, show=False)
    row = df[df['Sample'] == 'MTP-10-1'].iloc[0]
    assert row['Precise edit %'] == 19.2
    assert df[df['Sample'] == 'MTP-0-1']['Precise edit %'].isna().all()


def test_pair_takes_the_longest_ngs_id_a_fastq_name_starts_with(samples, counts):
    flow = pd.DataFrame({'Sample': ['MTP-2.5-1']})
    samples.loc[len(samples)] = ['MUZ383-200', 'MTP', 99.0, 1, 'PEGO Green']
    counts.loc[len(counts)] = ['MUZ383-200_S99_L001_R1_001.fastq', 1.0]
    df = fcs.ngs_pair(flow, samples, KEYS, df_ngs=counts, show=False)
    assert df['NGS ID'].tolist() == ['MUZ383-2001'] # not the shorter ID it also starts with
    assert df['Precise edit %'].tolist() == [14.8]


def test_pair_says_so_when_a_fastq_name_reaches_no_ngs_id(flow, samples, counts, capsys):
    counts.loc[len(counts)] = ['MUZ999-9999_S1_L001_R1_001.fastq', 5.0]
    fcs.ngs_pair(flow, samples, KEYS, df_ngs=counts)
    assert 'MUZ999-9999' in capsys.readouterr().out


def test_pair_counts_what_paired_and_what_did_not(flow, samples, capsys):
    fcs.ngs_pair(flow, samples, KEYS)
    out = capsys.readouterr().out
    assert '3 of 7 well(s) paired' in out
    assert 'MTP-0-1' in out # the wells with no NGS sample are named


def test_pair_names_an_ngs_sample_that_reached_no_well(flow, samples, capsys):
    samples.loc[len(samples)] = ['MUZ383-2004', 'MTP', 80.0, 1, 'PEGO Green']
    fcs.ngs_pair(flow, samples, KEYS)
    assert 'MUZ383-2004' in capsys.readouterr().out


def test_pair_refuses_two_ngs_samples_that_share_a_well(flow, samples):
    samples.loc[len(samples)] = ['MUZ383-2004', 'MTP', 40.0, 1, 'PEGO Green']
    with pytest.raises(ValueError, match='share the same'):
        fcs.ngs_pair(flow, samples, KEYS, show=False)


def test_pair_refuses_two_ngs_rows_under_one_id(flow, samples, counts):
    counts.loc[len(counts)] = ['MUZ383-2002_S83_L002_R1_001.fastq', 19.9]
    with pytest.raises(ValueError, match='share an NGS ID'):
        fcs.ngs_pair(flow, samples, KEYS, df_ngs=counts, show=False)


def test_pair_names_the_columns_it_cannot_find(flow, samples):
    with pytest.raises(ValueError, match="No 'Sample' column"):
        fcs.ngs_pair(flow.rename(columns={'Sample': 'Well'}), samples, KEYS, show=False)
    with pytest.raises(ValueError, match="No \\['Dose'\\] column"):
        fcs.ngs_pair(flow, samples, ['Cell Line Abbreviation', 'Dose', 'Replicate'], show=False)


def test_pair_strips_the_byte_order_mark_novoexpress_writes(flow, samples):
    flow = flow.rename(columns={'Sample': '﻿Sample'})
    assert fcs.ngs_pair(flow, samples, KEYS, show=False)['NGS ID'].notna().sum() == 3


def test_pair_reads_the_plan_off_the_samples_tab(flow, samples, tmp_path):
    pt = tmp_path / 'plan.xlsx'
    with pd.ExcelWriter(pt) as writer:
        pd.DataFrame({'Name': ['PE-REV1']}).to_excel(writer, sheet_name='Barcodes', index=False)
        samples.to_excel(writer, sheet_name='Samples', index=False)
    assert fcs.ngs_pair(flow, str(pt), KEYS, show=False)['NGS ID'].notna().sum() == 3


def test_pair_says_which_tabs_the_plan_holds(flow, samples, tmp_path):
    pt = tmp_path / 'plan.xlsx'
    samples.to_excel(pt, sheet_name='Barcodes', index=False)
    with pytest.raises(ValueError, match="No 'Samples' tab"):
        fcs.ngs_pair(flow, str(pt), KEYS, show=False)


# --------------------------------------------------------------------------- #
# viewer_manifest()
# --------------------------------------------------------------------------- #
@pytest.fixture
def run(tmp_path):
    """2 specimens of 12 wells, written the way NovoExpress lays a run out."""
    rng = np.random.default_rng(3)
    for specimen in ('Plate 1', 'Plate 2'):
        (tmp_path / specimen).mkdir()
        for i in range(1, 13):
            df = pd.DataFrame({'FSC-A': rng.normal(2.6e6, 1e5, 120).astype('float32'),
                               'B530-A': (10 ** rng.normal(4.7, 0.2, 120)).astype('float32')})
            fcs.fcs_write(df, str(tmp_path / specimen / f'Sample{i}.fcs'),
                          keywords={'$SRC': specimen, '$SMNO': f'Sample{i}'})
    return tmp_path


def test_manifest_takes_a_subfolder_for_the_specimen(run):
    out = fcs.viewer_manifest(str(run), show=False)
    assert len(out) == 24
    assert list(out.columns) == ['Specimen', 'Sample', 'File', 'Path']
    assert set(out['Specimen']) == {'Plate 1', 'Plate 2'}
    assert out.loc[0, 'Sample'] == 'Sample1'


def test_manifest_sorts_samples_in_human_order(run):
    out = fcs.viewer_manifest(str(run), show=False)
    plate1 = list(out.loc[out['Specimen'] == 'Plate 1', 'Sample'])
    assert plate1 == [f'Sample{i}' for i in range(1, 13)]  # not Sample1, Sample10, Sample11


def test_manifest_names_the_directory_when_the_files_sit_loose_in_it(run):
    out = fcs.viewer_manifest(str(run / 'Plate 1'), show=False)
    assert set(out['Specimen']) == {'Plate 1'}
    assert len(out) == 12


def test_manifest_takes_files_a_glob_and_a_list(run):
    one = fcs.viewer_manifest(str(run / 'Plate 1' / 'Sample3.fcs'), show=False)
    assert list(one['Sample']) == ['Sample3'] and list(one['Specimen']) == ['Plate 1']
    globbed = fcs.viewer_manifest(str(run / 'Plate 2' / 'Sample1*.fcs'), show=False)
    assert list(globbed['Sample']) == ['Sample1', 'Sample10', 'Sample11', 'Sample12']
    listed = fcs.viewer_manifest([str(run / 'Plate 1'), str(run / 'Plate 2')], show=False)
    assert len(listed) == 24


def test_manifest_lists_a_file_handed_in_twice_only_once(run):
    path = str(run / 'Plate 1' / 'Sample3.fcs')
    assert len(fcs.viewer_manifest([path, path], show=False)) == 1


@pytest.mark.parametrize('bad, error', [
    ('{tmp}/empty', ValueError),            # a directory holding no .fcs file
    ('{tmp}/Plate 1/Sample99.fcs', FileNotFoundError),
    ('{tmp}/Plate 1/*.nope', ValueError),
])
def test_manifest_says_so_when_it_finds_nothing(run, bad, error):
    (run / 'empty').mkdir()
    with pytest.raises(error):
        fcs.viewer_manifest(bad.format(tmp=run), show=False)


# --------------------------------------------------------------------------- #
# viewer_gates()
# --------------------------------------------------------------------------- #
def _gate_file(path, payload):
    path.write_text(json.dumps(payload))
    return str(path)


def test_gates_read_one_object_and_a_list_from_the_same_file(tmp_path):
    one = _gate_file(tmp_path / 'solo.json', {'P1': {'pts': [[0, 0]]}})
    assert [g['name'] for g in fcs.viewer_gates(one)] == ['solo']
    pair = _gate_file(tmp_path / 'pair.json', [{'name': 'normal'}, {'name': 'bubble'}])
    assert [g['name'] for g in fcs.viewer_gates(pair)] == ['normal', 'bubble']


def test_gates_read_several_files_in_the_order_given(tmp_path):
    a = _gate_file(tmp_path / 'a.json', {'name': 'first'})
    b = _gate_file(tmp_path / 'b.json', {'name': 'second'})
    assert [g['name'] for g in fcs.viewer_gates([a, b])] == ['first', 'second']
    assert fcs.viewer_gates([a, b])[0]['file'] == os.path.abspath(a)


def test_gates_name_an_unnamed_gate_for_its_file_and_position(tmp_path):
    pair = _gate_file(tmp_path / 'run.json', [{}, {}])
    assert [g['name'] for g in fcs.viewer_gates(pair)] == ['run 1', 'run 2']


def test_gates_without_a_file_are_no_gates():
    assert fcs.viewer_gates() == [] and fcs.viewer_gates([]) == []


def test_gates_refuse_what_is_not_a_gate(tmp_path):
    with pytest.raises(FileNotFoundError):
        fcs.viewer_gates(str(tmp_path / 'missing.json'))
    bad = _gate_file(tmp_path / 'bad.json', ['not a gate'])
    with pytest.raises(ValueError, match='not a gate object'):
        fcs.viewer_gates(bad)


# --------------------------------------------------------------------------- #
# nct_gates() and nct_to_gate()
# --------------------------------------------------------------------------- #
@pytest.fixture
def stained(tmp_path):
    """One well carrying the $PnS stains a NovoCyte export writes, which a .nct is read against."""
    rng = np.random.default_rng(7)
    df = pd.DataFrame({'FSC-H': rng.normal(3.5e6, 3e5, 40).astype('float32'),
                       'SSC-H': rng.normal(6e5, 5e4, 40).astype('float32'),
                       'FSC-A': rng.normal(2.6e6, 2e5, 40).astype('float32'),
                       'R660-H': (10 ** rng.normal(3.5, 0.2, 40)).astype('float32'),
                       'B530-A': (10 ** rng.normal(4.7, 0.2, 40)).astype('float32'),
                       'Y586-A': (10 ** rng.normal(4.2, 0.2, 40)).astype('float32'),
                       'Y615-A': (10 ** rng.normal(4.0, 0.2, 40)).astype('float32')})
    file = tmp_path / 'stained.fcs'
    fcs.fcs_write(df, str(file), originals={'R660-H': 'APC-H', 'B530-A': 'FITC-A',
                                            'Y586-A': 'PE-A', 'Y615-A': 'PE-Texas Red-A'})
    return str(file)


@pytest.fixture
def template(tmp_path, novo_template):
    return novo_template(tmp_path / 'normal.nct', TEMPLATE_GATES)


def test_nct_lists_every_gate_with_the_plot_it_is_drawn_on(template):
    out = fcs.nct_gates(template, show=False)
    assert list(out['Name']) == ['P1', 'Singlet', 'Doublet', 'APC- (Singlet)', 'EGFP+', 'mCherry+']
    assert list(out['Label']) == ['P1', 'P2', 'P4', 'P3', 'M6', 'M7']
    assert list(out['Parent']) == ['All', 'P1', 'P1', 'Singlet', 'APC- (Singlet)', 'APC- (Singlet)']


def test_nct_reads_each_plot_its_channels_stains_and_scales(template):
    out = fcs.nct_gates(template, show=False).set_index('Name')
    p3 = out.loc['APC- (Singlet)']
    assert (p3['X'], p3['Y']) == ('FSC-H', 'RL1-H')
    assert (p3['X dye'], p3['Y dye']) == ('FSC', 'APC')
    assert (p3['X scale'], p3['Y scale']) == ('linear', 'logicle')
    assert out.loc['EGFP+', 'X scale'] == 'log'


def test_nct_gives_a_polygon_its_vertices_and_a_marker_its_lower_bound(template):
    out = fcs.nct_gates(template, show=False).set_index('Name')
    assert out.loc['P1', 'Points'] == [[1e6, 1e5], [6e6, 1e5], [6e6, 2e6], [1e6, 2e6]]
    assert out.loc['P1', 'Range'] is None
    assert out.loc['EGFP+', 'Points'] is None
    assert out.loc['EGFP+', 'Range'][0] == pytest.approx(25000.0)


def test_nct_leaves_out_the_population_that_draws_nothing(template):
    assert 'All' not in set(fcs.nct_gates(template, show=False)['Name'])


def test_nct_prints_a_line_per_gate(template, capsys):
    fcs.nct_gates(template)
    printed = capsys.readouterr().out
    assert '6 gate(s) in normal.nct' in printed
    assert ('APC- (Singlet) [P3] of Singlet: FSC-H x RL1-H (linear, logicle), '
            '4 point(s)') in printed
    assert 'EGFP+ [M6] of APC- (Singlet): BL1-A x Count (log, linear), 25,000 and up' in printed


def test_nct_to_gate_names_the_detector_each_channel_is(template, stained):
    gate = fcs.nct_to_gate(template, stained)
    assert gate['channels'] == {'time': 'Time', 'fsc_a': 'FSC-H', 'ssc_a': 'SSC-H',
                                'fsc_h': 'FSC-A', 'apc_h': 'R660-H', 'b530': 'B530-A',
                                'y615': 'Y586-A'}


def test_nct_to_gate_takes_the_three_gates_novoexpress_labels_p1_p2_and_p3(template, stained):
    gate = fcs.nct_to_gate(template, stained)
    assert gate['nct']['gates'] == {'P1': 'P1 [P1]', 'P2': 'Singlet [P2]',
                                    'P3': 'APC- (Singlet) [P3]'}
    assert gate['P2']['pts'] == [[1e6, 5e5], [6e6, 4e6], [6e6, 6e6], [1e6, 1.5e6]]
    assert gate['nct']['scales']['P3'] == ['linear', 'logicle']   # the viewer draws log10 instead


def test_nct_to_gate_takes_the_markers_lower_bounds_as_the_thresholds(template, stained):
    thresholds = fcs.nct_to_gate(template, stained)['thresholds_raw']
    assert thresholds['b530'] == pytest.approx(25000.0)
    assert thresholds['y615'] == pytest.approx(21000.0)


def test_nct_to_gate_names_the_gate_for_its_file_or_for_what_it_is_told(template, stained):
    assert fcs.nct_to_gate(template, stained)['name'] == 'normal'
    assert fcs.nct_to_gate(template, stained, name='bubble')['name'] == 'bubble'


def test_nct_to_gate_walks_the_hierarchy_when_the_plots_are_named_otherwise(tmp_path,
                                                                           novo_template, stained):
    renamed = [dict(g, label=f"Plot{i}") for i, g in enumerate(TEMPLATE_GATES)]
    path = novo_template(tmp_path / 'other.nct', renamed)
    gate = fcs.nct_to_gate(path, stained)
    assert gate['nct']['gates'] == {'P1': 'P1 [Plot0]', 'P2': 'Singlet [Plot1]',
                                    'P3': 'APC- (Singlet) [Plot3]'}


def test_nct_to_gate_refuses_a_template_without_three_polygons(tmp_path, novo_template, stained):
    path = novo_template(tmp_path / 'thin.nct', TEMPLATE_GATES[:2])
    with pytest.raises(ValueError, match='2 polygon gate'):
        fcs.nct_to_gate(path, stained)


def test_nct_to_gate_says_so_when_the_sample_carries_no_such_stain(template, tmp_path):
    df = pd.DataFrame({'FSC-H': np.ones(5, 'float32'), 'SSC-H': np.ones(5, 'float32'),
                       'FSC-A': np.ones(5, 'float32'), 'B530-A': np.ones(5, 'float32')})
    plain = tmp_path / 'unstained.fcs'
    fcs.fcs_write(df, str(plain), originals={'B530-A': 'FITC-A'})
    with pytest.raises(ValueError, match="no channel of unstained.fcs is stained 'APC-H'"):
        fcs.nct_to_gate(template, str(plain))


def test_gates_read_a_template_beside_a_json_file(template, stained, tmp_path):
    other = _gate_file(tmp_path / 'saved.json', {'name': 'saved'})
    out = fcs.viewer_gates([template, other], sample=stained)
    assert [g['name'] for g in out] == ['normal', 'saved']
    assert out[0]['channels']['apc_h'] == 'R660-H'
    assert out[0]['file'] == os.path.abspath(template)


def test_gates_ask_for_a_sample_before_reading_a_template(template):
    with pytest.raises(ValueError, match='needs a sample of the run'):
        fcs.viewer_gates(template)


# --------------------------------------------------------------------------- #
# viewer_assign()
# --------------------------------------------------------------------------- #
def _manifest(specimens=2, samples=3):
    return pd.DataFrame([{'Specimen': f'Plate {s + 1}', 'Sample': f'Sample{i + 1}',
                          'File': f'Sample{i + 1}.fcs', 'Path': f'/run/Plate {s + 1}/Sample{i + 1}.fcs'}
                         for s in range(specimens) for i in range(samples)])


@pytest.mark.parametrize('gates', [[], [{'name': 'only'}]])
def test_assign_gives_one_gate_to_everything_whatever_the_mapping_says(gates):
    out = fcs.viewer_assign(_manifest(), gates, mapping='per_sample', show=False)
    assert set(out['Gate']) == {0 if gates else -1}


def test_assign_sends_the_flagged_wells_to_the_second_gate():
    manifest = _manifest(specimens=1, samples=4)
    verdicts = dict(zip(manifest['Path'], ['clean', 'glitch', 'clean', 'too few events']))
    out = fcs.viewer_assign(manifest, [{'name': 'normal'}, {'name': 'bubble'}],
                            mapping='normal_bubble', verdicts=verdicts, show=False)
    assert list(out['Gate']) == [0, 1, 0, 1]  # anything but 'clean' is gated as a bubble
    assert list(out['Verdict']) == ['clean', 'glitch', 'clean', 'too few events']


def test_assign_asks_for_a_verdict_per_sample():
    with pytest.raises(ValueError, match='fcs_glitch'):
        fcs.viewer_assign(_manifest(), [{'name': 'a'}, {'name': 'b'}],
                          mapping='normal_bubble', verdicts={}, show=False)


def test_assign_walks_the_list_over_the_specimens_and_starts_over():
    out = fcs.viewer_assign(_manifest(specimens=3, samples=2), [{'name': 'a'}, {'name': 'b'}],
                            mapping='per_specimen', show=False)
    assert list(out['Gate']) == [0, 0, 1, 1, 0, 0]


def test_assign_walks_the_list_over_the_samples_within_each_specimen():
    out = fcs.viewer_assign(_manifest(specimens=2, samples=3), [{'name': 'a'}, {'name': 'b'}],
                            mapping='per_sample', show=False)
    assert list(out['Gate']) == [0, 1, 0, 0, 1, 0]  # the count starts over at the next specimen


def test_shared_leaves_out_a_gate_that_names_one_sample():
    gates = [{'name': 'normal'}, {'name': 'bubble', 'specimen': 'Plate 1', 'sample': 'Sample62'}]
    assert [g['name'] for g in fcs.viewer_shared(gates)] == ['normal']


@pytest.mark.parametrize('gate', [{'name': 'half', 'specimen': 'Plate 1'},
                                  {'name': 'half', 'sample': 'Sample1'},
                                  {'name': 'empty', 'specimen': '', 'sample': 'Sample1'}])
def test_shared_keeps_a_gate_that_names_only_half_a_sample(gate):
    assert fcs.viewer_shared([gate]) == [gate] # it takes both to pick a sample out


def test_shared_takes_no_gates():
    assert fcs.viewer_shared([]) == [] and fcs.viewer_shared(None) == []


def test_assign_spreads_only_the_shared_gates():
    gates = [{'name': 'a'}, {'name': 'b'},
             {'name': 'own', 'specimen': 'Specimen 1', 'sample': 'Sample 1'}]
    out = fcs.viewer_assign(_manifest(specimens=2, samples=3), gates,
                            mapping='per_sample', show=False)
    assert list(out['Gate']) == [0, 1, 0, 0, 1, 0] # 'own' is not in the rotation


def test_assign_puts_every_sample_on_the_1_shared_gate_beside_a_sample_gate():
    gates = [{'name': 'normal'},
             {'name': 'own', 'specimen': 'Specimen 1', 'sample': 'Sample 2'}]
    out = fcs.viewer_assign(_manifest(specimens=1, samples=3), gates,
                            mapping='per_specimen', show=False)
    assert list(out['Gate']) == [0, 0, 0] # 1 gate is spread, so the mapping has nothing to do


def test_gates_keep_the_sample_a_gate_names(tmp_path):
    path = tmp_path / 'gates.json'
    path.write_text(json.dumps([{'name': 'normal'},
                                {'name': 'own', 'specimen': 'Plate 1', 'sample': 'Sample62'}]))
    out = fcs.viewer_gates(str(path))
    assert [(g.get('specimen'), g.get('sample')) for g in out] == [(None, None),
                                                                   ('Plate 1', 'Sample62')]


def test_assign_refuses_a_mapping_it_does_not_know():
    with pytest.raises(ValueError, match='Unknown gate mapping'):
        fcs.viewer_assign(_manifest(), [{'name': 'a'}, {'name': 'b'}], mapping='per_plate')


def test_assign_takes_an_empty_run():
    out = fcs.viewer_assign(fcs.viewer_manifest([], show=False), [{'name': 'a'}], show=False)
    assert len(out) == 0 and 'Gate' in out.columns


# --------------------------------------------------------------------------- #
# viewer_html() and the server it is served by
# --------------------------------------------------------------------------- #
def test_viewer_page_is_bundled_and_draws_the_seven_panels():
    page = open(fcs.viewer_html()).read()
    assert page.startswith('<!DOCTYPE html>')
    for key in ("key: 'time'", "key: 'p1'", "key: 'p2'", "key: 'p3'",
                "key: 'quad'", "key: 'hb'", "key: 'hy'"):
        assert key in page


def test_viewer_page_saves_the_whole_run_as_a_page():
    page = open(fcs.viewer_html()).read()
    assert 'id="dlHtml"' in page and 'function exportHtml' in page
    # the report it writes holds its own closing tag, which must not end the viewer's script
    assert '<script type="application/json" id="G">' in page
    assert page.count('</script>') == 1


def test_viewer_page_can_step_back_through_the_gate_edits():
    page = open(fcs.viewer_html()).read()
    assert 'id="undo"' in page and 'id="redo"' in page
    # a drag is 1 step, so the snapshot is taken as the pointer goes down, not on every move
    assert page.count('function commit(') == 1 and page.count('commit(') > 10
    # the keyboard shortcut leaves a number box's own undo alone
    assert "tag === 'INPUT' || tag === 'TEXTAREA' || tag === 'SELECT'" in page


def test_viewer_page_opens_a_gate_that_names_one_sample_on_that_sample():
    page = open(fcs.viewer_html()).read()
    assert page.count('g.specimen && g.sample ? per : shared') == 1   # straight from session.json
    assert page.count('x.specimen && x.sample ? per : shared') == 1   # and from a loaded file


def test_viewer_page_lets_each_panel_choose_its_own_scale():
    page = open(fcs.viewer_html()).read()
    assert 'id="axRange"' in page and 'id="axScales"' in page
    # the limits are a panel's too, with one select at the top to set them all
    assert page.count('function limitsOf(') == 1
    assert "data-which=\"range\"" in page and "value=\"mixed\"" in page
    # the gate, not the panel table, has the last word on the scale its edges run in
    assert page.count('function scaleOf(') == 1
    assert page.count('isLog(g, p,') >= 2
    # so nothing between PANELS and the plotting reads the panel's flag straight
    middle = page.split('function scaleOf(')[1].split('/* ---------------- plotting')[0]
    assert 'p.xlog' not in middle and 'p.ylog' not in middle


def test_viewer_page_moves_and_stretches_a_whole_polygon():
    page = open(fcs.viewer_html()).read()
    assert "type: 'move'" in page and "type: 'scale'" in page
    assert page.count('function hitPoly') == 0 and 'const hitPoly' in page
    # a whole-gate drag is 1 undo step, taken as the pointer goes down
    assert "commit((hit >= 0 ? 'stretching the ' : 'moving the ')" in page


def test_viewer_page_draws_full_range_to_one_ceiling_but_not_the_clock():
    page = open(fcs.viewer_html()).read()
    assert 'id="axTop"' in page and 'value="42000000"' in page
    # time is a clock, not a detector, so full range there is the length of the run
    assert "full && key === 'time'" in page
    assert 'hi = g.axTop || state.axTop; lo = 0;' in page
    # the ceiling travels with a gate & with a saved session
    assert page.count('axis_full_top') >= 5


def test_viewer_page_scopes_an_edit_to_a_sample_a_specimen_or_the_run():
    page = open(fcs.viewer_html()).read()
    assert 'id="scope"' in page and 'id="applyAll"' not in page # the old 2-way box is gone
    for value in ('value="one"', 'value="specimen"', 'value="all"'):
        assert value in page
    assert page.count('function scopeTargets(') == 1
    # a gate from the library, from a file or from another sample all land the same way
    assert page.count('function applyGate(') == 1
    assert page.count('applyGate(') == 4


def test_viewer_page_sends_every_save_to_the_folder_the_box_names():
    page = open(fcs.viewer_html()).read()
    assert 'id="saveDir"' in page and page.count('function saveDir(') == 1
    assert "'&dir=' + encodeURIComponent(saveDir())" in page
    # the plots go through the server too, rather than the browser's download folder
    assert 'function dlCanvas' not in page and page.count('function saveCanvas(') == 1
    assert page.count('saveCanvas(') == 5  # its own definition, plus every place a plot is written


def test_viewer_page_copies_a_gate_from_one_sample_to_another():
    page = open(fcs.viewer_html()).read()
    assert 'id="gCopy"' in page and 'id="gPaste"' in page
    assert page.count('function copyGate(') == 1 and page.count('function pasteGate(') == 1


def test_viewer_page_says_the_name_a_gate_will_be_saved_under():
    page = open(fcs.viewer_html()).read()
    # the box carries the name as a value, not a placeholder that a blank save would ignore
    assert 'id="libName"' in page and 'id="libName" placeholder' not in page
    assert "'Overwrite \\u201c'" in page and "'Save as \\u201c'" in page
    assert 'is already in the library' in page # and it asks before replacing one


def test_viewer_page_saves_a_session_and_the_gated_events():
    page = open(fcs.viewer_html()).read()
    assert 'id="dlSession"' in page and 'id="ldSession"' in page and 'id="dlFcs"' in page
    assert 'function sessionJson(' in page and 'function exportFcs(' in page
    # the mask is 1 bit an event, so the file on disk holds what the plot showed
    assert 'function packMask(' in page


@pytest.fixture
def served(tmp_path, run):
    """the viewer's server, on a port the operating system picks, in its own thread."""
    manifest = fcs.viewer_assign(fcs.viewer_manifest(str(run), show=False),
                                 [{'name': 'only'}], show=False)
    session = {'gates': [{'name': 'only'}], 'mapping': 'per_specimen', 'out': str(tmp_path),
               'samples': [{'index': i, 'specimen': row['Specimen'], 'sample': row['Sample'],
                            'file': row['File'], 'gate': 0, 'verdict': None}
                           for i, (_, row) in enumerate(manifest.iterrows())]}
    handler = fcs._viewer_handler(session, list(manifest['Path']), b'<!DOCTYPE html>page',
                                  str(tmp_path), show=False)
    httpd = socketserver.ThreadingTCPServer(('127.0.0.1', 0), handler)
    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    yield f'http://127.0.0.1:{httpd.server_address[1]}', tmp_path, manifest
    httpd.shutdown()
    httpd.server_close()


def _get(url):
    with urllib.request.urlopen(url) as res:
        return res.status, res.read()


def test_server_hands_out_the_page_the_run_and_the_files(served):
    url, _, manifest = served
    assert _get(url + '/')[1] == b'<!DOCTYPE html>page'
    session = json.loads(_get(url + '/session.json')[1])
    assert len(session['samples']) == len(manifest)
    assert session['samples'][0]['specimen'] == 'Plate 1'
    sample = _get(url + '/fcs/0')[1]
    assert sample[:6] == b'FCS3.1'
    assert len(sample) == os.path.getsize(manifest.loc[0, 'Path'])


@pytest.mark.parametrize('route', ['/fcs/9999', '/fcs/../secret', '/anything-else'])
def test_server_serves_nothing_but_the_run_it_was_given(served, route):
    url, _, _ = served
    with pytest.raises(urllib.error.HTTPError) as err:
        _get(url + route)
    assert err.value.code == 404


def _post(url, body, kind='application/json'):
    request = urllib.request.Request(url, data=body, headers={'Content-Type': kind},
                                     method='POST')
    with urllib.request.urlopen(request) as res:
        return res.status, json.loads(res.read())


def test_server_writes_the_gates_and_the_results_the_page_saves(served):
    url, out, _ = served
    status, body = _post(url + '/gates?name=gates.json', b'{"name": "only"}')
    assert status == 200 and body['path'] == str(out / 'gates.json')
    assert json.loads((out / 'gates.json').read_text())['name'] == 'only'
    _post(url + '/results?name=results.csv', b'Sample,Events\nSample1,120\n', 'text/csv')
    assert (out / 'results.csv').read_text().startswith('Sample,Events')


def test_server_keeps_a_saved_file_inside_the_folder_it_was_given(served):
    url, out, _ = served
    _, body = _post(url + '/gates?name=' + urllib.parse.quote('../../escaped.json'), b'{}')
    assert body['path'] == str(out / 'escaped.json')
    assert (out / 'escaped.json').is_file()


def test_server_refuses_a_gates_file_that_is_not_json(served):
    url, out, _ = served
    with pytest.raises(urllib.error.HTTPError) as err:
        _post(url + '/gates?name=bad.json', b'not json at all')
    assert err.value.code == 400
    assert not (out / 'bad.json').exists()


# --------------------------------------------------------------------------- #
# the gate library: gate_add(), gate_rm(), gate_default(), gate_role(),
# gate_load() & library_json()
# --------------------------------------------------------------------------- #
@pytest.fixture
def library(tmp_path, monkeypatch):
    """a gate library of its own, so a test never reads or writes the real one."""
    monkeypatch.setattr(fcs.config, 'CONFIG_FILE', str(tmp_path / 'cfg' / '.config.json'))
    os.makedirs(tmp_path / 'cfg', exist_ok=True)
    return tmp_path


def _lib_gate(tmp_path, name, **extra):
    path = tmp_path / f'{name}.json'
    path.write_text(json.dumps(dict({'name': name, 'P1': {'pts': [[0, 0]]}}, **extra)))
    return str(path)


def test_library_starts_empty_and_a_run_with_no_default_auto_fits(library):
    assert fcs.gate_list(show=False).empty
    assert fcs.gate_default(show=False) == ([], 'normal_bubble')
    assert fcs.gate_load(show=False) == []


def test_a_gate_added_keeps_its_name_and_comes_back_out(library):
    fcs.gate_add(_lib_gate(library, 'normal'), show=False)
    assert list(fcs.gate_list(show=False)['Name']) == ['normal']
    assert os.path.isfile(fcs.gate_path('normal'))
    assert [g['name'] for g in fcs.gate_load(['normal'])] == ['normal']


def test_a_gate_can_be_renamed_on_the_way_in(library):
    fcs.gate_add(_lib_gate(library, 'normal'), name='clean wells', show=False)
    assert list(fcs.gate_list(show=False)['Name']) == ['clean wells']


def test_a_sample_s_own_gate_is_kept_as_a_plain_gate(library):
    path = _lib_gate(library, 'one off', specimen='Plate 1', sample='A1')
    fcs.gate_add(path, show=False)
    with open(fcs.gate_path('one off')) as handle:
        stored = json.load(handle)
    assert 'specimen' not in stored and 'sample' not in stored


def test_a_file_of_several_gates_contributes_every_one(library):
    path = library / 'pair.json'
    path.write_text(json.dumps([{'name': 'normal'}, {'name': 'bubble'}]))
    fcs.gate_add(str(path), show=False)
    assert sorted(fcs.gate_list(show=False)['Name']) == ['bubble', 'normal']
    with pytest.raises(ValueError, match='keep their own names'):
        fcs.gate_add(str(path), name='both', show=False)


def test_the_role_a_gate_holds_is_the_slot_it_sits_in(library):
    fcs.gate_add(_lib_gate(library, 'normal'), role='normal', show=False)
    fcs.gate_add(_lib_gate(library, 'bubble'), role='bubble', show=False)
    roles = dict(zip(fcs.gate_list(show=False)['Name'], fcs.gate_list(show=False)['Role']))
    assert roles == {'normal': 'normal', 'bubble': 'bubble'}
    assert fcs.gate_default(show=False) == (['normal', 'bubble'], 'normal_bubble')
    assert [g['name'] for g in fcs.gate_load()] == ['normal', 'bubble']


def test_a_bubble_role_does_not_slide_into_the_empty_clean_slot(library):
    fcs.gate_add(_lib_gate(library, 'bubble'), role='bubble', show=False)
    names, _ = fcs.gate_default(show=False)
    assert names == [None, 'bubble']
    assert dict(zip(fcs.gate_list(show=False)['Name'],
                    fcs.gate_list(show=False)['Role']))['bubble'] == 'bubble'
    with pytest.raises(ValueError, match='no gate for the clean wells'):
        fcs.gate_load()


def test_removing_the_clean_gate_leaves_the_bubble_gate_where_it_was(library):
    fcs.gate_add(_lib_gate(library, 'normal'), role='normal', show=False)
    fcs.gate_add(_lib_gate(library, 'bubble'), role='bubble', show=False)
    fcs.gate_rm('normal', show=False)
    names, _ = fcs.gate_default(show=False)
    assert names == [None, 'bubble']          # a hole, not a promotion
    assert dict(zip(fcs.gate_list(show=False)['Name'],
                    fcs.gate_list(show=False)['Role'])) == {'bubble': 'bubble'}


def test_removing_the_last_gate_of_the_default_shortens_it(library):
    fcs.gate_add(_lib_gate(library, 'normal'), role='normal', show=False)
    fcs.gate_add(_lib_gate(library, 'bubble'), role='bubble', show=False)
    fcs.gate_rm('bubble', show=False)
    assert fcs.gate_default(show=False)[0] == ['normal']


def test_a_role_moves_a_gate_rather_than_listing_it_twice(library):
    fcs.gate_add(_lib_gate(library, 'normal'), role='normal', show=False)
    fcs.gate_role('normal', 'bubble', show=False)
    assert fcs.gate_default(show=False)[0] == [None, 'normal']
    fcs.gate_role('normal', None, show=False)
    assert fcs.gate_default(show=False)[0] == []


def test_the_default_refuses_a_gate_the_library_does_not_hold(library):
    with pytest.raises(ValueError, match='No gate named'):
        fcs.gate_default(['nothing'], show=False)
    with pytest.raises(ValueError, match='Unknown role'):
        fcs.gate_role('nothing', 'sideways', show=False)
    with pytest.raises(FileNotFoundError):
        fcs.gate_rm('nothing', show=False)


def test_the_mapping_is_remembered_beside_the_default(library):
    fcs.gate_add(_lib_gate(library, 'a'), show=False)
    fcs.gate_default(['a'], mapping='per_specimen', show=False)
    assert fcs.gate_default(show=False) == (['a'], 'per_specimen')
    with pytest.raises(ValueError, match='Unknown gate mapping'):
        fcs.gate_default(mapping='per_plate', show=False)


def test_library_json_sends_every_gate_whole_with_its_role(library):
    fcs.gate_add(_lib_gate(library, 'normal'), role='normal', show=False)
    out = fcs.library_json()
    assert out['default'] == ['normal'] and out['mapping'] == 'normal_bubble'
    assert out['dir'] == fcs.gate_dir()
    assert out['gates'][0]['name'] == 'normal'
    assert out['gates'][0]['role'] == 'normal'
    assert out['gates'][0]['gate']['P1']['pts'] == [[0, 0]]


def _request(url, method, body=None, kind='application/json'):
    request = urllib.request.Request(url, data=body, method=method,
                                     headers={'Content-Type': kind} if body else {})
    with urllib.request.urlopen(request) as res:
        return res.status, json.loads(res.read())


@pytest.fixture
def served_library(served, library):
    """the viewer's server with a gate library of its own behind it."""
    return served


def test_server_reads_the_library_back_out(served_library):
    url, _, _ = served_library
    assert json.loads(_get(url + '/library.json')[1])['gates'] == []
    fcs.gate_add({'name': 'normal', 'P1': {'pts': [[0, 0]]}}, role='normal', show=False)
    out = json.loads(_get(url + '/library.json')[1]) # read again, not cached from startup
    assert [g['name'] for g in out['gates']] == ['normal']
    assert out['default'] == ['normal']


def test_server_saves_a_gate_the_page_drew_into_the_library(served_library):
    url, _, _ = served_library
    status, body = _request(url + '/library?name=' + urllib.parse.quote('drawn by hand'),
                            'POST', json.dumps({'name': 'ignored', 'P1': {'pts': [[1, 2]]}}).encode())
    assert status == 200
    assert [g['name'] for g in body['gates']] == ['drawn by hand']
    assert fcs.gate_load(['drawn by hand'])[0]['P1']['pts'] == [[1, 2]]


def test_server_sets_and_clears_a_role_without_the_rest_of_the_library(served_library):
    url, _, _ = served_library
    fcs.gate_add({'name': 'normal'}, show=False)
    fcs.gate_add({'name': 'bubble'}, show=False)
    _request(url + '/library/role?name=bubble&role=bubble', 'POST')
    _, body = _request(url + '/library/role?name=normal&role=normal', 'POST')
    assert body['default'] == ['normal', 'bubble']
    _, body = _request(url + '/library/role?name=normal&role=', 'POST')
    assert body['default'] == [None, 'bubble']


def test_server_deletes_a_gate_and_answers_with_what_is_left(served_library):
    url, _, _ = served_library
    fcs.gate_add({'name': 'normal'}, role='normal', show=False)
    fcs.gate_add({'name': 'spare'}, show=False)
    status, body = _request(url + '/library?name=spare', 'DELETE')
    assert status == 200 and [g['name'] for g in body['gates']] == ['normal']
    assert not os.path.isfile(fcs.gate_path('spare'))


def test_server_refuses_library_calls_it_cannot_make_sense_of(served_library):
    url, _, _ = served_library
    for call in [(url + '/library?name=x', 'POST', b'not json at all'),
                 (url + '/library?name=x', 'POST', b'"a string, not a gate"'),
                 (url + '/library/role?name=missing&role=sideways', 'POST', None),
                 (url + '/library?name=missing', 'DELETE', None)]:
        with pytest.raises(urllib.error.HTTPError) as err:
            _request(call[0], call[1], call[2])
        assert err.value.code == 400
    assert fcs.gate_list(show=False).empty


# --------------------------------------------------------------------------- #
# a saved session, and the gated events written back out
# --------------------------------------------------------------------------- #
def _session(run, out):
    """what the page sends the server when its Save session button is pressed."""
    manifest = fcs.viewer_manifest(str(run), show=False)
    return {'run': os.path.basename(str(run)), 'mapping': 'per_specimen', 'out': str(out),
            'channels': {'fsc_a': 'FSC-A', 'b530': 'B530-A'}, 'axis_log10_min': 1.5,
            'axis_limits': 'full',
            'gates': [{'name': 'normal', 'P1': {'pts': [[1, 2], [3, 4], [5, 2]]}}],
            'samples': [{'index': i, 'specimen': row['Specimen'], 'sample': row['Sample'],
                         'file': row['File'], 'gate': 0, 'verdict': 'clean', 'override': None}
                        for i, (_, row) in enumerate(manifest.iterrows())]}


def test_a_session_points_at_the_files_instead_of_copying_them(run, tmp_path):
    out = tmp_path / 'out'
    out.mkdir()
    manifest = fcs.viewer_manifest(str(run), show=False)
    path = fcs.session_write(_session(run, out), list(manifest['Path']), str(run))
    assert os.path.dirname(path) == fcs.session_dir(str(run))
    assert path.endswith(fcs.SESSION_EXT)
    raw = json.loads(open(path).read())
    # every path is written relative to the .fcsv, so the run folder can be moved whole
    assert raw['samples'][0]['path'] == os.path.join('..', 'Plate 1', 'Sample1.fcs')
    assert 'index' not in raw['samples'][0]
    assert raw['out'] == os.path.join('..', 'out')
    # the events stay in the FCS files, so what a session costs follows the sample count,
    # not how long the run was: a few hundred bytes a sample whatever the files hold
    assert os.path.getsize(path) < 1024 * len(manifest)
    assert 'FCS3.1' not in open(path).read()


def test_a_session_read_back_resolves_every_path(run, tmp_path):
    out = tmp_path / 'out'
    out.mkdir()
    manifest = fcs.viewer_manifest(str(run), show=False)
    fcs.session_write(_session(run, out), list(manifest['Path']), str(run))
    back = fcs.session_read(str(run), show=False) # a folder takes its newest session
    assert [x['path'] for x in back['samples']] == list(manifest['Path'])
    assert back['out'] == str(out)
    assert back['axis_limits'] == 'full'


def test_a_session_drops_a_sample_whose_file_has_moved_away(run, tmp_path, capsys):
    manifest = fcs.viewer_manifest(str(run), show=False)
    path = fcs.session_write(_session(run, tmp_path), list(manifest['Path']), str(run))
    os.remove(manifest['Path'].iloc[0])
    back = fcs.session_read(path, show=True)
    assert len(back['samples']) == len(manifest) - 1
    assert 'Sample1' in capsys.readouterr().out


def test_sessions_are_listed_newest_first_by_their_own_names(run, tmp_path):
    manifest = fcs.viewer_manifest(str(run), show=False)
    for name in ('260101_000000', '261231_235959', '260615_120000'):
        fcs.session_write(_session(run, tmp_path), list(manifest['Path']), str(run), name=name)
    found = [os.path.basename(f) for f in fcs.session_list(str(run), show=False)]
    assert found == ['261231_235959.fcsv', '260615_120000.fcsv', '260101_000000.fcsv']
    assert fcs.session_read(str(run), show=False)['file'].endswith('261231_235959.fcsv')


def test_the_viewer_opens_on_a_saved_session_instead_of_reading_the_run_again(run, tmp_path,
                                                                             monkeypatch):
    manifest = fcs.viewer_manifest(str(run), show=False)
    saved = _session(run, tmp_path)
    saved['samples'][2]['override'] = {'name': 'its own', 'P1': {'pts': [[9, 9]]}}
    saved['samples'][2]['gate'] = 0
    path = fcs.session_write(saved, list(manifest['Path']), str(run))

    seen = {}
    def stop(state, paths, page, out, show):
        seen.update(state=state, paths=paths, out=out)
        raise SystemExit
    monkeypatch.setattr(fcs, '_viewer_handler', stop)
    monkeypatch.setattr(fcs, 'fcs_glitch', lambda *a, **k: pytest.fail('a saved session already knows'))
    with pytest.raises(SystemExit):
        fcs.viewer(pt=path, browser=False, show=False)
    assert seen['state']['opened'] == os.path.basename(path)
    assert seen['paths'] == list(manifest['Path'])
    assert seen['out'] == str(tmp_path)
    # the sample that was gated on its own carries its gate along, named for that sample
    own = [g for g in seen['state']['gates'] if g.get('sample')]
    assert len(own) == 1 and own[0]['specimen'] == 'Plate 1'


def test_the_save_routes_write_where_the_page_asks(served, tmp_path):
    url, out, _ = served
    where = tmp_path / 'elsewhere'
    for route, name, body, kind in (
            ('/gates', 'g.json', b'{"name": "x"}', 'application/json'),
            ('/results', 'r.csv', b'Sample,Events\n', 'text/csv'),
            ('/results', 'plot.png', b'\x89PNG\r\n\x1a\n', 'image/png')):
        status, got = _request(url + route + '?name=' + name + '&dir=' +
                               urllib.parse.quote(str(where)), 'POST', body, kind)
        assert status == 200
        assert got['path'] == str(where / name)   # the folder is made on the way
        assert open(got['path'], 'rb').read() == body
    assert not (out / 'g.json').exists()          # and the out folder is left alone


def test_a_save_folder_whose_parent_is_missing_is_refused(served, tmp_path):
    url, _, _ = served
    with pytest.raises(urllib.error.HTTPError) as e:
        _request(url + '/results?name=r.csv&dir=' +
                 urllib.parse.quote(str(tmp_path / 'no' / 'such' / 'place')), 'POST', b'x', 'text/csv')
    assert e.value.code == 400


def test_a_save_with_no_folder_still_lands_in_the_out_folder(served):
    url, out, _ = served
    status, got = _request(url + '/results?name=r.csv&dir=', 'POST', b'x', 'text/csv')
    assert status == 200 and got['path'] == str(out / 'r.csv')


def test_the_server_writes_and_reads_a_session(served, run):
    url, tmp_path, manifest = served
    status, body = _request(url + '/session', 'POST',
                            json.dumps(_session(run, tmp_path)).encode())
    assert status == 200 and os.path.isfile(body['path'])
    listed = json.loads(_get(url + '/sessions.json')[1])
    assert [x['name'] for x in listed] == [os.path.basename(body['path'])]
    back = json.loads(_get(url + '/session/' + os.path.basename(body['path']))[1])
    assert [x['path'] for x in back['samples']] == list(manifest['Path'])


def _open(run, tmp_path, monkeypatch, **kwargs):
    """start the viewer, grab what it would have served, & stop before the socket opens."""
    seen = {}
    def stop(state, paths, page, out, show):
        seen.update(state=state, paths=paths, out=out)
        raise SystemExit
    monkeypatch.setattr(fcs, '_viewer_handler', stop)
    monkeypatch.setattr(fcs, 'fcs_glitch', lambda df, *a, **k: df.assign(Verdict='clean'))
    with pytest.raises(SystemExit):
        fcs.viewer(browser=False, show=False, **kwargs)
    return seen


def test_a_run_comes_back_up_on_the_newest_saved_session(run, tmp_path, monkeypatch):
    manifest = fcs.viewer_manifest(str(run), show=False)
    old = _session(run, tmp_path)
    old['gates'] = [{'name': 'last night', 'P1': {'pts': [[1, 2], [3, 4], [5, 2]]}}]
    older = fcs.session_write(old, list(manifest['Path']), str(run), name='250101_000000.fcsv')
    new = dict(old, gates=[{'name': 'this morning', 'P1': {'pts': [[0, 0], [1, 1], [2, 0]]}}])
    fcs.session_write(new, list(manifest['Path']), str(run), name='250102_000000.fcsv')
    seen = _open(run, tmp_path, monkeypatch, pt=str(run))
    assert seen['state']['opened'] == '250102_000000.fcsv' # the newest, not the first found
    assert [g['name'] for g in seen['state']['gates']] == ['this morning']
    assert os.path.isfile(older) # and nothing was moved or rewritten to do it


@pytest.mark.parametrize('kwargs, why', [
    ({'fresh': True}, 'the run was told to start fresh'),
    ({'gates': 'named.json'}, 'the run was handed its gates'),
])
def test_a_run_that_says_what_it_wants_is_not_given_a_session(run, tmp_path, monkeypatch,
                                                              kwargs, why):
    manifest = fcs.viewer_manifest(str(run), show=False)
    fcs.session_write(_session(run, tmp_path), list(manifest['Path']), str(run))
    if 'gates' in kwargs:
        kwargs['gates'] = str(tmp_path / 'named.json')
        open(kwargs['gates'], 'w').write(json.dumps({'name': 'named', 'P1': {'pts': [[1, 1]]}}))
    seen = _open(run, tmp_path, monkeypatch, pt=str(run), **kwargs)
    assert not seen['state']['opened'], why


def test_files_named_one_by_one_are_the_run_a_session_does_not_replace(run, tmp_path,
                                                                       monkeypatch):
    manifest = fcs.viewer_manifest(str(run), show=False)
    fcs.session_write(_session(run, tmp_path), list(manifest['Path']), str(run))
    two = list(manifest['Path'])[:2] # the session names 24; these 2 are what was asked for
    seen = _open(run, tmp_path, monkeypatch, pt=two)
    assert not seen['state']['opened'] and seen['paths'] == two


def test_a_session_whose_files_have_moved_away_is_passed_over(run, tmp_path, monkeypatch):
    manifest = fcs.viewer_manifest(str(run), show=False)
    good = _session(run, tmp_path)
    fcs.session_write(good, list(manifest['Path']), str(run), name='250101_000000.fcsv')
    stale = fcs.session_write(good, list(manifest['Path']), str(run), name='250102_000000.fcsv')
    raw = json.loads(open(stale).read()) # the newest names files that are not there any more
    for sample in raw['samples']:
        sample['path'] = sample['path'].replace('.fcs', '.gone.fcs')
    open(stale, 'w').write(json.dumps(raw))
    seen = _open(run, tmp_path, monkeypatch, pt=str(run))
    assert seen['state']['opened'] == '250101_000000.fcsv' # so the next newest is taken


def test_a_run_with_no_saved_session_opens_on_the_library(run, tmp_path, monkeypatch):
    seen = _open(run, tmp_path, monkeypatch, pt=str(run))
    assert not seen['state']['opened'] and len(seen['paths']) == 24


def test_a_session_opened_in_the_page_serves_the_files_the_run_never_held(run, tmp_path):
    """the viewer started on nothing still opens a saved session, files and all."""
    manifest = fcs.viewer_manifest(str(run), show=False)
    saved = fcs.session_write(_session(run, tmp_path), list(manifest['Path']), str(run))
    paths = []  # the run was started with no -i, so the server holds no file at all
    session = {'gates': [], 'mapping': 'per_specimen', 'out': str(tmp_path),
               'root': str(run), 'samples': []}
    handler = fcs._viewer_handler(session, paths, b'page', str(tmp_path), show=False)
    httpd = socketserver.ThreadingTCPServer(('127.0.0.1', 0), handler)
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    url = f'http://127.0.0.1:{httpd.server_address[1]}'
    try:
        back = json.loads(_get(url + '/session/' + os.path.basename(saved))[1])
        # every sample comes back with the index the page asks for its events by
        assert [x['index'] for x in back['samples']] == list(range(len(manifest)))
        assert paths == list(manifest['Path'])
        first = _get(url + '/fcs/0')[1]
        assert first[:6] == b'FCS3.1'
        assert len(first) == os.path.getsize(manifest.loc[0, 'Path'])
    finally:
        httpd.shutdown()
        httpd.server_close()


def test_a_session_opened_twice_does_not_serve_the_same_file_twice(served, run):
    """the run already holds these files, so opening the session names them where they are."""
    url, tmp_path, manifest = served
    saved = fcs.session_write(_session(run, tmp_path), list(manifest['Path']), str(run))
    name = os.path.basename(saved)
    first = json.loads(_get(url + '/session/' + name)[1])
    again = json.loads(_get(url + '/session/' + name)[1])
    assert [x['index'] for x in first['samples']] == list(range(len(manifest)))
    assert [x['index'] for x in again['samples']] == [x['index'] for x in first['samples']]


def test_viewer_page_opens_a_session_onto_a_run_that_holds_none_of_its_files():
    page = open(fcs.viewer_html()).read()
    # a sample the run never held is built from the index the server just gave it
    assert "if (!t && isFinite(x.index))" in page
    assert "url: 'fcs/' + x.index" in page and 'if (grew.length) addSamples(grew)' in page


def test_viewer_page_names_the_gates_with_no_sample_picked():
    page = open(fcs.viewer_html()).read()
    # reading s.gateIdx with no sample selected is what broke opening a session from the page
    assert 'pick a sample to see which one it is on' in page
    assert 'this sample opened on' in page


def test_the_viewer_can_rebind_a_named_port_at_once(run, monkeypatch):
    seen = {}
    def grab(state, paths, page, out, show):
        seen['ok'] = True
        raise SystemExit
    monkeypatch.setattr(fcs, '_viewer_handler', grab)
    # the first server is still holding the socket open when the second asks for it
    first = socketserver.TCPServer(('127.0.0.1', 0), server.BaseHTTPRequestHandler)
    port = first.server_address[1]
    first.server_close()
    with pytest.raises(SystemExit): # it binds rather than raising "address already in use"
        fcs.viewer(pt=str(run), port=port, browser=False, show=False)
    assert seen['ok']


def test_the_gated_events_are_written_as_their_own_fcs_file(run, tmp_path):
    source = str(run / 'Plate 1' / 'Sample1.fcs')
    events = fcs.fcs_read(source)
    keep = np.zeros(len(events), bool)
    keep[::3] = True
    out = str(tmp_path / 'gated' / 'Plate 1' / 'Sample1.fcs')
    assert fcs.fcs_subset(source, keep, out) == int(keep.sum())
    back = fcs.fcs_read(out)
    assert len(back) == int(keep.sum())
    assert list(back.columns) == list(events.columns)
    assert np.allclose(back.to_numpy(), events[keep].to_numpy(), rtol=1e-5)
    # the run keywords travel, so a gated file still says how much was drawn
    assert back.attrs['keywords']['$SRC'] == 'Plate 1'
    assert back.attrs['keywords']['$TOT'] == str(int(keep.sum())) # but not the stale counts


def test_a_gate_that_kept_nothing_is_refused_rather_than_written(run, tmp_path):
    source = str(run / 'Plate 1' / 'Sample1.fcs')
    with pytest.raises(ValueError, match='kept no events'):
        fcs.fcs_subset(source, np.zeros(120, bool), str(tmp_path / 'empty.fcs'))


def test_the_server_lays_the_gated_files_out_the_way_the_run_is(served, run):
    url, tmp_path, manifest = served
    paths = list(manifest['Path'])
    samples = []
    for i in (0, len(paths) - 1): # 1 well from each specimen
        n = len(fcs.fcs_read(paths[i]))
        mask = bytearray((n + 7) // 8)
        for ev in range(0, n, 2):
            mask[ev >> 3] |= 1 << (ev & 7)
        samples.append({'index': i, 'specimen': manifest['Specimen'].iloc[i],
                        'sample': manifest['Sample'].iloc[i], 'n': n,
                        'mask': base64.b64encode(bytes(mask)).decode()})
    status, body = _request(url + '/export', 'POST', json.dumps(
        {'dir': str(tmp_path / 'gated'), 'population': 'P3', 'samples': samples}).encode())
    assert status == 200
    assert len(body['files']) == 2 and body['events'] == sum(
        (s['n'] + 1) // 2 for s in samples)
    assert os.path.basename(os.path.dirname(body['files'][0])) == 'Plate_1'
    assert os.path.basename(body['files'][0]) == 'Sample1.fcs'
    assert os.path.dirname(os.path.dirname(body['files'][0])) == str(tmp_path / 'gated' /
                                                                     os.path.basename(body['dir']))


def test_the_export_refuses_a_folder_whose_parent_is_not_there(served):
    url, tmp_path, _ = served
    with pytest.raises(urllib.error.HTTPError) as e:
        _request(url + '/export', 'POST', json.dumps(
            {'dir': str(tmp_path / 'no' / 'such' / 'place'), 'samples': []}).encode())
    assert e.value.code == 400
