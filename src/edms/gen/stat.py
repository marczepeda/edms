''' 
Module: stat.py
Author: Marc Zepeda
Created: 2024-08-26
Description: Statistics

Usage:
[Statistics]
- gmean(): returns the geometric mean of the positive values
- describe(): returns descriptive statistics for numerical columns in a DataFrame
- difference(): computes the appropriate statistical test(s) and returns the p-value(s)
- correlation(): returns a correlation matrix
- weighted_correlation(): computes the weighted correlation
- group_stats(): computes statistics per group & merges them back onto the original dataframe

[Statistics & Plotting]
- corr_line(): compute linear regression line and add it to the scatter plot 
- weighted_corr_line(): compute weighted linear regression line and add it to the scatter plot

[Comparison]
- compare(): computes FC, pval, and log transformations relative to a specified condition
- odds_ratio(): computes odds ratio relative to a specified condition (OR = (A/B)/(C/D))
- zscore(): Z-score `FC` within each `cond_col` using stats computed from rows where `var_col == var`.

[Reproducibility]
- replicate_variance(): computes pooled within-replicate variance for values measured 1-3 times
- replication_bias(): tests whether replicated entities differ from singletons, and whether within-group noise depends on replicate count
- icc_oneway(): one-way random effects ICC(1,1) for values measured 1-3 times
- group_variance(): computes within-group variance for values measured 1-3 times
- shrink_estimates(): computes empirical Bayes (BLUP) entity estimates shrunk toward the grand mean
- compare_designs(): compares a condition three ways when several designs measure one entity (pooled counts recommended)
'''

# Import packages
import os
import itertools
import pandas as pd
import numpy as np
from scipy.stats import skew, kurtosis, ttest_ind, ttest_rel, f_oneway, ttest_ind, ttest_rel, mannwhitneyu, wilcoxon, rankdata, fisher_exact, spearmanr, f, norm
from statsmodels.stats.multicomp import pairwise_tukeyhsd
from statsmodels.stats.anova import AnovaRM
from statsmodels.stats.multitest import multipletests
from . import io, tidy as t, plot as p

# Statistics
def gmean(values, warn: bool=True) -> float:
    '''
    gmean(): returns the geometric mean of the positive values

    Parameters:
    values (series | array | list): values to summarize
    warn (bool, optional): report how many values were dropped (Default: True)

    Dependencies: pandas & numpy

    Note: exp(mean(log(x))) is only defined for x > 0, so non-positive & non-finite values are
          dropped rather than taken as 0 or NaN. That makes the geometric mean a statistic over
          a subset, which is why the dropped count is worth reading: a channel whose events are
          mostly at or below 0 (an unstained control, or a compensated channel) returns a
          geometric mean over the few positive events left, not over the population. Returns
          NaN when nothing positive remains.
    '''
    values = pd.to_numeric(pd.Series(list(values)), errors='coerce').to_numpy(dtype=float)
    total = len(values)
    values = values[np.isfinite(values) & (values > 0)]
    dropped = total - len(values)

    if warn and dropped > 0:
        print(f'Warning: dropped {dropped} of {total} non-positive or non-finite value(s) from the geometric mean.')
    if len(values) == 0:
        if warn: print('Warning: no positive values left; the geometric mean is NaN.')
        return float('nan')
    return float(np.exp(np.log(values).mean()))

def describe(df: pd.DataFrame | str, cols:list=[], group:str='', file:str=None) -> pd.DataFrame:
    ''' 
    describe(): returns descriptive statistics for numerical columns in a DataFrame
    
    Parameters:
    df (dataframe | str): pandas dataframe (or file path)
    cols (list, optional): list of numerical columns to compute statistics
    group (str, optional): column name to split tidy dataframes
    file (str, optional): output file path
    
    Dependencies: pandas, numpy, scipy.stats, & io
    '''
    # Get dataframe from file path if needed
    if type(df)==str:
        df = io.get(pt=df)
    else:
        df = df.copy()
    
    if group!='': df = df.pivot(columns=group) # Splits tidy dataframe
    if len(cols)>0: df = df[cols] # Isolate specified columns

    # Compute descriptive statistics
    descriptive = pd.DataFrame()
    if group !='': descriptive[group] = [multindex for multindex in df.mean().keys()] # Group
    descriptive['mean'] = df.mean().reset_index(drop=True) # Mean
    descriptive['median'] = df.median().reset_index(drop=True) # Median
    descriptive['variance'] = df.var().reset_index(drop=True) # Variance
    descriptive['std_dev'] = df.std().reset_index(drop=True) # Standard Deviation
    descriptive['mad'] = df.apply(lambda x: np.median(np.abs(x - x.median()))).reset_index(drop=True) # Median Absolute Deviation
    descriptive['min'] = df.min().reset_index(drop=True) # Minimum
    descriptive['max'] = df.max().reset_index(drop=True) # Maximum
    descriptive['range'] = [ma - mi for ma,mi in t.zip_cols(descriptive,['max','min'])] # Range
    descriptive['skewness'] = df.apply(lambda x: skew(x, nan_policy='omit')).reset_index(drop=True) # Skewness
    descriptive['kurtosis'] = df.apply(lambda x: kurtosis(x, nan_policy='omit')).reset_index(drop=True) # Kurtosis
    descriptive['count'] = df.count().reset_index(drop=True) # Count (non-missing observations)
    descriptive['sum'] = df.sum().reset_index(drop=True) # Sum
    descriptive['25%'] = df.quantile(0.25).reset_index(drop=True)  # Quantiles (25%, 50%, 75%)
    descriptive['50%'] = df.quantile(0.50).reset_index(drop=True)
    descriptive['75%'] = df.quantile(0.75).reset_index(drop=True)

    # Save & return descriptive statistics
    if file is not None:
        io.save(obj=descriptive, file=file)  
    return descriptive

def difference(df: pd.DataFrame | str, data_col: str, compare_col: str, compare: list,
               same: bool=False, para: bool=True, alpha: float=0.05, within_cols:list=[], method:str='holm',
               file: str=None) -> pd.DataFrame:
    ''' 
    difference(): computes the appropriate statistical test(s) and returns the p-value(s)
    
    Parameters:
    df (dataframe | str): tidy dataframe (or file path)
    data_col (str): data column name
    compare_col (str): comparisons column name
    compare (list): list of comparisons
    same (bool, optional): same (True) or different (False) subjects
    para (bool, optional): parameteric (True) or nonparametric (False)
    alpha (float, optional): significance level for the test (Default: 0.05)
    within_cols (list, optional): list of column names corresponding to different conditions or time points with the same subject (optional; para=True, same=True)
    method (str, optional): multiple hypothesis testing correction method (Default: holm)
    file (str, optional): output file path

    Dependencies: pandas, scipy.stats, statsmodels.stats & io
    '''
    # Get dataframe from file path if needed
    if type(df)==str:
        df = io.get(pt=df)
    else:
        df = df.copy()

    if not same: # Different samples

        if para==True: # Data that follows a normal distribution

            if len(compare)==2: # Comparing 2 samples

                # Student's T Test Calculation
                print('Statistical Test: Student\'s T-test \n - Only use if you have two groups or if you are comparing just two of the n groups and are not concerned about inflating the Type I error rate (e.g., False Positives).')
                t_stat, p_value = ttest_ind(*(df[df[compare_col]==comp][data_col] for comp in compare))
                if p_value<alpha: null='reject'
                else: null='fail to reject'
                inference = pd.DataFrame({'test':['Student\'s T-test'],
                                          'comparison': [','.join(compare)], 
                                          'p_value': [p_value],
                                          'null_hypothesis':[null]})
            
            elif len(compare)>2: # Comparing more than 2 samples
                
                # 1-way Anova Test
                print('Statistical Test: 1-way Anova\n - If you want to compare all three groups simultaneously to determine if there is a significant difference in their means.\n - If the ANOVA finds a significant difference, then perform post-hoc tests to determine which specific groups differ from each other.')
                f_stat, p_value = f_oneway(*(df[df[compare_col]==comp][data_col] for comp in compare))
                if p_value<alpha: null='reject'
                else: null='fail to reject'
                inference = pd.DataFrame({'test':['1-way Anova Test'],
                                            'comparison': [','.join(compare)],
                                            'p_value':[p_value],
                                            'null_hypothesis': [null]})
                
                # Tukey's Honestly Significant Difference Test
                print('Statistical Test: Tukey\'s Honestly Significant Difference (HSD) Test\n - To control for Type-I error, adjust the significance threshold (α) to account for the number of tests.\n - Use with equal group sizes.')
                df2 = pd.concat([df[df[compare_col]==comp] for comp in compare]).reset_index(drop=True) # Only include specified data
                tukey_result = pairwise_tukeyhsd(df2[data_col], df2[compare_col], alpha=alpha)
                tukey_df = pd.DataFrame(data=tukey_result._results_table.data[1:], columns=tukey_result._results_table.data[0])
                inference = pd.concat([inference,
                                       pd.DataFrame({'test':['Tukey\'s HSD Test']*len(tukey_df['group1']),
                                                     'comparison': [','.join([tukey_df.iloc[i]['group1'],tukey_df.iloc[i]['group2']]) for i in range(len(tukey_df))], 
                                                     'p_value': tukey_df['p-adj'],
                                                     'null_hypothesis': ['reject' if p_adj<alpha else 'fail to reject' for p_adj in tukey_df['p-adj']]})]).reset_index(drop=True)
                
                # Multiple Hypothesis Correction for Student's T Test
                print(f'Statistical Test: Student\'s Paired T-test ({method} correction) \n - To control for Type-I error, adjust the significance threshold (α) to account for the number of tests.\n - Use with unequal group sizes.')
                tests = list(itertools.combinations(df2[compare_col].unique(), 2)) # Generate all comparisons from unique conditions
                p_values = [] # Perform pairwise t-tests
                comparisons = []
                for (cond1, cond2) in tests:
                    t_stat, p_value = ttest_ind(df2[df2[compare_col] == cond1][data_col], df2[df2[compare_col] == cond2][data_col])
                    p_values.append(p_value)
                    comparisons.append(','.join([cond1,cond2]))
                corrected_p_values = list(multipletests(p_values, method=method)[0]) # Apply Bonferroni correction
                inference = pd.concat([inference,
                                        pd.DataFrame({'test':[f'Student\'s T-test ({method} correction)']*len(tests),
                                                        'comparison': comparisons, 
                                                        'p_value': p_values,
                                                        'null_hypothesis':['reject' if corrected_p_value else 'fail to reject' for corrected_p_value in corrected_p_values]})]).reset_index(drop=True)
            
            else: raise ValueError('Invalid compare. List needs to contain 2 or more strings')

        else: # Data that does not follow a normal distribution

            # Mann Whitney U Test
            print(f'Statistical Test: Mann Whitney U Test ({method} correction)\n - The Mann-Whitney U test is a non-parametric test used to compare differences between two independent groups when the dependent variable is either ordinal or continuous, but not normally distributed.')
            df2 = pd.concat([df[df[compare_col]==comp] for comp in compare]).reset_index(drop=True) # Only include specified data
            tests = list(itertools.combinations(df2[compare_col].unique(), 2)) # Generate all test comparisons from unique conditions
            p_values = []
            comparisons = []
            for (cond1, cond2) in tests:
                u_stat, p_value = mannwhitneyu(df2[df2[compare_col] == cond1][data_col], df2[df2[compare_col] == cond2][data_col], alternative='two-sided')
                p_values.append(p_value)
                comparisons.append(','.join([cond1,cond2]))
            corrected_p_values = list(multipletests(p_values, method=method)[0]) # Apply Bonferroni correction
            inference = pd.DataFrame({'test':['Mann Whitney U Test' if len(tests)==1 else f'Mann Whitney U Test ({method} correction)']*len(tests),
                                        'comparison': comparisons, 
                                        'p_value': p_values,
                                        'null_hypothesis':['reject' if corrected_p_value else 'fail to reject' for corrected_p_value in corrected_p_values]})

    else: # Same sample

        if para==True:  # Data that follows a normal distribution

            if len(compare)==2: # Comparing 2 related (paired) samples
                
                # Student's Paired T-test
                print('Statistical Test: Paired Student\'s T-test \n - Only use if you have two groups or if you are comparing just two of the n groups and are not concerned about inflating the Type I error rate (e.g., False Positives).\n - Assumes the two groups are related or paired, meaning that each data point in one group has a corresponding data point in the other group.')
                t_stat, p_value = ttest_rel(*(df[df[compare_col]==comp][data_col] for comp in compare))
                if p_value<alpha: null='reject'
                else: null='fail to reject'
                inference = pd.DataFrame({'test':['Paired Student\'s T-test'],
                                            'comparison': [','.join(compare)], 
                                            'p_value': [p_value],
                                            'null_hypothesis':[null]})

            elif len(compare)>2: # Comparing 2 or more related (paired) samples
                
                # Repeated Anova
                print('Statistical Test: Repeated 1-way Anova\n - Use repeated measures ANOVA when you have multiple measurements from the same subjects or units under different conditions or time points.\n - It is particularly useful when the goal is to reduce error variability and account for within-subject correlations, thereby increasing the power of the test.')
                df2 = pd.concat([df[df[compare_col]==comp] for comp in compare]).reset_index(drop=True) # Only include specified data
                anova = AnovaRM(data=df2, depvar=data_col, subject=compare_col,within=within_cols)
                anova_result = anova.fit()
                anova_df = anova_result.summary().tables[0]
                inference = pd.DataFrame({'test':['Repeated Anova']*len(within_cols),
                                            'comparison': [','.join(compare) + f'; Within = {w}' for w in within_cols], 
                                            'p_value': [p_val for p_val in anova_df['Pr > F']],
                                            'null_hypothesis':['reject' if p_val<alpha else 'fail to reject' for p_val in anova_df['Pr > F']]})


                # Multiple Hypotheis Correction for Student's Paired T-test
                print(f'Statistical Test: Student\'s Paired T-test ({method} correction) \n - To control for Type-I error, adjust the significance threshold (α) to account for the number of tests.')
                for w in within_cols: # Iterate through within subject columns
                    tests = list(itertools.combinations(df2[w].unique(), 2)) # Generate all pairwise comparisons from unique conditions
                    p_values = [] # Perform pairwise t-tests
                    comparisons = []
                    for (cond1, cond2) in tests:
                        t_stat, p_value = ttest_rel(df2[df2[w] == cond1][data_col], df2[df2[w] == cond2][data_col])
                        p_values.append(p_value)
                        comparisons.append(','.join(compare) + f'; Within = {w}; ' + ','.join([cond1,cond2]))
                    corrected_p_values = list(multipletests(p_values, method=method)[0]) # Apply Bonferroni correction
                    inference = pd.concat([inference,
                                            pd.DataFrame({'test':[f'Student\'s Paired T-test ({method} correction)']*len(tests),
                                                            'comparison': comparisons, 
                                                            'p_value': p_values,
                                                            'null_hypothesis':['reject' if corrected_p_value else 'fail to reject' for corrected_p_value in corrected_p_values]})]).reset_index(drop=True)

            else: raise ValueError('Invalid compare. List needs to contain 2 or more strings')

        else: # Data that does not follow a normal distribution

            # Wilcoxon Signed-Rank Test
            print(f'Statistical Test: Wilcoxon Signed-Rank Test ({method} correction) \n - To control for Type-I error, adjust the significance threshold (α) to account for the number of tests.')
            df2 = pd.concat([df[df[compare_col]==comp] for comp in compare]).reset_index(drop=True) # Only include specified data
            tests = list(itertools.combinations(df2[compare_col].unique(), 2)) # Generate all pairwise comparisons from unique conditions
            p_values = [] # Perform pairwise t-tests
            comparisons = []
            for (cond1, cond2) in tests:
                w_stat, p_value = wilcoxon(df2[df2[compare_col] == cond1][data_col], df2[df2[compare_col] == cond2][data_col])
                p_values.append(p_value)
                comparisons.append(','.join([cond1,cond2]))
            corrected_p_values = list(multipletests(p_values, method=method)[0]) # Apply Bonferroni correction
            inference = pd.DataFrame({'test':['Wilcoxon Signed-Rank Test' if len(tests)==1 else f'Wilcoxon Signed-Rank Test ({method} correction)']*len(tests),
                                        'comparison': comparisons, 
                                        'p_value': p_values,
                                        'null_hypothesis':['reject' if corrected_p_value else 'fail to reject' for corrected_p_value in corrected_p_values]})
    
    # Save & return descriptive statistics
    if file is not None:
        io.save(obj=inference, file=file)  
    return inference

def correlation(df: pd.DataFrame | str, var_cols: list=[], value_cols: list=[], method: str='pearson', numeric_only: bool=True,
                plot: bool=True, file_data:str=None, file_plot:str=None, **kwargs_plot) -> pd.DataFrame:
    ''' 
    correlation(): returns a correlation matrix & plot
    
    Parameters:
    df (dataframe | str): pandas dataframe (or file path)
    var_cols (list, optional): list of 2 variable column names for tidy dataframe (optional; pivot table index & column)
    value_cols (list, optional): list of numerical column names to compute statistics; single column name for tidy dataframe (optional)
    method (str, optional): pearson, spearman, or kendall (Default: pearson)
    numeric_only (bool, optional): only calculates correlations for numeric columns (Default: True)
    plot (bool, optional): generate correlation matrix plot (Default: True)
    file_data (str, optional): output data file path (e.g., .csv)
    file_plot (str, optional): output plot file path (e.g., .pdf)
    kwargs_plot (dict, optional): plotting keyword arguments
    
    Depedencies: pandas, io
    '''
    # Get dataframe from file path if needed
    if type(df)==str:
        df = io.get(pt=df)
    else:
        df = df.copy()

    if (len(var_cols)==2)&(len(value_cols)==1): df = df.pivot(index=var_cols[0],columns=var_cols[1],values=value_cols[0]) # Splits tidy dataframe
    elif len(value_cols)>=1: df = df[value_cols] # Isolate specified columns for non-tidy dataframe
    df_corr = df.corr(method=method,numeric_only=numeric_only) # Correlation matrix with specified method

    # Plot, save & return correlation matrix
    if plot == True:
        p.heat(df=df_corr, cbar_label=method, file=file_plot, **kwargs_plot)
    if file_data is not None:
        io.save(obj=df_corr, file=file_data, id=True)
    return df_corr

def weighted_correlation(df: pd.DataFrame | str, x: str, y: str, weight: str=None,
                        method: str='pearson') -> float:
    ''' 
    weighted_correlation(): computes the weighted correlation
    
    Parameters:
    df (dataframe | str): pandas dataframe (or file path)
    x (str): first variable column name
    y (str): second variable column name
    weight (str, optional): weights column name (Default: None)
    method (str, optional): pearson, spearman, or kendall (Default: pearson)
    
    Dependencies: numpy
    '''
    # Get dataframe from file path if needed
    if type(df)==str:
        df = io.get(pt=df)
    else:
        df = df.copy()
    
    if weight is None: # Unweighted correlation
        weight ='__weight__'
        df[weight] = [1]*len(df)

    def weighted_pearson(x, y, w):
        ''' 
        weighted_pearson() Compute weighted Pearson correlation coefficient
        '''
        x = np.asarray(x, dtype=float)
        y = np.asarray(y, dtype=float)
        w = np.asarray(w, dtype=float)

        # normalize weights (optional but numerically nicer)
        w = w / w.sum()

        mx = np.sum(w * x)
        my = np.sum(w * y)

        cov_xy = np.sum(w * (x - mx) * (y - my))
        sx = np.sqrt(np.sum(w * (x - mx)**2))
        sy = np.sqrt(np.sum(w * (y - my)**2))

        return cov_xy / (sx * sy)

    if method == 'pearson':
        return weighted_pearson(df[x], df[y], df[weight])

    elif method == 'spearman':
        x = np.asarray(df[x], dtype=float)
        y = np.asarray(df[y], dtype=float)
        w = np.asarray(df[weight], dtype=float)

        # rank the data (average ranks for ties, like standard Spearman)
        rx = rankdata(x, method="average")
        ry = rankdata(y, method="average")

        return weighted_pearson(rx, ry, w)
    
    elif method == 'kendall':
        x = np.asarray(df[x], dtype=float)
        y = np.asarray(df[y], dtype=float)
        n = len(x)
        w = np.asarray(df[weight], dtype=float)

        num = 0.0
        den_x = 0.0
        den_y = 0.0

        for i in range(n - 1):
            for j in range(i + 1, n):
                wxw = w[i] * w[j]

                sx = np.sign(x[i] - x[j])
                sy = np.sign(y[i] - y[j])

                # skip pairs tied in x or y (no ordering information)
                if sx == 0 or sy == 0:
                    continue

                num += wxw * sx * sy      # +wxw for concordant, -wxw for discordant
                den_x += wxw * (sx**2)    # == wxw
                den_y += wxw * (sy**2)    # == wxw

        if den_x == 0 or den_y == 0:
            return np.nan

        return num / np.sqrt(den_x * den_y)

    else:
        raise ValueError(f"Invalid method: {method}. Choose 'pearson', 'spearman', or 'kendall'.")

# Statistics & Plotting
def corr_line(df: pd.DataFrame, x: str, y: str, ax=None, 
                color='black', linestyle='--', linewidth=1, alpha=0.5):
    ''' 
    corr_line(): compute linear regression line and add it to the scatter plot 

    Parameters:
    df (pandas.DataFrame): dataframe with x and y data
    x (str): x data column
    y (str): y data column
    ax (matplotlib.axes.Axes, optional): Axes object to plot on
    color (str, optional): line color (Default: 'black')
    linestyle (str, optional): line style (Default: '--')
    linewidth (int, optional): line width (Default: 1)
    alpha (float, optional): transparency level (Default: 0.5)
    '''
    x = np.asarray(df[x], dtype=float)
    y = np.asarray(df[y], dtype=float)

    # Fit slope (b) and intercept (a)
    b, a = np.polyfit(x, y, 1)

    # Make line
    xx = np.linspace(x.min(), x.max(), 200)
    yy = a + b * xx

    if ax is not None:
        ax.plot(xx, yy, color=color, linestyle=linestyle, linewidth=linewidth, alpha=alpha)
    return a, b

def weighted_corr_line(df: pd.DataFrame, x: str, y: str, weight: str, ax=None, 
                        color='black', linestyle='--', linewidth=1, alpha=0.5):
    '''
    weighted_corr_line(): compute weighted linear regression line and add it to the scatter plot

    Parameters:
    df (pandas.DataFrame): dataframe with x, y, and weight data
    x (str): x data column
    y (str): y data column
    weight (str): weight data column
    ax (matplotlib.axes.Axes, optional): Axes object to plot on
    color (str, optional): line color (Default: 'black')
    linestyle (str, optional): line style (Default: '--')
    linewidth (int, optional): line width (Default: 1)
    alpha (float, optional): transparency level (Default: 0.5)
    '''
    x = np.asarray(df[x], float)
    y = np.asarray(df[y], float)
    w = np.asarray(df[weight], float)

    # Normalize weights
    w = w / w.sum()

    # Weighted means
    mx = np.sum(w * x)
    my = np.sum(w * y)

    # Weighted slope
    b = np.sum(w * (x - mx) * (y - my)) / np.sum(w * (x - mx)**2)

    # Weighted intercept
    a = my - b * mx

    # Plot the line
    xx = np.linspace(x.min(), x.max(), 200)
    yy = a + b * xx

    if ax is not None:
        ax.plot(xx, yy, color=color, linestyle=linestyle, linewidth=linewidth, alpha=alpha)
    return a, b

def group_stats(df: pd.DataFrame | str, group, value_cols=[], stats: list=['count','mean','std'],
                keep_values: bool=False, dedupe: bool=False, ddof: int=1, label: str='',
                prefix_sep: str='_', file: str=None) -> pd.DataFrame:
    '''
    group_stats(): computes statistics per group & merges them back onto the original dataframe

    Parameters:
    df (dataframe | str): pandas dataframe (or file path)
    group (str | list): column name(s) to group by
    value_cols (str | list, optional): numerical column name(s) to summarize
                                       (Default: []; all numeric columns not in group)
    stats (list, optional): statistics per value column (Default: ['count','mean','std'];
                            options: count, mean, median, std, var, sem, min, max, sum,
                            gmean, gmean_n, or any pandas aggregation name)
    keep_values (bool, optional): keep the original value column(s) (Default: False)
    dedupe (bool, optional): drop duplicate rows after merging (Default: False)
    ddof (int, optional): delta degrees of freedom for std, var, & sem (Default: 1)
    label (str, optional): tag inserted into the new column names (i.e., mean_<label>_<col>);
                           use it to keep repeated calls on the same value column distinct
    prefix_sep (str, optional): separator between the statistic and the column name (Default: '_')
    file (str, optional): output file path

    Dependencies: pandas, numpy, & io

    Note: `gmean` is the geometric mean over the positive values only & `gmean_n` counts them,
          so count - gmean_n is how many the geometric mean left out. std/var/sem return NaN for groups of 1 at ddof=1 (correct: a single observation has
          no spread). `count` is included by default so those groups are visible. Dropping the
          value columns (keep_values=False) leaves one identical row per original observation;
          set dedupe=True for one row per group. Repeated calls on the same value column
          collide and get pandas' _x/_y suffixes unless you pass distinct labels.
    '''
    # Get dataframe from file path if needed
    if type(df) == str:
        df = io.get(pt=df)
    else:
        df = df.copy()

    if type(group) == str: group = [group]
    if type(value_cols) == str: value_cols = [value_cols]
    if len(value_cols) == 0: # Default to every numeric column that is not a grouping column
        value_cols = [col for col in df.select_dtypes(include=np.number).columns if col not in group]

    # Map statistic names to aggregations (ddof-aware where it matters)
    fns = {'count': 'count', 'mean': 'mean', 'median': 'median', 'min': 'min', 'max': 'max', 'sum': 'sum',
           'std': lambda s: s.std(ddof=ddof),
           'var': lambda s: s.var(ddof=ddof),
           'sem': lambda s: s.std(ddof=ddof) / np.sqrt(s.count()),
           'gmean': lambda s: gmean(s, warn=False), # Quiet per group; gmean_n shows what it used
           'gmean_n': lambda s: int((pd.to_numeric(s, errors='coerce') > 0).sum())}

    # Aggregate per group, then flatten (value_col, stat) to stat_value_col
    agg = df.groupby(group, dropna=False)[value_cols].agg(
        [(stat, fns.get(stat, stat)) for stat in stats])
    tag = f'{label}{prefix_sep}' if label else ''
    agg.columns = [f'{stat}{prefix_sep}{tag}{col}' for col, stat in agg.columns]
    agg = agg.reset_index()

    # Merge back onto the original rows
    out = df if keep_values else df.drop(columns=value_cols)
    out = pd.merge(out, agg, how='left', on=group)
    if dedupe: out = out.drop_duplicates().reset_index(drop=True)

    # Save & return dataframe
    if file is not None:
        io.save(obj=out, file=file)
    return out

# Comparison
def compare(df: pd.DataFrame | str, sample: str, cond: str, cond_comp: str, 
            var: str, count: str, pseudocount: int=1, alternative: str='two-sided', replicate: str = None,
            column_prefix: str = '', file: str = None, verbose: bool = False) -> pd.DataFrame:
    ''' 
    compare(): computes FC, pval, and log transformations relative to a specified condition

    Parameters:
    df (dataframe | str): tidy dataframe (or file path)
    sample (str): sample column name
    cond (str): condition column name
    cond_comp (str): condition for comparison group
    var (str): variable column name
    count (str): count column name
    pseudocount (int, optional): pseudocount to avoid log(0) & /0 (Default: 1)
    replicate (str, optional): replicate column name (optional; if provided, computes statistics for each sample separately and then aggregates by condition)
    alternative (str, optional): alternative hypothesis for statistical test ('two-sided', 'less', or 'greater'; Default: 'two-sided')
    column_prefix (str, optional): prefix for new columns (Default: '')
    file (str, optional): output file path
    verbose (bool, optional): print progress to console (Default: False)
    '''
    # Get dataframe from file path if needed
    if isinstance(df, str):
        df = io.get(pt=df)
    else:
        df = df.copy()

    # Validate column prefix
    if not isinstance(column_prefix, str):
        raise ValueError("column_prefix must be a string")
    elif column_prefix != '' and not column_prefix.endswith('_'):
        column_prefix += '_'
    
    # Rename count column with prefix for clarity
    new_count_col = f'{column_prefix}{count}'
    if new_count_col != count and new_count_col in df.columns:
        raise ValueError(f"Column name '{new_count_col}' already exists in df. Please choose a different column_prefix or count column name to avoid conflicts.")
    df.rename(columns={count: new_count_col}, inplace=True)

    # Validate replicate column
    if replicate is not None:
        if replicate not in df.columns: # Replicate column exists
            raise ValueError(f"replicate column '{replicate}' not found in df")
        
        # Even number of replicates per condition
        df_replicate_vc = df[replicate].value_counts().reset_index()
        df_replicate_vc_1 = df_replicate_vc.iloc[0]['count']
        if any(df_replicate_vc['count'] != df_replicate_vc_1):
            raise ValueError(f"Unequal number of replicates per condition in replicate column '{replicate}'")    

    
    # Add pseudocount to avoid log(0) & compute scaled counts
    if verbose: 
        print(f'Add pseudocount ({pseudocount}) to avoid log(0) & compute scaled counts')
    if pseudocount < 0:
        raise ValueError("pseudocount must be a non-negative integer")
    elif pseudocount == 0:
        print("Warning: pseudocount of 0 may lead to log(0) and divide-by-zero errors")
    df[f'{column_prefix}pc'] = pseudocount

    # Get metadata
    meta_cols = list(df.columns)
    if f'{column_prefix}{count}' not in meta_cols: # Validate count column
        raise ValueError(f"count column '{column_prefix}{count}' not found in df")
    meta_cols.remove(f'{column_prefix}{count}')

    exclude_meta = {sample, cond, var}
    if replicate is not None:
        exclude_meta.add(replicate)

    meta_cols = [c for c in meta_cols if c not in exclude_meta]    

    # Compute per-sample library-normalized values
    dc = t.split(df=df, key=sample)

    # Find largest sample depth
    sample_totals = {
        s: float(df_sample[f'{column_prefix}{count}'].sum())
        for s, df_sample in dc.items()
    }
    max_count_total = max(sample_totals.values())

    if max_count_total <= 0:
        raise ValueError("All samples have total count of 0")

    df[f'{column_prefix}pc'] = pseudocount
    df[f'{column_prefix}max_count_total'] = max_count_total

    for s, df_sample in dc.items():
        count_total = sample_totals[s]
        n_rows = int(df_sample.shape[0])

        if count_total > 0:
            # Normalize counts to the largest library size
            dc[s][f'{column_prefix}{count}_scaled'] = [
                c / count_total * max_count_total
                for c in df_sample[f'{column_prefix}{count}']
            ]
        else:
            dc[s][f'{column_prefix}{count}_scaled'] = [0.0] * n_rows

        # Add pseudocount after scaling to common library size
        dc[s][f'{column_prefix}{count}_scaled_pc'] = [
            c_scaled + pseudocount
            for c_scaled in dc[s][f'{column_prefix}{count}_scaled']
        ]

    if replicate is None: # Aggregate version

        if verbose: 
            print('Aggregate version:\nGroup samples by condition & compute averages')

        df_cond_stat = pd.DataFrame()
        # Define aggregation dictionary dynamically
        agg_dict = {}
        for col in meta_cols: # Include metadata columns as sets
            agg_dict[col] = lambda x: set(
                tuple(i) if isinstance(i, list) else i for i in x
            )
        # Include mean, list, variance, and count of values for transparency and downstream analyses
        agg_dict[f'{column_prefix}{count}'] = list
        agg_dict[f'{column_prefix}{count}_scaled_pc'] = [list, 'mean', 'var', 'count']

        # Join samples back into 1 dataframe and split by condition
        for c, df_cond in t.split(df=t.join(dc=dc, col=sample), key=cond).items():
            if verbose: 
                print(c)

            # Group by variable and aggregate; keep grouping key as a column
            df_cond_agg = df_cond.groupby(by=var, as_index=False).agg(agg_dict)
            df_cond_agg.columns = ['_'.join(col).strip('_') for col in df_cond_agg.columns]
            for col in df_cond_agg.columns:
                if '_<lambda>' in col:
                    if any(isinstance(item, str) for item in df_cond_agg.iloc[0][col]):
                        ls = []
                        for s in df_cond_agg[col]: 
                            ls.append([s_ if isinstance(s_, str) else str(s_) for s_ in s])
                        df_cond_agg[col] = [','.join(sorted(l)) for l in ls]
                    else:
                        df_cond_agg[col] = [sorted(s) for s in df_cond_agg[col]]
            df_cond_agg.columns = df_cond_agg.columns.str.replace('_<lambda>', '', regex=True)
            df_cond_agg[cond] = c
            df_cond_stat = pd.concat([df_cond_stat, df_cond_agg]).reset_index(drop=True)
        
        # Fold change & p-value relative comparison group
        if verbose: 
            print(f'Compute FC & pval relative to {cond_comp}:')
        df_stat = pd.DataFrame()
        df_comp = df_cond_stat[df_cond_stat[cond] == cond_comp]
        df_other = df_cond_stat[df_cond_stat[cond] != cond_comp]
        
        # Only evaluate variables present in both the comparison group and the other groups
        vars_in_both = sorted(set(df_other[var].tolist()).intersection(set(df_comp[var].tolist())))
        for v in vars_in_both:
            if verbose: 
                print(f'{v}')
            df_other_edit = df_other[df_other[var] == v].copy()
            df_comp_edit = df_comp[df_comp[var] == v].copy()

            # If the comparison group has no rows for this variable, skip
            if df_comp_edit.empty:
                continue
            
            # Carry through comparison counts for transparency
            df_other_edit[f'{column_prefix}{count}_list_{cond_comp}'] = [df_comp_edit.iloc[0][f'{column_prefix}{count}_list']] * df_other_edit.shape[0]
            df_other_edit[f'{column_prefix}{count}_scaled_pc_list_{cond_comp}'] = [df_comp_edit.iloc[0][f'{column_prefix}{count}_scaled_pc_list']] * df_other_edit.shape[0]
            df_other_edit[f'{column_prefix}{count}_scaled_pc_mean_{cond_comp}'] = [df_comp_edit.iloc[0][f'{column_prefix}{count}_scaled_pc_mean']] * df_other_edit.shape[0]
            df_other_edit[f'{column_prefix}{count}_scaled_pc_var_{cond_comp}'] = [df_comp_edit.iloc[0][f'{column_prefix}{count}_scaled_pc_var']] * df_other_edit.shape[0]
            df_other_edit[f'{column_prefix}{count}_scaled_pc_count_{cond_comp}'] = [df_comp_edit.iloc[0][f'{column_prefix}{count}_scaled_pc_count']] * df_other_edit.shape[0]

            # Combined variability for this variable
            df_other_edit[f'{column_prefix}{count}_scaled_pc_combined_relative_variability'] = [
                np.sqrt( 
                    (other_scaled_pc_var) / (other_scaled_pc_mean ** 2 * other_scaled_pc_count) + # Other group variability
                    (df_comp_edit.iloc[0][f'{column_prefix}{count}_scaled_pc_var']) / (df_comp_edit.iloc[0][f'{column_prefix}{count}_scaled_pc_mean'] ** 2 * df_comp_edit.iloc[0][f'{column_prefix}{count}_scaled_pc_count']) # Comparison group variability
                    ) 
                for other_scaled_pc_var, other_scaled_pc_mean, other_scaled_pc_count in t.zip_cols(
                    df=df_other_edit,
                    cols=[f'{column_prefix}{count}_scaled_pc_var', f'{column_prefix}{count}_scaled_pc_mean', f'{column_prefix}{count}_scaled_pc_count'])
                ]

            # Pseudocount-adjusted scaled
            df_other_edit[f'{column_prefix}FC'] = df_other_edit[f'{column_prefix}{count}_scaled_pc_mean'] / df_comp_edit.iloc[0][f'{column_prefix}{count}_scaled_pc_mean']
            df_other_edit[f'{column_prefix}log2(FC)'] = np.log2(df_other_edit[f'{column_prefix}FC'])

            # Two-sample t-tests using the adjusted per-sample values
            comp_scaled_pc_list = list(df_comp_edit.iloc[0][f'{column_prefix}{count}_scaled_pc_list'])
            ttests = [
                ttest_ind(list(other_vals), comp_scaled_pc_list, alternative=alternative)
                for other_vals in df_other_edit[f'{column_prefix}{count}_scaled_pc_list']
            ]
            df_other_edit[f'{column_prefix}pval'] = [ttest[1] for ttest in ttests]
            df_other_edit[f'{column_prefix}-log10(pval)'] = -np.log10(df_other_edit[f'{column_prefix}pval'])
            df_other_edit[f'{column_prefix}tstat'] = [ttest[0] for ttest in ttests]

            # Fill in NaN p-values for cases where both groups have zero variability (i.e., all values are the same), since t-test cannot be performed
            df_other_edit[f'{column_prefix}pval'] = df_other_edit[f'{column_prefix}pval'].fillna(value=1)
            df_other_edit[f'{column_prefix}-log10(pval)'] = df_other_edit[f'{column_prefix}-log10(pval)'].fillna(value=0)
            df_other_edit[f'{column_prefix}tstat'] = df_other_edit[f'{column_prefix}tstat'].fillna(value=0)
            
            df_stat = pd.concat([df_stat, df_other_edit])

        df_stat[f'{column_prefix}compare'] = [cond_comp] * df_stat.shape[0]
        df_stat = df_stat.sort_values(by=[cond, var]).reset_index(drop=True)

    else: # Replicate-based version
        
        if verbose: 
            print(f'Replicate-based version:\nCompute FC within replicates relative to {cond_comp}:')

        df_stat = pd.DataFrame()
        joined = t.join(dc=dc, col=sample)
        df_comp = joined[joined[cond] == cond_comp]
        df_other = joined[joined[cond] != cond_comp]

        # Pair within replicate: match on (var, replicate)
        paired = df_other.merge(
            df_comp[[var, replicate, f'{column_prefix}{count}_scaled_pc', f'{column_prefix}{count}_scaled']],
            on=[var, replicate],
            how='inner',
            suffixes=('', f'_{cond_comp}')
        )

        def paired_ttest(g):
            x = g[f'{column_prefix}{count}_scaled_pc'].astype(float)
            y = g[f'{column_prefix}{count}_scaled_pc_{cond_comp}'].astype(float)

            if len(g) < 2:
                return pd.Series({
                    f'{column_prefix}tstat': np.nan,
                    f'{column_prefix}pval': np.nan,
                })

            res = ttest_rel(x, y, alternative=alternative, nan_policy='omit')

            return pd.Series({
                f'{column_prefix}tstat': res.statistic,
                f'{column_prefix}pval': res.pvalue,
                f'{column_prefix}-log10(pval)': -np.log10(res.pvalue) if res.pvalue > 0 else np.inf,
            })
        
        # Compute FC within replicate
        eps = np.finfo(float).eps
        paired[f'{column_prefix}compare'] = cond_comp
        paired[f'{column_prefix}{count}_scaled_pc_{cond_comp}'] = paired[f'{column_prefix}{count}_scaled_pc_{cond_comp}'].astype(float)
        paired[f'{column_prefix}FC'] = paired[f'{column_prefix}{count}_scaled_pc'].astype(float) / np.maximum(paired[f'{column_prefix}{count}_scaled_pc_{cond_comp}'], eps)
        paired[f'{column_prefix}log2(FC)'] = np.log2(np.maximum(paired[f'{column_prefix}FC'].astype(float), eps))
        df_stat = paired.sort_values(by=[cond, var, replicate]).reset_index(drop=True)

        # summarize replicate variability by (cond, var)
        grp = (
            df_stat.groupby([cond, var], as_index=False)
            .agg(
                scaled_pc_mean=(f'{column_prefix}{count}_scaled_pc', 'mean'),
                scaled_pc_var=(f'{column_prefix}{count}_scaled_pc', 'var'),
                scaled_pc_count=(f'{column_prefix}{count}_scaled_pc', 'count'),
                FC_mean=(f'{column_prefix}FC', 'mean'),
                log2FC_mean=(f'{column_prefix}log2(FC)', 'mean'),
            )
        )
        
        ttest_df = (
            paired
            .groupby([cond, var])
            .apply(paired_ttest)
            .reset_index()
        )

        # NOTE: `grp`'s named-aggregation columns above (scaled_pc_mean,
        # scaled_pc_var, scaled_pc_count) are not prefixed with
        # column_prefix/count, so select/rename using those actual names.
        grp_comp = grp[grp[cond] == cond_comp][[var, 'scaled_pc_mean', 'scaled_pc_var', 'scaled_pc_count']]
        grp_comp = grp_comp.rename(columns={
            'scaled_pc_mean': f'scaled_pc_mean_{cond_comp}',
            'scaled_pc_var': f'scaled_pc_var_{cond_comp}',
            'scaled_pc_count': f'scaled_pc_n_{cond_comp}',
        })

        df_stat = grp[grp[cond] != cond_comp].merge(grp_comp, on=var, how='left').merge(ttest_df, on=[cond, var], how='left')
        df_stat[f'{column_prefix}compare'] = [cond_comp] * df_stat.shape[0]
        df_stat = df_stat.sort_values(by=[cond, var]).reset_index(drop=True)
    
    # Unpack single-value lists, tuples, and sets for clarity
    t.unpack_singleton_iterables(df=df_stat, inplace=True)
    
    # Save & return statistics dataframe
    if file is not None:
        io.save(obj=df_stat, file=file) 
    return df_stat

def odds_ratio(df: pd.DataFrame | str, cond: str, cond_comp: str, 
            var: str, var_comp: str, count: str, pseudocount: int=1,
            alternative: str='two-sided', file:str=None, verbose:bool=False) -> pd.DataFrame:
    ''' 
    odds_ratio(): computes odds ratios relative to a specified condition & variable (e.g., unedited & WT)

    Parameters:
    df (dataframe | str): tidy dataframe (or file path)
    cond (str): condition column name
    cond_comp (str): condition for comparison group
    var (str): variable column name for odds ratio computation (e.g., mut1, mut2, ..., WT)
    var_comp (str): variable name for comparison (e.g., WT)
    count (str): count column name
    pseudocount (int, optional): pseudocount to avoid /0 (Default: 1)
    alternative (str, optional): 'two-sided', 'less', or 'greater' (Default: 'two-sided')
    file (str, optional): output file path
    verbose (bool, optional): print progress to console (Default: False)
    '''
    # Get dataframe from file path if needed
    if isinstance(df, str):
        df = io.get(pt=df)
    else:
        df = df.copy()

    # Validate columns
    required_cols = [cond, var, count]
    for col in required_cols:
        if col not in df.columns:
            raise ValueError(f"Required column '{col}' not found in df")

    # Get metadata
    meta_cols = list(df.columns)
    meta_cols.remove(count)

    if verbose: 
        print(f'Combine counts across samples in the same condition & add pseudocount ({pseudocount}) to avoid /0')
    
    # Define aggregation dictionary dynamically
    agg_dict = {}
    for col in meta_cols: # Include metadata columns as sets
        agg_dict[col] = lambda x: set(
            tuple(i) if isinstance(i, list) else i for i in x
        )
    # Include count sum
    agg_dict[count] = 'sum'

    # Group by condition and variable; aggregate; keep grouping key as a column
    df = df.groupby(by=[cond, var], as_index=False).agg(agg_dict)
    for col in meta_cols:
        if any(isinstance(item, str) for item in df.iloc[0][col]):
            ls = []
            for s in df[col]: ls.append([s_ if isinstance(s_, str) else str(s_) for s_ in s])
            df[col] = [','.join(sorted(l)) for l in ls]
        else:
            df[col] = [sorted(s) for s in df[col]]
    
    # Add pseudocount to counts
    df[f'{count}+{pseudocount}'] = df[count] + pseudocount

    if verbose: 
        print(f'Split comparison groups: condition from ({var_comp}) from other variables')
    
    # Get comparison variable count and count+pseudocount for comparison condition
    df_cond_comp = df[df[cond] == cond_comp].reset_index(drop=True)
    df_cond_comp_var_comp = df_cond_comp[df_cond_comp[var] == var_comp]
    if len(df_cond_comp_var_comp) == 0:
        raise ValueError(f'No data found for condition "{cond_comp}" and variable "{var_comp}". Cannot compute odds ratio.')
    elif len(df_cond_comp_var_comp) > 1:
        raise ValueError(f'Multiple entries found for condition "{cond_comp}" and variable "{var_comp}". Ensure unique entries for odds ratio computation.')
    else:
        cond_comp_var_comp_count = df_cond_comp_var_comp[count].values[0]
        cond_comp_var_comp_count_pc = df_cond_comp_var_comp[f'{count}+{pseudocount}'].values[0]

    # Remove comparison condition from main dataframe
    df = df[df[cond] != cond_comp].reset_index(drop=True)

    if verbose: 
        print(f'Split dataframe by condition & compute odds ratio:')
    
    # Iterate through conditions 
    df_stat = pd.DataFrame()
    for c in df[cond].unique():
        
        # Isolate condition comparison dataframe
        df_cond = df[df[cond] == c].reset_index(drop=True)
        df_cond_var_comp = df_cond[df_cond[var] == var_comp]
        if len(df_cond_var_comp) == 0:
            raise ValueError(f'No data found for condition "{c}" and variable "{var_comp}". Cannot compute odds ratio.')
        elif len(df_cond_var_comp) > 1:
            raise ValueError(f'Multiple entries found for condition "{c}" and variable "{var_comp}". Ensure unique entries for odds ratio computation.')
        else:
            cond_var_comp_count = df_cond_var_comp[count].values[0]
            cond_var_comp_count_pc = df_cond_var_comp[f'{count}+{pseudocount}'].values[0]
        
        # Remove comparison variable from condition dataframe
        df_cond = df_cond[df_cond[var] != var_comp].reset_index(drop=True)

        # Include comparison counts for transparency
        df_cond[f'{count}_compare_{var_comp}'] = [cond_var_comp_count] * df_cond.shape[0]
        df_cond[f'{count}+{pseudocount}_compare_{var_comp}'] = [cond_var_comp_count_pc] * df_cond.shape[0]
        df_cond[f'{count}_compare_{cond_comp}_{var_comp}'] = [cond_comp_var_comp_count] * df_cond.shape[0]
        df_cond[f'{count}+{pseudocount}_compare_{cond_comp}_{var_comp}'] = [cond_comp_var_comp_count_pc] * df_cond.shape[0]
        df_cond[f'compare_{cond}'] = [cond_comp] * df_cond.shape[0]
        df_cond[f'compare_{var}'] = [var_comp] * df_cond.shape[0]

        # Iterate through variables within condition; compute odds ratio & pval from fisher exact test
        fe_or_ls = []
        pval_ls = []
        log2_or_ls = []
        se_log2_or_ls = []
        z_or_ls = []

        for v in df_cond[var].unique(): # Iterate through variables
            # Isolate variable & variable comparison counts
            cond_var_count_pc = df_cond[df_cond[var] == v][f'{count}+{pseudocount}'].values[0]
            try:
                cond_comp_var_count_pc = df_cond_comp[df_cond_comp[var] == v][f'{count}+{pseudocount}'].values[0]
            except IndexError:
                raise ValueError(f'No data found for condition "{cond_comp}" and variable "{v}". Cannot compute odds ratio.')
            
            # Compute fisher exact test
            fe_or, pval = fisher_exact(table=[[cond_var_count_pc, cond_var_comp_count_pc], [cond_comp_var_count_pc, cond_comp_var_comp_count_pc]],
                                        alternative=alternative)
            
            log2_or = np.log2(fe_or)
            se_log2_or = np.sqrt((1.0 / cond_var_count_pc) + (1.0 / cond_var_comp_count_pc) + (1.0 / cond_comp_var_count_pc) + (1.0 / cond_comp_var_comp_count_pc))/np.log(2)
            z_or = log2_or / se_log2_or

            fe_or_ls.append(fe_or)
            pval_ls.append(pval)
            log2_or_ls.append(log2_or)
            se_log2_or_ls.append(se_log2_or)
            z_or_ls.append(z_or)
        
        # Add results to condition dataframe
        df_cond['fisher_exact_odds_ratio'] = fe_or_ls
        df_cond['fisher_exact_pval'] = pval_ls
        df_cond['log2_fisher_exact_odds_ratio'] = log2_or_ls
        df_cond['standard_error_log2_fisher_exact_odds_ratio'] = se_log2_or_ls
        df_cond['z_score_fisher_exact_odds_ratio'] = z_or_ls

        # Append to statistics dataframe
        df_stat = pd.concat([df_stat, df_cond]).reset_index(drop=True)
    
    # Unpack single-value lists, tuples, and sets for clarity
    t.unpack_singleton_iterables(df=df_stat, inplace=True)

    # Save & return statistics dataframe
    if file is not None:
        io.save(obj=df_stat, file=file) 
    return df_stat

def zscore(
    df: pd.DataFrame | str,
    val: str,
    cond_col: str,
    var_col: str,
    var: str,
    out_col: str | None = None,
    ddof: int = 1,
    file:str=None,
) -> pd.DataFrame:
    """
    zscore(): Z-score `val` within each `cond_col` using stats computed from rows where `var_col == var`.

    For each condition:
      - baseline = rows with df[var_col] == var
      - mu, sigma computed from baseline[val]
      - z = (val - mu) / sigma applied to *all* rows in that condition

    Parameters:
    df (pd.DataFrame): Input dataframe.
    cond_col (str): Column name defining condition groups.
    val (str): Column name of values to z-score.
    var_col (str): Column name defining variable groups (used to pick baseline rows).
    var (str): The value in `var_col` used as the baseline set for mean/std.
    out_col (str, optional): Output column name (Default: f"{val}_z").
    ddof (int): Delta degrees of freedom for std (0 = population, 1 = sample).
    file (str, optional): output file path
    
    Returns: Copy of df (pd.DataFrame) with added z-score column.

    Notes:
    - If a condition has no baseline rows, output z-scores are NaN for that condition.
    - If baseline std is 0 or NaN, output z-scores are NaN for that condition.
    """
    # Get dataframe from file path if needed
    if type(df)==str:
        df = io.get(pt=df)
    else:
        df = df.copy()

    if out_col is None:
        out_col = f"{val}_z"

    required = {val, cond_col, var_col}
    missing = required - set(df.columns)
    if missing:
        raise KeyError(f"Missing required columns: {sorted(missing)}")

    out = df.copy()

    # Compute baseline mean/std per condition using only rows where var_col == var
    baseline = out.loc[out[var_col].eq(var), [cond_col, val]].copy()

    stats = (
        baseline.groupby(cond_col, dropna=False)[val]
        .agg(mu="mean", sigma=lambda s: s.std(ddof=ddof))
    )

    # Map per-condition mu/sigma back onto all rows
    out["_mu__"] = out[cond_col].map(stats["mu"])
    out["_sigma__"] = out[cond_col].map(stats["sigma"])

    denom = out["_sigma__"].replace(0, np.nan)
    out[out_col] = (out[val] - out["_mu__"]) / denom
    out.drop(columns=["_mu__", "_sigma__"], inplace=True)
    
    # Unpack single-value lists, tuples, and sets for clarity
    t.unpack_singleton_iterables(df=out, inplace=True)

    # Save & return dataframe
    if file is not None:
        io.save(obj=out, file=file)  
    return out

# Reproducibility
def replicate_variance(df: pd.DataFrame | str, var_col: str, value_col: str,
                       file: str=None) -> tuple[pd.DataFrame, pd.DataFrame]:
    '''
    replicate_variance(): computes pooled within-replicate variance for values measured 1-3 times

    Parameters:
    df (dataframe | str): pandas dataframe (or file path)
    var_col (str): column name identifying the measured entity (groups replicates)
    value_col (str): column name containing the numerical values
    file (str, optional): output file path

    Dependencies: pandas, numpy, scipy.stats, & io
    '''
    if type(df) == str:
        df = io.get(pt=df)
    else:
        df = df.copy()

    df = df.dropna(subset=[value_col])

    # Per-entity statistics (var/std use ddof=1 -> NaN for n=1, which is correct)
    g = df.groupby(var_col)[value_col]
    per = pd.DataFrame({'n': g.count(), 'mean': g.mean(),
                        'variance': g.var(), 'std_dev': g.std(),
                        'range': g.max() - g.min()}).reset_index()

    # Pool across entities with >=2 measurements, weighting by degrees of freedom
    rep = per[per['n'] >= 2]
    dof = int((rep['n'] - 1).sum())
    pooled_var = float(((rep['n'] - 1) * rep['variance']).sum() / dof)
    s_w = float(np.sqrt(pooled_var))
    grand_mean = float(rep['mean'].mean())
    crosses_zero = bool((df[value_col].min() < 0) and (df[value_col].max() > 0))

    # Does spread scale with magnitude? (rho >> 0 -> log-transform and recompute)
    rho, rho_pval = spearmanr(rep['mean'], rep['std_dev'])

    summary = pd.DataFrame({
        'entities_total': [len(per)],
        'entities_replicated': [len(rep)],
        'dof': [dof],                              # effective n, NOT the row count
        'pooled_variance': [pooled_var],
        'within_std_dev': [s_w],
        'cv': [np.nan if (crosses_zero or not grand_mean) else s_w / grand_mean], # ratio-scale only
        'repeatability_coef': [2.77 * s_w],        # 95% of replicate pairs differ by less
        'sd_vs_mean_rho': [rho],
        'sd_vs_mean_pval': [rho_pval]})

    if file is not None:
        io.save(obj=per, file=file)
    return summary, per

def replication_bias(df: pd.DataFrame | str, var_col: str, value_col: str,
                     file: str=None) -> tuple[pd.DataFrame, pd.DataFrame]:
    '''
    replication_bias(): tests whether replicated entities differ from singletons,
                        and whether within-group noise depends on replicate count

    Parameters:
    df (dataframe | str): pandas dataframe (or file path)
    var_col (str): column name identifying the group (replicates of one measurement)
    value_col (str): column name containing the numerical values
    file (str, optional): output file path

    Dependencies: pandas, numpy, scipy.stats, & io
    '''
    if type(df) == str:
        df = io.get(pt=df)
    else:
        df = df.copy()

    df = df.dropna(subset=[value_col])
    g = df.groupby(var_col)[value_col]
    per = pd.DataFrame({'n': g.count(), 'mean': g.mean(), 'variance': g.var()}).reset_index()

    # (a) Are the values of replicated entities distributed like the singletons?
    single = per.loc[per['n'] == 1, 'mean']
    repl = per.loc[per['n'] >= 2, 'mean']
    u_stat, u_pval = mannwhitneyu(repl, single, alternative='two-sided')
    rho_n, rho_n_pval = spearmanr(per['n'], per['mean'])          # does n track value?
    rho_a, rho_a_pval = spearmanr(per['n'], per['mean'].abs())    # does n track magnitude?

    # (b) Pooled within-group noise, stratified by replicate count
    rows = []
    for n_val, sub in per[per['n'] >= 2].groupby('n'):
        dof = int((sub['n'] - 1).sum())
        var = float(((sub['n'] - 1) * sub['variance']).sum() / dof)
        rows.append({'n': int(n_val), 'entities': len(sub), 'dof': dof,
                     'pooled_variance': var, 'within_std_dev': np.sqrt(var),
                     'mean': sub['mean'].mean()})
    by_n = pd.DataFrame(rows)

    # F-test comparing the two replicate strata (variance ratio, larger over smaller)
    f_stat = f_pval = np.nan
    if len(by_n) == 2:
        a, b = by_n.iloc[0], by_n.iloc[1]
        hi, lo = (a, b) if a['pooled_variance'] >= b['pooled_variance'] else (b, a)
        f_stat = hi['pooled_variance'] / lo['pooled_variance']
        f_pval = 2 * (1 - f.cdf(f_stat, hi['dof'], lo['dof']))

    summary = pd.DataFrame({
        'n_singleton': [len(single)], 'n_replicated': [len(repl)],
        'mean_singleton': [single.mean()], 'mean_replicated': [repl.mean()],
        'median_singleton': [single.median()], 'median_replicated': [repl.median()],
        'mannwhitney_u': [u_stat], 'mannwhitney_pval': [u_pval],
        'n_vs_value_rho': [rho_n], 'n_vs_value_pval': [rho_n_pval],
        'n_vs_absvalue_rho': [rho_a], 'n_vs_absvalue_pval': [rho_a_pval],
        'f_stat': [f_stat], 'f_pval': [f_pval]})

    if file is not None:
        io.save(obj=summary, file=file)
    return summary, by_n

def icc_oneway(df: pd.DataFrame | str, var_col: str, value_col: str,
               file: str=None) -> pd.DataFrame:
    '''
    icc_oneway(): one-way random effects ICC(1,1) for values measured 1-3 times

    Parameters:
    df (dataframe | str): pandas dataframe (or file path)
    var_col (str): column name identifying the group (replicates of one measurement)
    value_col (str): column name containing the numerical values
    file (str, optional): output file path

    Dependencies: pandas, numpy, & io

    Note: a variance component that cannot be estimated comes back as NaN rather than
          raising -- `var_between` with 1 entity, `var_within` with no entity measured
          twice, & `icc_1_1` whenever either is missing.
    '''
    if type(df) == str:
        df = io.get(pt=df)
    else:
        df = df.copy()

    df = df.dropna(subset=[value_col])
    g = df.groupby(var_col)[value_col]
    n_i = g.count().to_numpy()
    mean_i = g.mean().to_numpy()

    N = int(n_i.sum())
    k = len(n_i)
    grand = float(df[value_col].mean())

    ssb = float((n_i * (mean_i - grand) ** 2).sum())
    ssw = float(((df[value_col] - df[var_col].map(g.mean())) ** 2).sum())
    # Both mean squares are 0/0 in a degenerate table, & neither quantity exists to be
    # estimated there: k==1 leaves no contrast between entities, & N==k leaves no replicate
    # to measure spread within one. Each is NaN rather than an exception, so a caller handed
    # an unreplicated table still gets its table back with the unestimable parts marked.
    msb = ssb / (k - 1) if k > 1 else np.nan
    msw = ssw / (N - k) if N > k else np.nan

    n0 = (N - (n_i ** 2).sum() / N) / (k - 1) if k > 1 else np.nan # adjusted group size (unbalanced)
    if np.isfinite(msb) and np.isfinite(msw):
        var_b = max((msb - msw) / n0, 0.0)      # variance components cannot be negative
    else:
        var_b = np.nan                          # separating between from within needs both

    icc = np.nan
    if np.isfinite(var_b) and np.isfinite(msw) and (var_b + msw):
        icc = var_b / (var_b + msw)

    summary = pd.DataFrame({
        'observations': [N], 'entities': [k], 'n0': [n0],
        'var_between': [var_b], 'var_within': [msw],
        'std_between': [np.sqrt(var_b)], 'std_within': [np.sqrt(msw)],
        'icc_1_1': [icc]})

    if file is not None:
        io.save(obj=summary, file=file)
    return summary

def group_variance(df: pd.DataFrame | str, var_col: str, value_col: str,
                   ddof: int=1, d0: float=2, file: str=None) -> pd.DataFrame:
    '''
    group_variance(): computes within-group variance for values measured 1-3 times

    Parameters:
    df (dataframe | str): pandas dataframe (or file path)
    var_col (str): column name identifying the group (replicates of one measurement)
    value_col (str): column name containing the numerical values
    ddof (int, optional): 1 estimates group noise, 0 describes observed spread (Default: 1)
    d0 (float, optional): prior degrees of freedom for the moderated variance (Default: 2)
    file (str, optional): output file path

    Dependencies: pandas, numpy, & io

    Note: a variance on 1-2 degrees of freedom is extremely noisy (the 95% CI on 1 df spans
          ~0.2x to ~1000x the true value), so do not rank or threshold groups on `variance`.
          Use `variance_mod`, which shrinks each group toward the pooled variance.
    '''
    # Get dataframe from file path if needed
    if type(df) == str:
        df = io.get(pt=df)
    else:
        df = df.copy()

    df = df.dropna(subset=[value_col])
    g = df.groupby(var_col)[value_col]

    # Per-group statistics
    per = pd.DataFrame({'n': g.count(), 'mean': g.mean(),
                        'variance': g.var(ddof=ddof), 'std_dev': g.std(ddof=ddof),
                        'range': g.max() - g.min()}).reset_index()
    per.loc[per['n'] < 2, ['variance', 'std_dev', 'range']] = np.nan # undefined, not zero
    per['cv'] = per['std_dev'] / per['mean'] # only meaningful for ratio-scale values

    # Pooled variance (df-weighted) & empirical Bayes moderated per-group variance
    rep = per[per['n'] >= 2]
    pooled = float(((rep['n'] - 1) * rep['variance']).sum() / (rep['n'] - 1).sum())
    per['variance_mod'] = ((per['n'] - 1) * per['variance'].fillna(0) + d0 * pooled) / \
                          ((per['n'] - 1).clip(lower=0) + d0)
    per['std_dev_mod'] = np.sqrt(per['variance_mod'])

    # Save & return per-group statistics
    if file is not None:
        io.save(obj=per, file=file)
    return per

def shrink_estimates(df: pd.DataFrame | str, var_col: str, value_col: str,
                     ci: float=0.95, file: str=None) -> pd.DataFrame:
    '''
    shrink_estimates(): computes empirical Bayes (BLUP) entity estimates shrunk toward the
                        grand mean, plus pooled-noise error bars for the raw means

    Parameters:
    df (dataframe | str): pandas dataframe (or file path)
    var_col (str): column name identifying the group (replicates of one measurement)
    value_col (str): column name containing the numerical values
    ci (float, optional): confidence level for the error bars (Default: 0.95)
    file (str, optional): output file path

    Dependencies: pandas, numpy, scipy.stats, io, & icc_oneway()

    Note: `se` uses the pooled within-group noise rather than each group's own replicates,
          so singletons get an error bar and n=2/3 groups avoid 1-2 df noise. This is only
          valid when replication is unrelated to the measurement; check replication_bias().

    Note: `n` and `mean` are always returned. Everything downstream of a variance component
          icc_oneway() could not estimate is NaN -- with nothing measured twice there is no
          within-group noise, so no error bar and no shrinkage. A `shrink_factor` of 0 is a
          finding (the entities do not differ); NaN means the data cannot say.
    '''
    # Get dataframe from file path if needed
    if type(df) == str:
        df = io.get(pt=df)
    else:
        df = df.copy()

    df = df.dropna(subset=[value_col])

    # Variance components from the one-way random effects model
    comps = icc_oneway(df=df, var_col=var_col, value_col=value_col)
    var_b = float(comps['var_between'].iloc[0])
    var_w = float(comps['var_within'].iloc[0])
    grand = float(df[value_col].mean())
    z = norm.ppf(0.5 + ci / 2)

    # Raw group means with pooled-noise error bars
    g = df.groupby(var_col)[value_col]
    out = pd.DataFrame({'n': g.count(), 'mean': g.mean()}).reset_index()
    out['se'] = np.sqrt(var_w / out['n'])
    out['ci_lower'] = out['mean'] - z * out['se']
    out['ci_upper'] = out['mean'] + z * out['se']

    # Shrunk (BLUP) estimates: grand mean + shrink_factor*(group mean - grand mean)
    # `var_b > 0` alone would read an unestimable NaN as 0 & shrink every entity all the
    # way onto the grand mean -- the loudest possible answer from the least information.
    # Keep the 2 apart: 0 means the entities really do not differ, NaN means nobody can say.
    if not (np.isfinite(var_b) and np.isfinite(var_w)):
        out['shrink_factor'] = np.nan
    elif var_b > 0:
        out['shrink_factor'] = var_b / (var_b + var_w / out['n'])
    else:
        out['shrink_factor'] = 0.0
    out['shrunk'] = grand + out['shrink_factor'] * (out['mean'] - grand)
    out['shrunk_se'] = np.sqrt(out['shrink_factor'] * var_w / out['n'])
    out['shrunk_ci_lower'] = out['shrunk'] - z * out['shrunk_se']
    out['shrunk_ci_upper'] = out['shrunk'] + z * out['shrunk_se']

    # Save & return entity estimates
    if file is not None:
        io.save(obj=out, file=file)
    return out

def compare_designs(df: pd.DataFrame | str, sample: str, cond: str, cond_comp: str,
                    var: str, group: str, count: str, pseudocount: int=1,
                    alternative: str='two-sided', replicate: str=None,
                    column_prefix: str='', min_count: int=30, dir: str=None,
                    file_prefix: str='', verbose: bool=False) -> dict:
    '''
    compare_designs(): compares a condition three ways when several designs measure one entity

    Screens often carry more than one reagent per thing being measured -- several epegRNAs
    encoding one edit, several guides per gene, several probes per transcript. There are three
    ways to turn that into one log2FC per entity, and they are not equivalent:

      'unit'    compare() on each design separately. Answers "which REAGENT moved?".
                Keep it for reagent QC, not for the biology: at low depth a single design's
                log2FC is mostly counting noise, so designs for one entity disagree and
                single-design significance is a common false positive.

      'pooled'  sum the counts of an entity's designs, then compare(). Answers "which
                ENTITY moved?" and is the RECOMMENDED default. Pooling counts is implicitly
                a depth-weighted average, so shallow designs stop contributing noise, and it
                yields one properly powered test instead of an average of point estimates.

      'mean'    mean +/- SD of the designs' log2FC. WORST of the three: it weights a
                4-read design equally with a 4,000-read one. Returned for comparison and
                because the SD across designs is a useful corroboration flag, not because
                the mean should be used as the estimate.

    Measured on a prime-editing screen (MUZ369, 800 epegRNA / 428 edits, 3 designs for 186
    of them), scored against an independent arrayed validation panel: pooled r = -0.559,
    depth-weighted mean r = -0.559 (identical, which is the mechanism), simple mean
    r = -0.450. Pooling won in both halves of a design-balance split, so it is not merely
    "use the deepest design".

    Report 'unit' and 'pooled' together, and treat 'mean' as a diagnostic.

    Parameters:
    df (dataframe | str): tidy dataframe (or file path) with one row per design per sample
    sample (str): sample column name
    cond (str): condition column name
    cond_comp (str): condition for comparison group
    var (str): design column name (the individual reagent, e.g. epegRNA ID)
    group (str): entity column name (what the designs share, e.g. Edit)
    count (str): count column name
    pseudocount (int, optional): pseudocount to avoid log(0) & /0 (Default: 1)
    alternative (str, optional): 'two-sided', 'less', or 'greater' (Default: 'two-sided')
    replicate (str, optional): replicate column name, passed through to compare()
    column_prefix (str, optional): prefix for new columns (Default: '')
    min_count (int, optional): total reads a unit or entity needs before `enough_reads` is
        True (Default: 30). Counts that are constant across replicates have zero variance,
        which makes the t-test explode -- a design with 1 read in every comparison replicate
        and 0 in every test replicate can post the most significant p-value in a screen on
        3 reads total. A log2FC cut does not catch that; only a read floor does. This flags
        rather than drops, so nothing is silently removed.
    dir (str, optional): directory to write the four tables into
    file_prefix (str, optional): prefix for the written file names
    verbose (bool, optional): print the summary table (Default: False). The inner compare()
        calls are always quiet; they list every variable name, which buries the summary.

    Returns: dict with
      'unit'    compare() output per design, plus `group`, `reads` and `enough_reads`
      'pooled'  compare() output per entity, plus `n_design`, `reads`, `enough_reads`
                and `top_design_share`
      'mean'    per entity: `log2FC_mean`, `log2FC_sd`, `log2FC_sem`, `n_design`
      'summary' one row per level: units tested, median -log10(pval), SD of log2FC,
                plus ICC(1) of design log2FC within entity and the median share of an
                entity's reads held by its deepest design. Both diagnostics are computed
                over multi-design entities only -- a lone design trivially holds 100% of
                its entity's reads and has no within-entity variance, so including
                singletons would drag the share to 1.0 and say nothing.

    Dependencies: pandas, numpy, compare(), icc_oneway(), & io

    Note: `top_design_share` is the check that decides how much pooling actually bought.
          When one design holds nearly all of an entity's reads, the pooled value IS that
          design, and the other designs corroborate nothing -- so an entity can pass with
          three designs on paper and one in practice. Pair it with `log2FC_sd` from 'mean'.
    '''
    # Get dataframe from file path if needed
    if isinstance(df, str):
        df = io.get(pt=df)
    else:
        df = df.copy()

    for col in (sample, cond, var, group, count):
        if col not in df.columns:
            raise ValueError(f"'{col}' not in df. Columns: {list(df.columns)}")

    fc_col = f'{column_prefix}log2(FC)' if column_prefix == '' or column_prefix.endswith('_') \
        else f'{column_prefix}_log2(FC)'
    p_col = fc_col.replace('log2(FC)', '-log10(pval)')

    def _path(name):
        return None if dir is None else os.path.join(dir, f'{file_prefix}{name}.csv')

    # Reads behind each design and each entity, for the depth floor
    unit_reads = df.groupby(var)[count].sum().rename('reads')
    grp_reads = df.groupby(group)[count].sum().rename('reads')

    # ---- 'unit': every design on its own
    unit = compare(df=df, sample=sample, cond=cond, cond_comp=cond_comp, var=var,
                   count=count, pseudocount=pseudocount, alternative=alternative,
                   replicate=replicate, column_prefix=column_prefix, verbose=False)
    key = df[[var, group]].drop_duplicates(subset=[var])
    unit = unit.merge(key, on=var, how='left') if group not in unit.columns else unit
    unit = unit.merge(unit_reads, on=var, how='left')
    unit['enough_reads'] = unit['reads'].fillna(0) >= min_count

    # ---- 'pooled': sum the designs' counts, then compare
    keys = [c for c in [sample, cond, replicate, group] if c is not None]
    pooled_df = df.groupby(keys, as_index=False, dropna=False)[count].sum()
    pooled = compare(df=pooled_df, sample=sample, cond=cond, cond_comp=cond_comp,
                     var=group, count=count, pseudocount=pseudocount,
                     alternative=alternative, replicate=replicate,
                     column_prefix=column_prefix, verbose=False)
    n_design = df.groupby(group)[var].nunique().rename('n_design')
    top_share = (df.groupby([group, var])[count].sum().reset_index()
                   .groupby(group)[count]
                   .apply(lambda s: s.max() / s.sum() if s.sum() > 0 else np.nan)
                   .rename('top_design_share'))
    pooled = (pooled.merge(n_design, on=group, how='left')
                    .merge(grp_reads, on=group, how='left')
                    .merge(top_share, on=group, how='left'))
    pooled['enough_reads'] = pooled['reads'].fillna(0) >= min_count

    # ---- 'mean': average the designs' log2FC (kept for comparison)
    mean = (unit.groupby(group)[fc_col]
                .agg(log2FC_mean='mean', log2FC_sd='std', n_design='count')
                .reset_index())
    mean['log2FC_sem'] = mean['log2FC_sd'] / np.sqrt(mean['n_design'].clip(lower=1))

    # ---- summary: is pooling buying anything here?
    icc = np.nan
    multi = unit[unit[group].map(n_design).fillna(1) > 1].dropna(subset=[fc_col])
    if multi[group].nunique() >= 2:
        icc_tab = icc_oneway(df=multi, var_col=group, value_col=fc_col)
        for c in ('ICC', 'icc', 'ICC(1,1)', 'icc_1_1'):
            if c in icc_tab.columns:
                icc = float(icc_tab[c].iloc[0]); break

    # Only multi-design entities carry information here: a lone design always holds 100%
    multi_share = top_share[n_design.reindex(top_share.index).fillna(1) > 1]

    rows = []
    for level, tab in (('unit', unit), ('pooled', pooled)):
        s = tab.dropna(subset=[fc_col])
        rows.append({'level': level, 'n_tested': len(s),
                     f'median_{p_col}': round(float(s[p_col].median()), 4)
                     if p_col in s.columns else np.nan,
                     'sd_log2FC': round(float(s[fc_col].std()), 4),
                     'n_below_min_count': int((~tab['enough_reads']).sum()),
                     'icc_design_within_group': round(icc, 4) if pd.notna(icc) else np.nan,
                     'median_top_design_share': round(float(multi_share.median()), 4)
                         if len(multi_share) else np.nan})
    summary = pd.DataFrame(rows)

    if verbose:
        print(summary.to_string(index=False))

    out = {'unit': unit, 'pooled': pooled, 'mean': mean, 'summary': summary}
    if dir is not None:
        for name, tab in out.items():
            io.save(obj=tab, file=_path(name))
    return out
