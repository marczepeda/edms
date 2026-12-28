''' 
Module: plot.py
Author: Marc Zepeda
Created: 2024-08-05
Description: Plot generation

Usage:
[HTML Tooltips]
- SafeHTMLTooltip: robust HTML tooltip that safely handles missing labels/targets.
- ClickTooltip: persistent HTML tooltip that appears on point click.

[General Supporting methods]
- export_mpld3_molstar_html(): Create a standalone HTML file that combines:
    - an mpld3 interactive Matplotlib plot
    - a Mol* viewer panel for a PDB structure
- save_fig(): save static image and optionally interactive HTML or JSON via mpld3.
- re_un_cap(): replace underscores with spaces and capitalizes each word for a given string
- _fmt_name(): Match your formatter default behavior for names
- round_up_pow_10(): rounds up a given number to the nearest power of 10
- round_down_pow_10: rounds down a given number to the nearest power of 10
- log10: returns log10 of maximum value from series or 0
- move_dis_legend(): moves legend for distribution graphs
- extract_pivots(): returns a dictionary of pivot-formatted dataframes from tidy-formatted dataframe
- _is_color_list(): True when input is a sequence of matplotlib colors
- _get_cmap(): returns a matplotlib color map from a color map name or object
- palette_colors(): returns a discrete list of colors from a palette name, color map, or list of colors
- resolve_palette(): returns a seaborn-ready palette from a palette name, color map, color list, or {category: color} dictionary
- repeat_palette_cmap(): returns a list of a repeated seaborn palette or matplotlib color map
- shift_markers(): returns a list of marker styles rotated by n & cycled/truncated to the requested length
- _as_cmap(): returns a matplotlib color map from a palette name, color map, or list of colors
- _category_color_map: a dictionary mapping category names to colors for categorical plots
- _is_blank_label(): True when user did not explicitly set the axis label
- autoscale_limits(): Compute axis limits from data with proportional padding.
- log_limits(): Compute log axis limits that close in on values spanning under a decade
- autoscale_xy(): Compute x and y axis limits with proportional padding.
- _offset_density(): Compute a kernel density estimate on a shared grid for offset graphs
- _offset_stats(): Compute 1 summary statistic per offset graph baseline
- _offset_stats_relative(): Express every offset graph baseline's statistic as a % difference from a reference
- _offset_swarm_offsets(): Spread overlapping swarm points off their baseline
- _offset_cat_marks(): Draw 1 cat() style mark for 1 offset graph baseline
- log_ticks(): put a log axis' major ticks on powers of 10 & its minor ticks on the decade in between
- _minor_tick_size(): 1 log axis' default minor tick label size, a step under its major ticks
- _Log10SubsLocator: minor tick positions for a linear axis that holds log10 values
- log10_ticks(): put a log10 valued axis' major ticks on powers of 10 & its minor ticks on the decade in between
- formatter(): formats, displays, and saves plots

[Facet Handling Methods]
- _is_faceted(): True when the plot is faceted
- _subset_for_facet(): Return the appropriate subset of data for a specific facet panel
- _axis_label_for_panel(): Return the appropriate label for a specific panel based on its position
- _facet_axis_labels(): Return a dictionary of axis labels for all panels in a faceted figure
- _hide_inner_axis_labels(): Hide axis labels for inner panels in a faceted figure to reduce clutter
- _handle_panel_legend(): Add legend to the appropriate panel in a faceted figure based on user-specified legend location
- _facet_values(): Return ordered unique facet values
- _resolve_fig(): Return the figure to draw into & whether the graph method owns it
- _final_save_show(): Save/show once for the whole figure using your conventions
- _legend_proxy(): Return a new artist that looks like a legend handle from another figure
- _make_figure_legend(): Build a single shared legend for the entire figure using handles/labels from the first axis that has one
- _subplot_titles(): Return appropriate subplot titles based on user input (facet values, facet labels with values, custom titles, or none)
- _apply_formatter_on_ax(): Apply the formatter to a specific axis with the appropriate subset of data and parameters for that panel

[Graph methods]
- scat(): creates scatter plot related graphs
- cat(): creates categorical graphs
- dist(): creates distribution graphs
- heat(): creates heat plot related graphs
- stack(): creates stacked bar plot
- stack_layers(): creates a stacked bar plot whose layers are columns of 1 category's own color
- shade_color(): blend a color toward white
- vol(): creates volcano plot
- caterpillar(): creates caterpillar plot (estimates ranked along x with error bars)
- grid(): combines graph methods into 1 figure

[Color display methods]
- matplotlib_cmaps(): view all matplotlib color maps
- seaborn_palettes(): view all seaborn color palettes
'''

# Import packages
import os
import math
import pandas as pd
import seaborn as sns
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.cm as cm
import matplotlib.colors as mcolors
from matplotlib.ticker import (FuncFormatter, Locator, LogFormatterSciNotation, LogLocator,
                               MaxNLocator, MultipleLocator, NullFormatter)
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.collections import PathCollection
import numpy as np
import json
import mpld3
from scipy.stats import gaussian_kde
from pathlib import Path
import shutil
import importlib.resources as pkg_resources

from ..utils import mkdir, check_outpath
from . import io, stat as st
import edms.resources.molstar as molstar_pkg
import edms.resources.icon as icon_pkg

# HTML Tooltips
class SafeHTMLTooltip(mpld3.plugins.PluginBase):
    """
    MPLD3 plugin: robust HTML tooltip that safely handles missing labels/targets.
    Replaces the use of mpld3.plugins.PointHTMLTooltip to avoid crashes when labels/targets are null.
    """

    JAVASCRIPT = r"""
mpld3.register_plugin("safe_htmltooltip", SafeHtmlTooltipPlugin);
SafeHtmlTooltipPlugin.prototype = Object.create(mpld3.Plugin.prototype);
SafeHtmlTooltipPlugin.prototype.constructor = SafeHtmlTooltipPlugin;
SafeHtmlTooltipPlugin.prototype.requiredProps = ["id"];
SafeHtmlTooltipPlugin.prototype.defaultProps = {
    labels: [],
    targets: [],
    hoffset: 0,
    voffset: 10
};

function SafeHtmlTooltipPlugin(fig, props) {
    mpld3.Plugin.call(this, fig, props);
}

SafeHtmlTooltipPlugin.prototype.draw = function() {
    var obj = mpld3.get_element(this.props.id, this.fig);

    if (!obj) {
        console.warn("SafeHtmlTooltipPlugin: no mpld3 element with id", this.props.id);
        return;
    }

    // Always use arrays, never null
    var labels  = Array.isArray(this.props.labels)  ? this.props.labels  : [];
    var targets = Array.isArray(this.props.targets) ? this.props.targets : [];

    var tooltip = d3.select("body").append("div")
        .attr("class", "mpld3-tooltip")
        .style("position", "absolute")
        .style("z-index", "10")
        .style("visibility", "hidden");

    obj.elements()
        .on("mouseover", function(d, i){
            if (!labels.length || !labels[i]) return;
            tooltip.html(labels[i])
                   .style("visibility", "visible");
        })
        .on("mousemove", function(d, i){
            tooltip
                .style("top",  d3.event.pageY + this.props.voffset + "px")
                .style("left", d3.event.pageX + this.props.hoffset + "px");
        }.bind(this))
        .on("mousedown.callout", function(d, i){
            // Only try to open if we actually have a target URL
            if (!targets.length || !targets[i]) return;
            window.open(targets[i], "_blank");
        })
        .on("mouseout", function(d, i){
            tooltip.style("visibility", "hidden");
        });
};
"""

    def __init__(self, points, labels, targets=None, hoffset=0, voffset=10):
        """
        Parameters
        ----------
        points : matplotlib PathCollection
            The scatter/collection artist to which the tooltips are attached.
        labels : sequence
            HTML strings, one per point.
        targets : sequence, optional
            Optional list of URLs to open on mousedown; may be empty or None.
        hoffset, voffset : int, optional
            Pixel offsets for tooltip position.
        """
        if targets is None:
            targets = []

        # Normalize labels to strings and handle NaNs gracefully
        labels_list = []
        for v in labels:
            if v is None or (isinstance(v, float) and math.isnan(v)):
                labels_list.append("")
            else:
                labels_list.append(str(v))

        self.points = points
        self.labels = labels_list
        self.targets = list(targets)

        self.dict_ = dict(
            type="safe_htmltooltip",
            id=mpld3.plugins.get_id(points),
            labels=self.labels,
            targets=self.targets,
            hoffset=hoffset,
            voffset=voffset,
        )


# Persistent click-to-toggle tooltip plugin for MPLD3
class ClickTooltip(mpld3.plugins.PluginBase):
    """MPLD3 plugin: persistent HTML tooltip that appears on point click.

    Clicking a point shows its label in a tooltip that remains visible
    until another point is clicked. Clicking a point with an empty label
    hides the tooltip.
    """

    JAVASCRIPT = r"""
mpld3.register_plugin("clicktooltip", ClickTooltipPlugin);
ClickTooltipPlugin.prototype = Object.create(mpld3.Plugin.prototype);
ClickTooltipPlugin.prototype.constructor = ClickTooltipPlugin;
ClickTooltipPlugin.prototype.requiredProps = ["id"];
ClickTooltipPlugin.prototype.defaultProps = {
    labels: [],
    hoffset: 0,
    voffset: 10
};

function ClickTooltipPlugin(fig, props) {
    mpld3.Plugin.call(this, fig, props);
}

ClickTooltipPlugin.prototype.draw = function() {
    var obj = mpld3.get_element(this.props.id, this.fig);

    if (!obj) {
        console.warn("ClickTooltip: no mpld3 element with id", this.props.id);
        return;
    }

    var labels = Array.isArray(this.props.labels) ? this.props.labels : [];
    var hoffset = this.props.hoffset || 0;
    var voffset = this.props.voffset || 10;

    // Single tooltip div that we reuse for every click
    var tooltip = d3.select("body").append("div")
        .attr("class", "mpld3-tooltip")
        .style("position", "absolute")
        .style("z-index", "10")
        .style("visibility", "hidden");

    // Click on a point: show/hide tooltip & stop event so the background
    // handler does not immediately hide it.
    obj.elements().on("click", function(d, i) {
        if (d3.event && typeof d3.event.stopPropagation === "function") {
            d3.event.stopPropagation();
        }

        // d3.v3/v5 pattern: `d3.event` holds the mouse event
        var label = labels.length > i ? labels[i] : "";
        if (label == null) label = "";
        label = String(label);

        var hasLabel = label.trim().length > 0;

        if (hasLabel) {
            tooltip.html(label)
                   .style("visibility", "visible")
                   .style("top",  (d3.event.pageY + voffset) + "px")
                   .style("left", (d3.event.pageX + hoffset) + "px");
        } else {
            // Clicking a point with no label hides any previous tooltip
            tooltip.style("visibility", "hidden");
        }
    });

    // Click anywhere else in the figure: hide tooltip
    var canvas = this.fig.canvas;
    if (canvas && typeof canvas.on === "function") {
        canvas.on("click.clicktooltip-bg", function() {
            var evt = d3.event || window.event;
            var target = evt && evt.target ? evt.target : null;

            // Determine if the click target is one of our points
            var nodes;
            if (typeof obj.elements().nodes === "function") {
                // d3 v4/v5 selection
                nodes = obj.elements().nodes();
            } else {
                // d3 v3 selection: first group of elements
                nodes = obj.elements()[0] || [];
            }

            var isPoint = false;
            for (var j = 0; nodes && j < nodes.length; j++) {
                if (nodes[j] === target) {
                    isPoint = true;
                    break;
                }
            }

            if (!isPoint) {
                tooltip.style("visibility", "hidden");
            }
        });
    }
};
"""

    def __init__(self, points, labels, hoffset: int = 0, voffset: int = 10):
        # Normalize labels similarly to SafeHTMLTooltip
        labels_list = []
        for v in labels:
            if v is None or (isinstance(v, float) and math.isnan(v)):
                labels_list.append("")
            else:
                labels_list.append(str(v))

        self.points = points
        self.labels = labels_list
        self.dict_ = dict(
            type="clicktooltip",
            id=mpld3.plugins.get_id(points),
            labels=self.labels,
            hoffset=hoffset,
            voffset=voffset,
        )

# General Supporting Methods
def export_mpld3_molstar_html(
    fig: plt.Figure,
    file: str,
    pdb_id: str | None = None,
    pdb_url: str | None = None,
    icon: str = 'python',
) -> Path:
    """
    export_mpld3_molstar_html(): Create a standalone HTML file that combines:
      - an mpld3 interactive Matplotlib plot
      - a Mol* viewer panel for a PDB structure

    Parameters
    fig (matplotlib.figure.Figure): The Matplotlib figure to convert via mpld3.
    file (str or Path): Target HTML file path; the output directory is created if needed.
    pdb_id (str, optional): PDB ID to load from PDBe if pdb_url is not given.
    pdb_url (str, optional): Direct URL to a structure file. If given, overrides pdb_id.
    icon (str, optional): html file icon (Default: python logo)

    Returns
    -------
    Path
        Path to the generated HTML file.
    """
    output_html = Path(check_outpath(file=file))
    name = output_html.name  # File name; the Mol* assets live in a sibling folder named after it

    # 1) Get mpld3 HTML for the figure (this is just a <div> + <script>, no full document)
    fig_html = mpld3.fig_to_html(fig)

    # 2) Mol* assets (use CDN for standalone HTML)
    molstar_head = f"""
<link rel="stylesheet" type="text/css" href="{name[:-5]}/molstar.css" />
<script src="{name[:-5]}/molstar.js"></script>
"""

    # 3) Set up the structure URL
    # If no explicit URL is given, assume a local PDB file named like '7VOX.pdb'
    if pdb_url is None:
        if pdb_id is None:
            raise ValueError("Either pdb_id or pdb_url must be provided")
        pdb_id_str = str(pdb_id).upper()
        pdb_url = f"{pdb_id_str}.pdb"

    # Infer Mol* format from the file extension (default to 'pdb')
    pdb_ext = Path(pdb_url).suffix.lower().lstrip(".")
    if pdb_ext in {"pdb", "cif", "bcif", "mmcif"}:
        pdb_format = pdb_ext
    else:
        pdb_format = "pdb"

    # Decide whether to load from URL (remote) or embed data (local file)
    url_str = str(pdb_url)
    is_remote = url_str.startswith("http://") or url_str.startswith("https://")

    if is_remote:
        # Keep using URL-based loading; suitable for HTTP(S) servers with CORS enabled
        load_js = f"            viewer.loadStructureFromUrl('{url_str}', '{pdb_format}');"
    else:
        # Embed local file contents directly into the HTML so it works with file:// URLs
        pdb_path = Path(pdb_url)
        if not pdb_path.is_file():
            raise FileNotFoundError(f"PDB file not found: {pdb_path}")
        pdb_text = pdb_path.read_text()
        pdb_js = json.dumps(pdb_text)
        load_js = (
            f"            const pdbData = {pdb_js};\n"
            f"            viewer.loadStructureFromData(pdbData, '{pdb_format}');"
        )

    # 4) Mol* viewer container + initialization script
    molstar_body = rf"""
<div style="display: flex; align-items: flex-start; width: 100%; height: 100%;">
  <div id="mpld3-container" style="width: 50%; min-width: 50%; max-width: 50%; padding-right: 20px; overflow: hidden;">
    {fig_html}
  </div>
  <div id="molstar-container" style="width: 50%; min-width: 50%; max-width: 50%; margin-left: 20px; display: flex; flex-direction: column;">
    <div id="molstar-viewer" style="position: relative; width: 95%; height: 600px;"></div>
  </div>
</div>

<script>
// Keep a global handle for the Mol* viewer so mpld3 callbacks can access it
window.molstarViewer = null;

// Initialize Mol* viewer once the DOM is ready
document.addEventListener('DOMContentLoaded', function () {{
    // 'molstar' global comes from molstar.js
    molstar.Viewer
        .create('molstar-viewer', {{
            layoutIsExpanded: false,
            layoutShowControls: true,
            layoutShowRemoteState: false,
            layoutShowSequence: true,
            layoutShowLog: false,
            layoutShowLeftPanel: false
        }})
        .then(function(viewer) {{
            // Store globally so other scripts (e.g. mpld3 plugins) can talk to Mol*
            window.molstarViewer = viewer;

            // Load structure from embedded data or URL
{load_js}
        }});
}});
</script>
"""

    # 5) Assemble full HTML document
    html = f"""<!DOCTYPE html>
<html>
<head>
<meta charset="utf-8" />
<title>{file[:-5]}</title>
<link rel="icon" type="image/svg+xml" href="{file[:-5]}/{icon}.svg">
{molstar_head}
</head>
<body>
{molstar_body}
</body>
</html>
"""#here

    # 6) Write final file
    output_html.write_text(html, encoding="utf-8")

    return output_html

def _tight_layout_with_suptitle(fig):
    """
    _tight_layout_with_suptitle(): tight_layout() that leaves room for fig.suptitle().

    tight_layout() packs the axes (subplot titles included) to the top of the
    figure and ignores the figure title, so a suptitle lands on top of the first
    row's subplot titles. Lay the axes out first, measure where the figure title
    actually sits, then lay them out again inside a rect that stops below it.

    Parameters:
    fig (matplotlib.figure.Figure): Figure to lay out.
    """
    fig.tight_layout()
    sup = getattr(fig, '_suptitle', None)
    if sup is None or not sup.get_text():
        return
    try:
        fig.canvas.draw()
        bb = sup.get_window_extent(renderer=fig.canvas.get_renderer())
        height = float(fig.bbox.height)
        top = (bb.y0 - 0.3 * bb.height) / height   # title's bottom, less a small gap
        if 0.5 < top < 1.0:
            fig.tight_layout(rect=(0, 0, 1, top))
    except Exception:
        pass

def save_fig(file: str | None, fig=None, dpi: int = 0, transparent: bool = True, PDB_pt: str = None, icon: str = 'python') -> None:
    """
    save_fig(): save static image and optionally interactive HTML or JSON via mpld3.

    Parameters:
    file (str | None): output file path (static image by default; `.html` and `.json` trigger interactive mpld3 exports); the output directory is created if needed
    fig: matplotlib Figure object (if None, uses current figure)
    dpi (int, optional): resolution for static images and base resolution for interactive exports (default: 1200)
    transparent (bool, optional): whether to save static images with transparent background (default: True)
    PDB_pt (str, optional): File path to PDB file for Mol* visualization (Default: None)
    icon (str, optional): html file icon (Default: python logo)
    """
    pt = check_outpath(file=file)  # Ensure output directory exists and get the resolved path
    if pt is None:
        return
    name = os.path.basename(pt)  # File name used for suffix checks & asset sub-directory names

    if fig is None:
        fig = plt.gcf()

    try:
        if not fig.subfigs: # tight_layout would replace a composite figure's layout engine
            _tight_layout_with_suptitle(fig)
    except Exception:
        pass

    ext = name.split('.')[-1].lower()
    if ext not in ('html', 'json'):  # Save static image
        if ext != 'all':
            fig.savefig( # not plt.savefig, which reaches for the current figure instead
                fname=pt,
                dpi=dpi if dpi > 0 else 1200,
                bbox_inches='tight',
                format=ext,
                transparent=transparent
            )
        else:
            for fmt in ['png', 'pdf', 'svg']:
                fig.savefig(
                    fname=f"{pt[:-4]}.{fmt}",
                    dpi=dpi if dpi > 0 else 1200,
                    bbox_inches='tight',
                    format=fmt,
                    transparent=transparent
                )
    else:
        # Interactive exports via mpld3
        original_dpi = fig.get_dpi()
        fig.set_dpi(dpi if dpi > 0 else 150)

        if ext == 'html':
            if PDB_pt is None:
                # Plain mpld3 HTML
                mpld3.save_html(fig, pt)
            else:
                # Copy molstar JS and CSS paths
                sub_dir = pt[:-5]
                mkdir(sub_dir)
                with pkg_resources.path(molstar_pkg, "molstar.js") as js_path:
                    shutil.copy(js_path, Path(sub_dir) / "molstar.js")
                with pkg_resources.path(molstar_pkg, "molstar.css") as css_path:
                    shutil.copy(css_path, Path(sub_dir) / "molstar.css")
                with pkg_resources.path(icon_pkg, f"{icon}.svg") as svg_path:
                    shutil.copy(svg_path, Path(sub_dir) / f"{icon}.svg")
                
                # Build a combined HTML: mpld3 plot (left) + Mol* viewer (right)
                if len(PDB_pt) == 4:
                    # find candidate files
                    #PDB_pt_ls = []
                    for PDB_file in os.listdir(os.path.expanduser('~/.config/edms/PDB/')):
                        if PDB_pt.lower() in PDB_file.lower() and PDB_file.lower().endswith('.pdb'): #and PDB_file.lower().endswith(('.cif', '.bcif', '.mmcif')):
                            PDB_pt = f'{os.path.expanduser("~/.config/edms/PDB")}/{PDB_file}'
                            #PDB_pt_ls.append(f'{os.path.expanduser("~/.config/edms/PDB")}/{PDB_file}')
                            break
                    print(PDB_pt)
                    '''# prefer .cif
                    if len(PDB_pt_ls) == 0:
                        raise FileNotFoundError(f"No PDB file found in ~/.config/edms/PDB/ matching '{PDB_pt}'")
                    elif len(PDB_pt_ls) == 1:
                        PDB_pt = PDB_pt_ls[0]
                    else:
                        for PDB_file in PDB_pt_ls:
                            if PDB_file.lower().endswith('.cif'):
                                PDB_pt = PDB_file
                                break    '''

                export_mpld3_molstar_html(
                    fig=fig,
                    file=pt,
                    pdb_url=PDB_pt,
                    icon=icon
                )
                
        elif ext == 'json':
            fig_dict = mpld3.fig_to_dict(fig)
            with open(pt, 'w') as f:
                json.dump(fig_dict, f)

        fig.set_dpi(original_dpi)

def re_un_cap(input: str) -> str:
    ''' 
    re_un_cap(): replace underscores with spaces and capitalizes each word for a given string
        
    Parameters:
    input (str): input string
    '''
    # Replace underscores with spaces
    input = input.replace('_', ' ')
    
    # Capitalize first letter of each word
    result = ''
    capitalize_next = True  # first letter too

    for char in input:
        if capitalize_next and char.isalpha():
            result += char.upper()
            capitalize_next = False
        else:
            result += char
            capitalize_next = (char == ' ')
    return result

def _fmt_name(name: str, space_capitalize: bool) -> str:
    """
    _fmt_name(): Match your formatter default behavior for names.
    
    Parameters:
    name (str): name to format
    space_capitalize (bool): whether to apply re_un_cap() formatting (Default: True)
    """
    if name is None:
        return ''
    return re_un_cap(name) if space_capitalize else name

def round_up_pow_10(number) -> int:
    ''' 
    round_up_pow_10(): rounds up a given number to the nearest power of 10
    
    Parameters:
    number (int or float): input number

    Depedencies: math
    '''
    if number == 0:
        return 0

    exponent = math.ceil(math.log10(abs(number)))
    rounded = math.ceil(number / 10 ** exponent) * 10 ** exponent
    return rounded

def round_down_pow_10(number) -> int:
    ''' 
    round_down_pow_10: rounds down a given number to the nearest power of 10
    
    Parameters:
    number: input number
    
    Dependencies: math
    '''
    
    if number == 0:
        return 0

    exponent = math.floor(math.log10(abs(number)))  # Use floor to round down the exponent
    rounded = math.floor(number / 10 ** exponent) * 10 ** exponent  # Round down the number
    return rounded

def log10(series) -> float:
    ''' 
    log10: returns log10 of maximum value from series or 0
    
    series: series, list, set, or array with values

    Dependencies: numpy
    '''
    return np.log10(np.maximum(series, 1))

def move_dist_legend(ax, legend_loc: str, legend_title_props, legend_size: int, legend_bbox_to_anchor: tuple, legend_ncol: tuple):
    ''' 
    move_dis_legend(): moves legend for distribution graphs
    
    Paramemters:
    ax: matplotlib axis
    legend_loc (str): legend location
    legend_title_props: legend title font properties (weight, size, etc.)
    legend_size (str): legend font size
    legend_bbox_to_anchor (tuple): coordinates for bbox anchor
    legend_ncol (tuple): # of columns

    Dependencies: matplotlib.pyplot
    '''
    
    old_legend = ax.legend_
    handles = old_legend.legend_handles
    labels = [t.get_text() for t in old_legend.get_texts()]
    title = old_legend.get_title().get_text()
    ax.legend(handles,labels,loc=legend_loc,bbox_to_anchor=legend_bbox_to_anchor,
              title=title,title_fontproperties=legend_title_props,fontsize=legend_size,ncol=legend_ncol)

def extract_pivots(df: pd.DataFrame, x: str, y: str, vars: str='variable', vals: str='value') -> dict[pd.DataFrame]:
    ''' 
    extract_pivots(): returns a dictionary of pivot-formatted dataframes from tidy-formatted dataframe
    
    Parameters:
    df (dataframe): tidy-formatted dataframe
    x (str): x-axis column name
    y (str): y-axis column name
    vars (str, optional): variable column name (variable)
    vals (str, optional): value column name (value)
    
    Dependencies: pandas
    '''
    piv_keys = list(df[vars].value_counts().keys())
    pivots = dict()
    for key in piv_keys:
        pivots[key]=pd.pivot(df[df[vars]==key],index=y,columns=x,values=vals)
    return pivots

# Seaborn color palette names (all other names are treated as matplotlib color maps)
SEABORN_PALETTE_NAMES = (
    "deep", "muted", "bright", "pastel", "dark", "colorblind",
    "husl", "hsv", "Paired", "Set1", "Set2", "Set3", "tab10", "tab20"
)

def _is_color_list(palette_or_cmap) -> bool:
    '''
    _is_color_list(): True when input is a sequence of matplotlib colors

    Parameters:
    palette_or_cmap: value supplied to a plotting method's palette_or_cmap/cmap parameter

    Dependencies: numpy & matplotlib.colors
    '''
    if isinstance(palette_or_cmap, (str, dict, mcolors.Colormap)): # Names, {category: color} maps, and color maps are not color lists
        return False
    if not isinstance(palette_or_cmap, (list, tuple, np.ndarray)):
        return False
    colors = list(palette_or_cmap)
    return len(colors) > 0 and all(mcolors.is_color_like(color) for color in colors)

def _get_cmap(palette_or_cmap, n_colors: int = None) -> mcolors.Colormap:
    '''
    _get_cmap(): returns a matplotlib color map from a color map name or object (optionally resampled)

    Parameters:
    palette_or_cmap (str | Colormap): matplotlib color map name or object
    n_colors (int, optional): number of colors to resample the color map to

    Dependencies: matplotlib
    '''
    cmap = palette_or_cmap if isinstance(palette_or_cmap, mcolors.Colormap) else mpl.colormaps[palette_or_cmap]
    return cmap if n_colors is None else cmap.resampled(n_colors)

def _is_discrete_palette(palette_or_cmap) -> bool:
    '''
    _is_discrete_palette(): True when colors are taken in order (& cycled) rather than sampled across a color map

    Parameters:
    palette_or_cmap: value supplied to a plotting method's palette_or_cmap/cmap parameter

    Dependencies: _is_color_list()
    '''
    if _is_color_list(palette_or_cmap): # Color lists are cycled/truncated
        return True
    return isinstance(palette_or_cmap, str) and palette_or_cmap in SEABORN_PALETTE_NAMES and palette_or_cmap not in ('husl', 'hsv') # Seaborn qualitative palettes

def palette_colors(palette_or_cmap, n_colors: int = None, shift: int = 0) -> list:
    '''
    palette_colors(): returns a discrete list of colors from a seaborn palette name,
    matplotlib color map (name or object), or list of colors

    Parameters:
    palette_or_cmap (str | list | Colormap): seaborn palette name, matplotlib color map
                                             (name or object), or list of colors
                                             (i.e., ['#4EC569','red',(0,0,1)])
    n_colors (int, optional): number of colors to return (color lists are cycled/truncated
                              & palettes/color maps are sampled; None returns the natural length)
    shift (int, optional): shift the colors by n (Default: 0); positive skips the first n colors
                           (i.e., 1 starts at the 2nd color) & negative shifts the other direction
                           (discrete palettes start at the last n colors & color maps skip the last n colors)

    Dependencies: numpy, matplotlib, seaborn, _is_color_list(), _is_discrete_palette(), & _get_cmap()
    '''
    if shift:
        if not isinstance(shift, (int, np.integer)):
            raise ValueError(f"shift={shift} must be an integer.")
        if n_colors is None or _is_discrete_palette(palette_or_cmap): # Rotate the natural-length palette (then cycle/truncate)
            colors = palette_colors(palette_or_cmap)
            shift = shift % len(colors)
            colors = colors[shift:] + colors[:shift]
            return colors if n_colors is None else palette_colors(colors, n_colors=n_colors)
        # Color maps: sample extra colors & drop them from the low (positive) or high (negative) end
        colors = palette_colors(palette_or_cmap, n_colors=n_colors + abs(shift))
        return colors[shift:] if shift > 0 else colors[:shift]

    if _is_color_list(palette_or_cmap): # List of colors: cycle (or truncate) to the requested length
        colors = [mcolors.to_rgba(color) for color in palette_or_cmap]
        if n_colors is not None:
            colors = [colors[i % len(colors)] for i in range(n_colors)]
        return colors

    if isinstance(palette_or_cmap, mcolors.Colormap): # Custom color map object
        cmap = _get_cmap(palette_or_cmap, n_colors=n_colors)
        return [cmap(i) for i in range(cmap.N)]

    if isinstance(palette_or_cmap, str) and palette_or_cmap in SEABORN_PALETTE_NAMES: # Seaborn color palette name
        return list(sns.color_palette(palette_or_cmap, n_colors=n_colors))

    if isinstance(palette_or_cmap, str) and palette_or_cmap in plt.colormaps(): # Matplotlib color map name
        cmap = _get_cmap(palette_or_cmap, n_colors=n_colors)
        return [cmap(i) for i in range(cmap.N)]

    print(f'{palette_or_cmap} is not a valid seaborn color palette, matplotlib color map, or list of colors; used colorblind instead.')
    return list(sns.color_palette('colorblind', n_colors=n_colors))

def resolve_palette(palette_or_cmap, cats: list = None, shift: int = 0):
    '''
    resolve_palette(): returns a seaborn-ready palette from a seaborn palette name,
    matplotlib color map (name or object), list of colors, or {category: color} dictionary

    Parameters:
    palette_or_cmap (str | list | dict | Colormap): seaborn palette name, matplotlib color map
                                                    (name or object), list of colors, or
                                                    {category: color} dictionary
    cats (list, optional): categories that the colors are assigned to in order
                           (returns a {category: color} dictionary when provided)
    shift (int, optional): shift the colors by n; negative shifts the other direction (Default: 0; see palette_colors())

    Dependencies: seaborn, _category_color_map(), & palette_colors()

    Note: seaborn palette names are passed through untouched so that seaborn keeps
    full control of its own palettes (i.e., unchanged colors for existing plots).
    '''
    if isinstance(palette_or_cmap, dict): # Already a {category: color} map
        return palette_or_cmap
    if isinstance(palette_or_cmap, str) and not shift: # Seaborn/matplotlib name; seaborn handles both
        return palette_or_cmap
    if cats is None or len(cats) == 0: # Categories unknown (i.e., no hue), so return a color list
        return palette_colors(palette_or_cmap, shift=shift)
    return _category_color_map(cats, palette_or_cmap=palette_or_cmap, order=cats, shift=shift)

def repeat_palette_cmap(palette_or_cmap, repeats: int, shift: int = 0):
    '''
    repeat_palette_cmap(): returns a list of a repeated seaborn palette or matplotlib color map

    Parameters:
    palette_or_cmap (str | list | Colormap): seaborn palette name, matplotlib color map
                                             (name or object), or list of colors
    repeats (int): number of color map repeats
    shift (int, optional): rotate the colors by n before repeating; negative rotates the other direction (Default: 0; see palette_colors())

    Dependencies: matplotlib, seaborn, _is_color_list(), _get_cmap(), & palette_colors()
    '''
    # Check repeats is a positive integer
    if not isinstance(repeats, int) or repeats <= 0:
        raise ValueError(f"repeats={repeats} must be a positive integer.")

    if shift: # Shifted colors become a color list (repeated below)
        palette_or_cmap = palette_colors(palette_or_cmap, shift=shift)

    if _is_color_list(palette_or_cmap): # Check if palette_or_cmap is a list of colors
        return mcolors.ListedColormap([mcolors.to_rgba(color) for color in palette_or_cmap] * repeats) # Repeats the color list
    elif isinstance(palette_or_cmap, str) and palette_or_cmap in sns.palettes.SEABORN_PALETTES: # Check if cmap is a valid seaborn color palette name
        cmap = sns.palettes.SEABORN_PALETTES[palette_or_cmap] # Get the color palette
        return mcolors.ListedColormap(cmap * repeats) # Repeats the color palette
    elif isinstance(palette_or_cmap, mcolors.Colormap) or (isinstance(palette_or_cmap, str) and palette_or_cmap in plt.colormaps()): # Check if cmap is a valid matplotlib color map or custom colormap
        cmap = _get_cmap(palette_or_cmap) # Get the color map
        return mcolors.ListedColormap([cmap(i) for i in range(cmap.N)] * repeats) # Breaks the color map into a repeated list
    else:
        print(f'{palette_or_cmap} is not a valid matplotlib color map and did not apply repeat.')
        return palette_or_cmap

def _as_cmap(palette_or_cmap, n_colors: int = None) -> mcolors.Colormap | str:
    '''
    _as_cmap(): returns a matplotlib color map from a seaborn palette name, matplotlib color map
    (name or object), or list of colors

    Parameters:
    palette_or_cmap (str | list | Colormap): seaborn palette name, matplotlib color map
                                             (name or object), or list of colors
    n_colors (int, optional): number of colors to resample the color map to

    Dependencies: matplotlib, seaborn, _is_color_list(), & _get_cmap()
    '''
    if isinstance(palette_or_cmap, mcolors.Colormap):
        return _get_cmap(palette_or_cmap, n_colors=n_colors)
    if _is_color_list(palette_or_cmap): # List of colors becomes a discrete color map
        return mcolors.ListedColormap([mcolors.to_rgba(color) for color in palette_or_cmap])
    if isinstance(palette_or_cmap, str) and palette_or_cmap in SEABORN_PALETTE_NAMES: # Seaborn palettes are not matplotlib color map names
        return mcolors.ListedColormap(sns.color_palette(palette_or_cmap, n_colors=n_colors))
    return palette_or_cmap # Matplotlib color map name (handled downstream)

def shift_markers(mark_order: list = None, n_markers: int = None, shift: int = 0) -> list:
    '''
    shift_markers(): returns a list of marker styles rotated by n & cycled/truncated to the requested length

    Parameters:
    mark_order (list, optional): marker styles (Default: None; seaborn's distinct markers)
    n_markers (int, optional): number of markers to return (Default: None; natural length)
    shift (int, optional): rotate the markers by n (Default: 0); positive skips the first n markers
                           (i.e., 1 starts at the 2nd marker) & negative starts at the last n markers

    Dependencies: numpy & seaborn
    '''
    if not isinstance(shift, (int, np.integer)):
        raise ValueError(f"shift={shift} must be an integer.")

    if mark_order: # User-specified markers
        markers = list(mark_order)
    else: # Seaborn's distinct markers (starts with 9 well distinguishable markers)
        from seaborn._base import unique_markers
        markers = unique_markers(max(n_markers or 0, 9))

    shift = shift % len(markers)
    markers = markers[shift:] + markers[:shift]
    if n_markers is None:
        return markers
    return [markers[i % len(markers)] for i in range(n_markers)]

def _category_color_map(values, palette_or_cmap='colorblind', order=None, shift: int = 0) -> dict:
    '''
    _category_color_map(): returns a {category: color} dictionary for a categorical variable

    Parameters:
    values: categorical values (or list of categories) that colors are assigned to
    palette_or_cmap (str | list | dict | Colormap): seaborn palette name, matplotlib color map
                                                    (name or object), list of colors, or
                                                    {category: color} dictionary
    order (list, optional): category order (defaults to order of appearance)
    shift (int, optional): shift the colors by n; negative shifts the other direction (Default: 0; see palette_colors())

    Dependencies: pandas & palette_colors()
    '''
    if order is not None and len(order) > 0:
        cats = list(order)
    else:
        cats = pd.Series(values).dropna().drop_duplicates().tolist()

    if isinstance(palette_or_cmap, dict): # Already a {category: color} map
        return palette_or_cmap

    colors = palette_colors(palette_or_cmap, n_colors=len(cats), shift=shift)

    # Include string keys since seaborn converts categorical levels to strings for some plots
    lut = dict()
    for cat, color in zip(cats, colors):
        lut[cat] = color
        lut[str(cat)] = color
    return lut

def _cats_axis(df: pd.DataFrame, x: str = '', y: str = '') -> str | None:
    '''
    _cats_axis(): returns the axis column name that seaborn colors a categorical plot by
    when it is given a palette but no hue (i.e., seaborn's own "orient" axis)

    Parameters:
    df (dataframe): pandas dataframe
    x (str, optional): x-axis column name ('' when not specified)
    y (str, optional): y-axis column name ('' when not specified)

    Dependencies: pandas

    Note: mirrors seaborn's infer_orient() so that passing hue=_cats_axis() & legend=False
          reproduces the colors seaborn assigned on its own (see cat()), which is what
          seaborn's `palette` without `hue` deprecation asks callers to do.
    '''
    if not x: return y or None # Only 1 axis given (i.e., countplot), so it is the categorical 1
    if not y: return x

    def _kinds(col):
        '''Returns whether a column is numeric & whether seaborn would read it as categorical'''
        numeric = pd.api.types.is_numeric_dtype(df[col])
        other = numeric or pd.api.types.is_datetime64_any_dtype(df[col])
        return numeric, not other
    x_numeric, x_cats = _kinds(x)
    y_numeric, y_cats = _kinds(y)

    if not x_cats and y_cats: return y
    if not x_numeric and y_numeric: return x
    if x_numeric and not y_numeric: return y
    return x # Both categorical or both numeric; seaborn defaults to the x-axis

def _cats_hue(df: pd.DataFrame, cats_axis: str | None, cats_order: list = None) -> dict:
    '''
    _cats_hue(): returns the hue keyword arguments that reproduce seaborn's deprecated
    coloring of a categorical plot by its category axis when given a palette but no hue

    Parameters:
    df (dataframe): pandas dataframe for the panel being drawn
    cats_axis (str | None): category axis column name (see _cats_axis())
    cats_order (list, optional): category column values order

    Dependencies: numpy, pandas, & _cats_axis()

    Note: seaborn assigned the category axis to hue itself, but only after casting that
          axis to strings, so cast it the same way here. Handing seaborn the column name
          instead would let a numeric or datetime axis be read as a continuous hue, which
          samples a color map rather than cycling through a palette. Null categories stay
          null so that seaborn keeps dropping them instead of coloring a 'nan' category.
    '''
    if cats_axis is None: return dict() # No category axis for the palette to color

    cats = df[cats_axis]
    if cats_order: # Caller's order, which seaborn also applies to the axis itself
        levels = list(cats_order)
    elif isinstance(cats.dtype, pd.CategoricalDtype):
        levels = list(cats.cat.categories)
    elif pd.api.types.is_numeric_dtype(cats): # seaborn sorts a numeric axis before casting it
        levels = list(np.sort(cats.dropna().unique()))
    else:
        levels = cats.dropna().drop_duplicates().tolist()

    return dict(hue=cats.astype(str).where(cats.notna()),
                hue_order=pd.Index(levels).astype(str).tolist(),
                legend=False)

def _is_blank_label(v: str | list | tuple) -> bool:
    """
    _is_blank_label(): True when user did not explicitly set the axis label.
    
    Parameters:
    v (str | list | tuple): value to check (can be None, str, or list/tuple of str)

    Note: only None & the empty string mean unset. Whitespace is a name the caller asked for,
          & is left alone, so that ' ' drops an axis name the tick labels already carry rather
          than bringing back the column name.
    """
    if v is None:
        return True
    if isinstance(v, str):
        return v == ''
    if isinstance(v, (list, tuple)):
        return len(v) == 0 or all((isinstance(x, str) and x == '') for x in v)
    return False

def autoscale_limits(values, buffer=0.1, min_range=1.0):
    """
    autoscale_limits(): Compute axis limits from data with proportional padding.

    Parameters
    ----------
    values : array-like
        Data values for one axis.
    buffer : float
        Fractional padding added to both sides of the data range.
        Example: 0.05 adds 5% of the range to each side.
    min_range : float
        Fallback range when all values are identical.

    Returns
    -------
    tuple
        (lower_limit, upper_limit)
    """
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]

    if len(values) == 0:
        return (-min_range / 2, min_range / 2)

    vmin = values.min()
    vmax = values.max()
    vrange = vmax - vmin

    if vrange == 0:
        pad = min_range / 2
    else:
        pad = buffer * vrange

    return vmin - pad, vmax + pad

def log_limits(values, pad: float = 0.06, decades: float = 1.0) -> tuple:
    """
    log_limits(): Compute log axis limits, closing in on values that span under a decade

    Parameters:
    values: values for one axis; non-positive & non-finite ones are left out, since log10 of 0
            or of a negative value is undefined
    pad (float, optional): padding added to each side, in decades (Default: 0.06)
    decades (float, optional): values spanning this many decades or more keep the whole decade
                               ends that round_down_pow_10() & round_up_pow_10() give (Default: 1.0)

    Returns (start, end), or (0, 0) when nothing is left to scale over, which leaves the axis
    to matplotlib rather than inventing a window.

    Note: round_down_pow_10() keeps a number's leading digit while round_up_pow_10() jumps to the
    next power of 10, so a window taken from the pair is lopsided. Values from 8.7e3 to 1.8e4 open
    an axis of 8e3 to 1e5 & leave every point in its bottom quarter. That is only visible once the
    values sit inside a decade, which is what the padded window is for; wider data keeps the decade
    ends, where the majors land on both ends of the axis.

    Dependencies: numpy, round_down_pow_10(), & round_up_pow_10()
    """
    values = np.asarray(list(values), dtype=float)
    values = values[np.isfinite(values) & (values > 0)]
    if len(values) == 0:
        return (0, 0)

    low, high = np.log10(values.min()), np.log10(values.max())
    if high - low >= decades:
        return (round_down_pow_10(values.min()), round_up_pow_10(values.max()))
    if high == low: # 1 value, or all of them equal, needs a window of its own to sit in
        low, high = low - decades / 2, high + decades / 2
    return (float(10 ** (low - pad)), float(10 ** (high + pad)))

def autoscale_xy(df, x, y, x_axis_dims, y_axis_dims, x_axis_scale, y_axis_scale, buffer=0.1, min_range=1.0, graph=None):
    """
    autoscale_xy(): Compute x and y axis limits with proportional padding.
    """
    if x_axis_dims==(0,0) and x is not None:
        if df[x].apply(lambda row: isinstance(row, (int, float))).all()==True: # Check that x column is numeric
            print('Autoscaling x axis dimensions.')
            x_ls = df[x].tolist()
            if graph in ['bar', 'bar_swarm', 'bar_strip'] and (all(v <= 0 for v in x_ls) or all(v >= 0 for v in x_ls)): 
                x_ls.append(0)
            if x_axis_scale=='log': x_axis_dims = log_limits(x_ls)
            else: x_axis_dims = autoscale_limits(x_ls, buffer=buffer, min_range=min_range)

    if y_axis_dims==(0,0) and y is not None:
        if df[y].apply(lambda row: isinstance(row, (int, float))).all()==True: # Check that y column is numeric
            print('Autoscaling y axis dimensions.')
            y_ls = df[y].tolist()
            if graph in ['bar', 'bar_swarm', 'bar_strip'] and (all(v <= 0 for v in y_ls) or all(v >= 0 for v in y_ls)):
                y_ls.append(0)
            if y_axis_scale=='log': y_axis_dims = log_limits(y_ls)
            else: y_axis_dims = autoscale_limits(y_ls, buffer=buffer, min_range=min_range)

    return x_axis_dims, y_axis_dims

def _offset_density(values, grid: np.ndarray, bw_adjust: float = 1) -> np.ndarray:
    """
    _offset_density(): Compute a kernel density estimate on a shared grid for offset graphs

    Parameters:
    values: numeric values for a single offset trace
    grid (np.ndarray): x values that the density is evaluated on
    bw_adjust (float, optional): multiplier for the kernel bandwidth (Default: 1)

    Dependencies: numpy, pandas, & scipy.stats.gaussian_kde
    """
    values = pd.to_numeric(pd.Series(list(values)), errors='coerce').dropna().to_numpy(dtype=float)
    values = values[np.isfinite(values)]

    if len(values) == 0:
        return None

    if len(values) < 2 or np.ptp(values) == 0: # gaussian_kde needs spread, so draw a narrow spike instead
        spread = 2 * np.ptp(grid) / len(grid) if np.ptp(grid) > 0 else 1
        return np.exp(-0.5 * ((grid - values.mean()) / (spread * bw_adjust)) ** 2)

    kde = gaussian_kde(values)
    kde.set_bandwidth(kde.factor * bw_adjust)
    return kde(grid)

def _offset_stats(df: pd.DataFrame, x: str, cols: str = None, cats: list = None, stat: str = 'mean',
                  reps: str = None, errorbar: str = 'sd') -> dict:
    """
    _offset_stats(): Compute 1 summary statistic per offset graph baseline

    Parameters:
    df (pd.DataFrame): dataframe holding 1 offset graph panel
    x (str): x-axis column name
    cols (str, optional): color column name (Default: None; every row is 1 group keyed by None)
    cats (list, optional): cols values in offset graph order (Default: None; every cols value)
    stat (str, optional): 'mean' or 'gmean' (Default: 'mean')
    reps (str, optional): replicate column name (Default: None; the baseline's values are pooled)
    errorbar (str, optional): spread across replicates, 'sd' or 'sem' (Default: 'sd'; None leaves it out)

    Returns a {cols value: {'center', 'lower', 'upper', 'n', 'reps'}} dictionary, where a baseline
    with nothing to summarize is None. Without reps the statistic pools the baseline's values, there
    are no bounds & 'reps' holds the 1 pooled statistic. With reps the statistic is computed per
    replicate, 'reps' holds them keyed by replicate, 'center' summarizes them & the bounds come from
    their spread, so 'n' counts replicates instead of values. 'reps' is what a graph that draws every
    replicate (swarm, strip, box, violin) is drawn from. The geometric mean only uses the positive
    values, since log(0) & log(negative) are undefined, & its spread is taken in log space, which
    makes its bounds multiplicative (asymmetric on a linear axis).

    Dependencies: numpy & pandas
    """
    if stat not in ('mean', 'gmean'):
        raise ValueError("Invalid stat! mean, gmean")
    if errorbar not in ('sd', 'sem', None):
        raise ValueError("Invalid errorbar! sd, sem, None")

    if cats is None:
        cats = [None] if cols is None else df[cols].dropna().drop_duplicates().tolist()

    def _center(values) -> float:
        """Statistic over 1 set of values, or None when nothing is left to summarize."""
        values = pd.to_numeric(pd.Series(list(values)), errors='coerce').to_numpy(dtype=float)
        values = values[np.isfinite(values)]
        if stat == 'gmean':
            values = values[values > 0]
        if len(values) == 0:
            return None
        return float(np.exp(np.log(values).mean())) if stat == 'gmean' else float(values.mean())

    stats = {}
    for cat in cats:
        df_cat = df if (cols is None or cat is None) else df.loc[df[cols] == cat]

        if reps is None: # Pooled values, so there is no replicate spread to show
            center = _center(df_cat[x])
            stats[cat] = None if center is None else {'center': center, 'lower': None, 'upper': None,
                                                      'n': int(len(df_cat)), 'reps': {None: center}}
            continue

        rep_values = {rep: _center(df_rep[x]) for rep, df_rep in df_cat.groupby(reps, sort=False)}
        rep_values = {rep: value for rep, value in rep_values.items()
                      if value is not None and np.isfinite(value)}
        rep_centers = np.array(list(rep_values.values()))
        if len(rep_centers) == 0:
            stats[cat] = None
            continue

        scale = np.log(rep_centers) if stat == 'gmean' else rep_centers # Spread in the axis' own space
        center = float(scale.mean())
        if errorbar is None or len(scale) < 2:
            spread = 0.0 # 1 replicate has no spread to show
        else:
            spread = float(scale.std(ddof=1))
            if errorbar == 'sem':
                spread /= math.sqrt(len(scale))
        bounds = [center - spread, center + spread]
        if stat == 'gmean':
            center, bounds = float(np.exp(center)), [float(np.exp(bound)) for bound in bounds]

        stats[cat] = {'center': center,
                      'lower': None if errorbar is None else bounds[0],
                      'upper': None if errorbar is None else bounds[1],
                      'n': int(len(rep_centers)),
                      'reps': rep_values}
    return stats

def _offset_stats_relative(stats: dict, ref: list, stat: str = 'mean', errorbar: str = 'sd',
                           paired: bool = False) -> dict:
    """
    _offset_stats_relative(): Express every offset graph baseline's statistic as a % difference from a reference

    Parameters:
    stats (dict): 1 panel of _offset_stats() output
    ref (list): cols values whose statistic is the reference (several are combined into 1 reference)
    stat (str, optional): the statistic _offset_stats() computed, 'mean' or 'gmean' (Default: 'mean')
    errorbar (str, optional): spread across replicates, 'sd' or 'sem' (Default: 'sd'; None leaves it out)
    paired (bool, optional): divide each replicate by that same replicate's reference rather than by
                             1 reference shared by them all (Default: False)

    Returns a stats dictionary in the same shape, holding 100 * (value / reference - 1) instead of the
    statistic itself, so the reference sits at 0%. Several reference baselines are combined into 1
    reference in the statistic's own space, arithmetically for 'mean' & geometrically for 'gmean'.

    By default every replicate is divided by 1 reference, the reference baseline's statistic over all
    of its replicates, so the spread shown is the baseline's own replicate to replicate spread & the
    reference baseline shows the spread of its replicates about their own center: the noise floor the
    other baselines are read against.

    paired instead divides each replicate by its own replicate's reference, which cancels anything
    shared by a replicate across baselines (a plate, a day, a cytometer setting) & is the better
    reference when replicates are batches rather than repeats of one measurement. It costs the
    reference baseline its spread, since each of its replicates is then divided by itself & sits at
    exactly 0%, & it adds the reference's measurement noise to every other baseline. A replicate with
    no reference of its own falls back to the shared reference.

    A baseline is None when its reference is missing or non-positive, since the ratio is undefined there.

    Dependencies: numpy & math
    """
    if errorbar not in ('sd', 'sem', None):
        raise ValueError("Invalid errorbar! sd, sem, None")

    def _combine(values) -> float:
        """1 reference value out of the reference baselines, in the statistic's own space."""
        values = np.array([value for value in values if value is not None and np.isfinite(value)], dtype=float)
        if stat == 'gmean':
            values = values[values > 0]
        if len(values) == 0:
            return None
        return float(np.exp(np.log(values).mean())) if stat == 'gmean' else float(values.mean())

    summaries = [stats.get(cat) for cat in ref]
    summaries = [summary for summary in summaries if summary is not None]
    if not summaries:
        return {cat: None for cat in stats}

    pooled = _combine([summary['center'] for summary in summaries]) # The 1 reference they all share
    references = {}
    if paired: # 1 reference per replicate, so that a baseline is divided by its own replicate's reference
        rep_labels = list(dict.fromkeys(label for summary in summaries for label in summary['reps']))
        references = {label: _combine([summary['reps'].get(label) for summary in summaries])
                      for label in rep_labels}

    relative = {}
    for cat, summary in stats.items():
        if summary is None:
            relative[cat] = None
            continue

        percents = []
        for label, value in summary['reps'].items():
            reference = references.get(label) # Empty unless paired, so this is pooled by default
            if reference is None or not np.isfinite(reference) or reference == 0:
                reference = pooled # Not paired, or this replicate has no reference of its own
            if reference is None or not np.isfinite(reference) or reference == 0:
                continue
            percents.append(100 * (value / reference - 1))

        percents = np.array([percent for percent in percents if np.isfinite(percent)], dtype=float)
        if len(percents) == 0:
            relative[cat] = None
            continue

        center = float(percents.mean())
        if errorbar is None or len(percents) < 2:
            spread = 0.0 # 1 replicate has no spread to show
        else:
            spread = float(percents.std(ddof=1))
            if errorbar == 'sem':
                spread /= math.sqrt(len(percents))

        relative[cat] = {'center': center,
                         'lower': None if errorbar is None else center - spread,
                         'upper': None if errorbar is None else center + spread,
                         'n': int(len(percents)),
                         'reps': dict(zip(summary['reps'], percents))}
    return relative

def _offset_swarm_offsets(values, dims: tuple, scale: str, height: float, size: float) -> np.ndarray:
    """
    _offset_swarm_offsets(): Spread overlapping swarm points off their baseline

    Parameters:
    values: the x values being drawn on 1 baseline
    dims (tuple): the panel's x-axis limits, which set how close 2 points look
    scale (str): 'linear' or 'log', so the gap is measured the way the axis draws it
    height (float): the band the points may spread over, in the same units as the baselines
    size (float): marker size, which sets how far apart 2 points have to be to not overlap

    Returns 1 y offset per value, smallest first, so that points that would sit on top of each
    other step off the baseline symmetrically instead & a lone point stays on it.

    Dependencies: numpy
    """
    values = np.asarray(values, dtype=float)
    if len(values) == 0:
        return np.array([])

    low, high = dims
    if scale == 'log': # Measure the gap where the eye sees it, which is in decades
        low, high, values = np.log10(low), np.log10(high), np.log10(np.clip(values, 1e-300, None))
    span = float(high - low) or 1.0
    fractions = (values - low) / span

    gap = max(float(size), 1.0) / 100 # Marker width as a fraction of the axis
    step = height / 3 if height else 0.1

    offsets = np.zeros(len(values))
    placed = [] # (fraction, offset) of every point already drawn on this baseline
    for index in np.argsort(fractions, kind='stable'):
        taken = [offset for fraction, offset in placed if abs(fraction - fractions[index]) < gap]
        offset = 0.0
        for rung in range(len(values) + 1): # 0, +step, -step, +2 step, ... until the slot is free
            for candidate in ([0.0] if rung == 0 else [rung * step, -rung * step]):
                if all(abs(candidate - other) >= step * 0.9 for other in taken):
                    offset = candidate
                    break
            else:
                continue
            break
        offsets[index] = offset
        placed.append((fractions[index], offset))
    return offsets

def _offset_cat_marks(ax, graph: str, position: float, summary: dict, *, scale: str = 'linear',
                      dims: tuple = (0, 1), base: float = 0, height: float = 0.5, color='grey',
                      edgecol: str = 'black', lw: float = 1, alpha: float = 1, size: float = 5,
                      errwid: float = 1, errcap: float = 3, seed: int = 0) -> None:
    """
    _offset_cat_marks(): Draw 1 cat() style mark for 1 offset graph baseline

    Parameters:
    ax: the panel the mark is drawn on, whose x-axis limits are already set
    graph (str): cat() graph type (bar, box, violin, swarm, strip, point & the _strip/_swarm pairs)
    position (float): the baseline's y position
    summary (dict): 1 baseline of _offset_stats() output
    scale (str, optional): the panel's x-axis scale, 'linear' or 'log' (Default: 'linear')
    dims (tuple, optional): the panel's x-axis limits (Default: (0, 1))
    base (float, optional): where a bar starts (Default: 0)
    height (float, optional): the mark's thickness, in the same units as the baselines (Default: 0.5)
    color (optional): the baseline's trace color (Default: 'grey')
    edgecol (str, optional): mark edge color (Default: 'black')
    lw (float, optional): mark edge line width (Default: 1)
    alpha (float, optional): mark transparency (Default: 1)
    size (float, optional): marker size for the point, swarm & strip marks (Default: 5)
    errwid (float, optional): error bar line width (Default: 1)
    errcap (float, optional): error bar cap size in points (Default: 3)
    seed (int, optional): jitter seed, so that a strip redraws the same way (Default: 0)

    Note: a composite type such as bar_swarm draws its layers in the order they are named. box &
          violin need at least 2 replicates to say anything, so with fewer they fall back to a
          point. Error bars belong to the bar & point marks, since the other marks already show
          the spread themselves.

    Dependencies: numpy, matplotlib, _offset_density(), & _offset_swarm_offsets()
    """
    center = summary.get('center')
    lower, upper = summary.get('lower'), summary.get('upper')
    values = np.array([value for value in summary.get('reps', {}).values()
                       if value is not None and np.isfinite(value)], dtype=float)
    if scale == 'log':
        values = values[values > 0]

    xerr = None
    if (lower is not None and upper is not None and np.isfinite(lower) and np.isfinite(upper)
            and upper > lower):
        xerr = [[center - lower], [upper - center]]

    def _point():
        ax.errorbar(center, position, xerr=xerr, fmt='o', markersize=size, markerfacecolor=color,
                    markeredgecolor=edgecol, markeredgewidth=lw, alpha=alpha, ecolor=edgecol,
                    elinewidth=errwid, capsize=errcap, capthick=errwid, zorder=3)

    for kind in str(graph).split('_'):
        if kind == 'bar':
            ax.barh(position, center - base, left=base, height=height, color=color, alpha=alpha,
                    edgecolor=edgecol, linewidth=lw, zorder=2)
            if xerr is not None:
                ax.errorbar(center, position, xerr=xerr, fmt='none', ecolor=edgecol,
                            elinewidth=errwid, capsize=errcap, capthick=errwid, zorder=3)

        elif kind == 'point':
            _point()

        elif kind == 'box':
            if len(values) < 2:
                _point()
                continue
            artists = ax.boxplot([values], positions=[position], orientation='horizontal',
                                 widths=height, patch_artist=True, manage_ticks=False, zorder=2)
            for patch in artists['boxes']:
                patch.set(facecolor=color, alpha=alpha, edgecolor=edgecol, linewidth=lw)
            for part in ('whiskers', 'caps', 'medians'):
                for artist in artists[part]:
                    artist.set(color=edgecol, linewidth=lw)
            for flier in artists['fliers']:
                flier.set(markeredgecolor=edgecol, markersize=size)

        elif kind == 'violin':
            if len(values) < 2:
                _point()
                continue
            low, high = (np.log10(dims[0]), np.log10(dims[1])) if scale == 'log' else dims
            grid = np.linspace(low, high, 200) # The density lives in the space the axis draws in
            density = _offset_density(np.log10(values) if scale == 'log' else values, grid)
            if density is None or not np.isfinite(density).any() or density.max() <= 0:
                _point()
                continue
            half = density / density.max() * (height / 2)
            ax.fill_between(10 ** grid if scale == 'log' else grid, position - half, position + half,
                            facecolor=color, alpha=alpha, edgecolor=edgecol, linewidth=lw, zorder=2)

        elif kind in ('swarm', 'strip'):
            if len(values) == 0:
                continue
            if kind == 'swarm':
                shifts = _offset_swarm_offsets(values, dims, scale, height, size)
            else:
                shifts = np.random.default_rng(seed).uniform(-height / 2, height / 2, len(values))
            ax.scatter(values, position + shifts, s=size ** 2, facecolors=color, edgecolors=edgecol,
                       linewidths=lw, alpha=alpha, zorder=4)

        else:
            raise ValueError(f"Invalid offset_stat_graph layer! {kind}")

_MINOR_TICK_SCALE = 0.75 # A labeled minor tick reads under its majors, so it is set a step smaller

def log_ticks(ax, axis: str = 'both', subs=None, numticks: int = 100,
              label_minors: bool = None, minor_size: float = None) -> None:
    '''
    log_ticks(): put a log axis' major ticks on powers of 10 & its minor ticks on the decade in between

    Parameters:
    ax: matplotlib axis
    axis (str, optional): which axis to tick ('x', 'y', or 'both'; Default: 'both')
    subs (optional): minor tick multiples of each power of 10 (Default: None; 0.1, 0.2, ... 0.9)
    numticks (int, optional): maximum ticks the locators may place (Default: 100)
    label_minors (bool, optional): label the minor ticks too (Default: None, which labels them
                                   once the axis spans under a decade & leaves them bare otherwise)
    minor_size (float, optional): minor tick label font size (Default: None, which is
                                  _MINOR_TICK_SCALE of the axis' major tick label size)

    Note: an axis that is not on a log scale is left alone, so this is safe to call
          whenever the scale was requested rather than only once it is known to apply.

    Note: matplotlib drops minor ticks once a log axis spans more decades than it thinks
          it can label, hence the raised numticks.

    Note: a window inside 1 decade holds at most 1 power of 10, so with the minor ticks bare
          there can be nothing to read a point against; hence labeling them by default there.
          Call this after the limits are set, since that is what the default reads.

    Dependencies: numpy & matplotlib.ticker
    '''
    if axis not in ('x', 'y', 'both'):
        raise ValueError("Invalid axis! x, y, both")
    if subs is None:
        subs = np.arange(1, 10) * 0.1 # 0.1x10^n lands on 10^(n-1), under that decade's major tick

    for name in (['x', 'y'] if axis == 'both' else [axis]):
        if getattr(ax, f'get_{name}scale')() != 'log':
            continue
        axis_obj = getattr(ax, f'{name}axis')
        axis_obj.set_major_locator(LogLocator(base=10, numticks=numticks))
        axis_obj.set_major_formatter(LogFormatterSciNotation(base=10))
        axis_obj.set_minor_locator(LogLocator(base=10, subs=subs, numticks=numticks))

        label = label_minors
        if label is None: # 1 major tick at most, so the minors are the only thing left to read
            low, high = getattr(ax, f'get_{name}lim')()
            label = min(low, high) > 0 and abs(np.log10(high) - np.log10(low)) < 1
        axis_obj.set_minor_formatter(LogFormatterSciNotation(base=10, labelOnlyBase=False)
                                     if label else NullFormatter())
        if label:
            size = minor_size if minor_size is not None else _minor_tick_size(ax, name)
            if size is not None:
                ax.tick_params(axis=name, which='minor', labelsize=size)

def _minor_tick_size(ax, name: str) -> float | None:
    '''
    _minor_tick_size(): 1 log axis' default minor tick label size, a step under its major ticks

    Parameters:
    ax: matplotlib axis
    name (str): which axis ('x' or 'y')

    Note: returns None when the major size cannot be read as a number (i.e., a named rcParam
          size such as 'medium'), which leaves the minor labels at matplotlib's own size.

    Dependencies: matplotlib
    '''
    major = getattr(ax, f'{name}axis').get_tick_params(which='major').get('labelsize')
    if major is None:
        major = plt.rcParams.get(f'{name}tick.labelsize')
    try:
        return _MINOR_TICK_SCALE * float(major)
    except (TypeError, ValueError): # A named size ('medium', 'small', ...) is not ours to scale
        return None

class _Log10SubsLocator(Locator):
    '''
    _Log10SubsLocator: minor tick positions for a linear axis that holds log10 values

    Parameters:
    subs: minor tick multiples of each power of 10 (i.e., 0.1, 0.2, ... 0.9)

    Note: a multiple m of 10^n sits at n + log10(m) once the values are log10, so the
          offsets are constant & every decade in view gets the same set.
    '''
    def __init__(self, subs):
        self.offsets = np.log10(np.asarray(subs, dtype=float))

    def __call__(self):
        return self.tick_values(*self.axis.get_view_interval())

    def tick_values(self, vmin, vmax):
        if vmin > vmax:
            vmin, vmax = vmax, vmin
        decades = np.arange(np.floor(vmin), np.ceil(vmax) + 1)
        ticks = (decades[:, None] + self.offsets[None, :]).ravel()
        return ticks[(ticks >= vmin) & (ticks <= vmax)]

def log10_ticks(ax, axis: str = 'both', subs=None) -> None:
    '''
    log10_ticks(): put a log10 valued axis' major ticks on powers of 10 & its minor ticks on the decade in between

    Parameters:
    ax: matplotlib axis
    axis (str, optional): which axis to tick ('x', 'y', or 'both'; Default: 'both')
    subs (optional): minor tick multiples of each power of 10 (Default: None; 0.1, 0.2, ... 0.9)

    Note: for an axis that is linear because its values were log10 transformed first, which
          is how dist() draws kde & offset graphs on a log scale; log_ticks() is the one for
          an axis that is on a log scale itself, and an axis already on a log scale is left
          alone here so that calling both is safe.

    Dependencies: numpy & matplotlib.ticker
    '''
    if axis not in ('x', 'y', 'both'):
        raise ValueError("Invalid axis! x, y, both")
    if subs is None:
        subs = np.arange(1, 10) * 0.1 # 0.1x10^n lands on 10^(n-1), under that decade's major tick

    for name in (['x', 'y'] if axis == 'both' else [axis]):
        if getattr(ax, f'get_{name}scale')() != 'linear':
            continue
        axis_obj = getattr(ax, f'{name}axis')
        axis_obj.set_major_locator(MultipleLocator(1)) # 1 unit on a log10 axis is 1 decade
        axis_obj.set_major_formatter(FuncFormatter(
            lambda value, pos: f'$\\mathdefault{{10^{{{value:.0f}}}}}$')) # matches LogFormatterSciNotation
        axis_obj.set_minor_locator(_Log10SubsLocator(subs))
        axis_obj.set_minor_formatter(NullFormatter())

def formatter(graph: str, ax, df: pd.DataFrame, x: str, y: str, cols: str, file: str, title: str, title_size: int, title_weight: str, title_font: str,
              x_axis: str, x_axis_size: int, x_axis_weight: str, x_axis_font: str, x_axis_scale: str, x_axis_dims: tuple, x_axis_pad: int, x_ticks_size: int, x_ticks_rot: int, x_ticks_font: str, x_ticks: list,
              y_axis: str, y_axis_size: int, y_axis_weight: str, y_axis_font: str, y_axis_scale: str, y_axis_dims: tuple, y_axis_pad: int, y_ticks_size: int, y_ticks_rot: int, y_ticks_font: str, y_ticks: list,
              legend_title: str, legend_title_size: int, legend_title_weight: str, legend_size: int, legend_bbox_to_anchor: tuple, legend_loc: str, legend_items: tuple, legend_ncol: int,
              legend_columnspacing: int=-4, legend_handletextpad: float=0.5, legend_labelspacing: float=0.5, legend_borderpad: float=0.5, legend_handlelength: float=0.5, 
              dpi: int = 0, transparent: bool = True, show: bool = True, space_capitalize: bool = True, PDB_pt: str = None, icon: str = 'python', cats_order: list = None,
              x_minor_ticks_size: float = None, y_minor_ticks_size: float = None) -> None:
    ''' 
    formatter(): formats, displays, and saves plots

    Parameters:
    graph (str): graph type
    ax: matplotlib axis
    df (dataframe): pandas dataframe
    x (str): x-axis column name
    y (str): y-axis column name
    cols (str, optional): color column name
    file (str, optional): output plot file path
    title (str, optional): plot title
    title_size (int, optional): plot title font size
    title_weight (str, optional): plot title bold, italics, etc.
    x_axis (str, optional): x-axis name
    x_axis_size (int, optional): x-axis name font size
    x_axis_weight (str, optional): x-axis name bold, italics, etc.
    x_axis_scale (str, optional): x-axis scale linear, log, etc.
    x_axis_dims (tuple, optional): x-axis dimensions (start, end)
    x_axis_pad (int, optional): x-axis padding
    x_ticks_size (int, optional): x-axis ticks font size
    x_ticks_rot (int, optional): x-axis ticks rotation
    x_ticks_font (str, optional): x-axis ticks font family
    x_ticks (list, optional): x-axis tick values
    y_axis (str, optional): y-axis name
    y_axis_size (int, optional): y-axis name font size
    y_axis_weight (str, optional): y-axis name bold, italics, etc.
    y_axis_scale (str, optional): y-axis scale linear, log, etc.
    y_axis_dims (tuple, optional): y-axis dimensions (start, end)
    y_axis_pad (int, optional): y-axis padding
    y_ticks_size (int, optional): y-axis ticks font size
    y_ticks_rot (int, optional): y-axis ticks rotation
    y_ticks_font (str, optional): y-axis ticks font family
    y_ticks (list, optional): y-axis tick values
    legend_title (str, optional): legend title
    legend_title_size (str, optional): legend title font size
    legend_title_weight (str, optional): legend title bold, italics, etc.
    legend_size (str, optional): legend font size
    legend_bbox_to_anchor (tuple, optional): coordinates for bbox anchor
    legend_loc (str): legend location
    legend_items (tuple, optional): legend items range (start, end)
    legend_ncol (tuple, optional): # of columns
    legend_columnspacing (int, optional): spacing between columns (Default: -4)
    legend_handletextpad (float, optional): spacing between handle and text (Default: 0.5)
    legend_labelspacing (float, optional): vertical spacing between labels (Default: 0.5)
    legend_borderpad (float, optional): border padding (Default: 0.5)
    legend_handlelength (float, optional): length of legend handle (Default: 0.5)
    html (bool, optional): if True, also save an interactive HTML version of the figure using mpld3 (Default: False)
    dpi (int, optional): figure dpi (Default: 1200 for non-HTML, 150 for HTML)
    transparent (bool, optional): whether to save static images with transparent background (default: True)
    show (bool, optional): show plot (Default: True)
    space_capitalize (bool, optional): use re_un_cap() method when applicable (Default: True)
    PDB_pt (str, optional): Path to PDB file for mol* visualization; only intended for fastq plots (Default: None)
    icon (str, optional): html file icon (Default: python logo)
    cats_order (list, optional): order of categories for categorical plots
    x_minor_ticks_size (float, optional): x-axis minor tick label font size on a log scale (Default: None; see log_ticks())
    y_minor_ticks_size (float, optional): y-axis minor tick label font size on a log scale (Default: None; see log_ticks())

    Dependencies: os, matplotlib, seaborn, io, re_un_cap(), & round_up_pow_10()
    '''
    # Define graph types
    scats = ['scat', 'line', 'line_scat', 'scat_line']
    cats = ['bar', 'box', 'violin', 'swarm', 'strip', 'point', 'count', 'bar_strip', 'box_strip', 'violin_strip','bar_swarm', 'box_swarm', 'violin_swarm']
    dists = ['hist', 'kde', 'hist_kde', 'ridge', 'offset', 'half_offset']
    heats = ['ht']

    # Determine if file is html
    if file is not None:
        is_html = file.endswith('.html')
    else:
        is_html = False
        
    if graph not in heats:
        # Set title
        if title=='' and file is not None: 
            if space_capitalize: title=re_un_cap(".".join(file.split(".")[:-1]))
            else: title=".".join(file.split(".")[:-1])
        plt.title(title, fontsize=title_size, fontweight=title_weight, family=title_font)
        
        # Set x axis
        if x_axis=='': 
            if space_capitalize: x_axis=re_un_cap(x)
            else: x_axis=x
        plt.xlabel(x_axis, fontsize=x_axis_size, fontweight=x_axis_weight,fontfamily=x_axis_font, labelpad=x_axis_pad)
        if x!='':
            if df[x].apply(lambda row: isinstance(row, (int, float))).all()==True: # Check that x column is numeric
                plt.xscale(x_axis_scale)
                if (x_axis_dims==(0,0))&(x_axis_scale=='log'):
                    x_log_dims = log_limits(df[x])
                    if x_log_dims!=(0,0): plt.xlim(x_log_dims[0],x_log_dims[1]) # Nothing positive to scale over leaves the axis to matplotlib
                elif x_axis_dims==(0,0): print('Default x axis dimensions.')
                else: plt.xlim(x_axis_dims[0],x_axis_dims[1])
                # 10^n majors with the decade in between as minors, labeled a step under them
                log_ticks(ax,'x',minor_size=x_minor_ticks_size if x_minor_ticks_size is not None
                                                else _MINOR_TICK_SCALE*x_ticks_size)
            else:
                if is_html: # put one tick per category, centered on each bar row
                    ls = df[x].unique().tolist() if cats_order is None else cats_order
                    ax.set_xticks(np.arange(len(ls)))
                    ax.set_xticklabels(ls,
                                    rotation=x_ticks_rot,
                                    fontfamily=x_ticks_font,
                                    fontsize=x_ticks_size)
                    ax.set_xlim(-0.5, len(ls) - 0.5)  # avoid extra half-step ticks'''
        if x_ticks==[]: 
            if x_ticks_rot==0: plt.xticks(rotation=x_ticks_rot,ha='center',va='top',fontfamily=x_ticks_font,fontsize=x_ticks_size)
            elif x_ticks_rot == 90: plt.xticks(rotation=x_ticks_rot,ha='center',va='top',fontfamily=x_ticks_font,fontsize=x_ticks_size) # The whole label below the axis, not straddling it
            else: plt.xticks(rotation=x_ticks_rot,ha='right',fontfamily=x_ticks_font,fontsize=x_ticks_size)
        else: 
            if x_ticks_rot==0: plt.xticks(ticks=x_ticks,labels=x_ticks,rotation=x_ticks_rot, ha='center',va='top',fontfamily=x_ticks_font,fontsize=x_ticks_size)
            elif x_ticks_rot == 90: plt.xticks(ticks=x_ticks,labels=x_ticks,rotation=x_ticks_rot,ha='center',va='top',fontfamily=x_ticks_font,fontsize=x_ticks_size) # The whole label below the axis, not straddling it
            else: plt.xticks(ticks=x_ticks,labels=x_ticks,rotation=x_ticks_rot,ha='right',fontfamily=x_ticks_font,fontsize=x_ticks_size)

        # Set y axis
        if y_axis=='': 
            if space_capitalize: y_axis=re_un_cap(y)
            else: y_axis=y
        plt.ylabel(y_axis, fontsize=y_axis_size, fontweight=y_axis_weight,fontfamily=y_axis_font, labelpad=y_axis_pad)
        if y!='':
            if df[y].apply(lambda row: isinstance(row, (int, float))).all()==True: # Check that y column is numeric
                plt.yscale(y_axis_scale)
                if (y_axis_dims==(0,0))&(y_axis_scale=='log'):
                    y_log_dims = log_limits(df[y])
                    if y_log_dims!=(0,0): plt.ylim(y_log_dims[0],y_log_dims[1]) # Nothing positive to scale over leaves the axis to matplotlib
                elif y_axis_dims==(0,0): print('Default y axis dimensions.')
                else: plt.ylim(y_axis_dims[0],y_axis_dims[1])
                # 10^n majors with the decade in between as minors, labeled a step under them
                log_ticks(ax,'y',minor_size=y_minor_ticks_size if y_minor_ticks_size is not None
                                                else _MINOR_TICK_SCALE*y_ticks_size)
            else:
                if is_html: # put one tick per category, centered on each bar row
                    ls = df[y].unique().tolist() if cats_order is None else cats_order
                    ax.set_yticks(np.arange(len(ls)))
                    ax.set_yticklabels(ls,
                                    rotation=y_ticks_rot,
                                    fontfamily=y_ticks_font,
                                    fontsize=y_ticks_size)
                    ax.set_ylim(-0.5, len(ls) - 0.5)  # avoid extra half-step ticks
        if y_ticks==[]: plt.yticks(rotation=y_ticks_rot,fontfamily=y_ticks_font, fontsize=y_ticks_size)
        else: plt.yticks(ticks=y_ticks,labels=y_ticks,rotation=y_ticks_rot,fontfamily=y_ticks_font, fontsize=y_ticks_size)

        # Set legend
        if cols is None: print('No legend because cols was not specified.')
        else:
            legend_title_props = FontProperties(weight=legend_title_weight, size=legend_title_size)
            if legend_title=='': legend_title=cols
            if legend_items==(0,0) and graph not in dists:
                if is_html:
                    if legend_bbox_to_anchor == (1,1): legend_bbox_to_anchor = (-0.1,-0.15)
                    ax.legend(title=legend_title, 
                                title_fontproperties=legend_title_props, fontsize=legend_size,
                                bbox_to_anchor=legend_bbox_to_anchor, loc=legend_loc, ncol=legend_ncol,
                                columnspacing=legend_columnspacing,    # space between columns
                                handletextpad=legend_handletextpad,    # space between marker and text
                                labelspacing=legend_labelspacing,      # vertical space between entries
                                borderpad=legend_borderpad,            # padding inside legend box
                                handlelength=legend_handlelength)      # marker length
                else:
                    ax.legend(title=legend_title,title_fontproperties=legend_title_props,fontsize=legend_size,
                            bbox_to_anchor=legend_bbox_to_anchor,loc=legend_loc,ncol=legend_ncol) # Move legend to the right of the graph
            elif graph not in dists:
                handles, labels = ax.get_legend_handles_labels()
                if is_html:
                    if legend_bbox_to_anchor == (1,1): legend_bbox_to_anchor = (-0.1,-0.15)
                    ax.legend(title=legend_title, 
                                title_fontproperties=legend_title_props, fontsize=legend_size,
                                bbox_to_anchor=legend_bbox_to_anchor, loc=legend_loc, ncol=legend_ncol,
                                handles=handles[legend_items[0]:legend_items[1]],labels=labels[legend_items[0]:legend_items[1]], # Only retains specified labels
                                columnspacing=legend_columnspacing,    # space between columns
                                handletextpad=legend_handletextpad,    # space between marker and text
                                labelspacing=legend_labelspacing,      # vertical space between entries
                                borderpad=legend_borderpad,            # padding inside legend box
                                handlelength=legend_handlelength)      # marker length
                else:
                    ax.legend(title=legend_title,title_fontproperties=legend_title_props,fontsize=legend_size,
                            bbox_to_anchor=legend_bbox_to_anchor,loc=legend_loc,ncol=legend_ncol, # Move right of the graph
                            handles=handles[legend_items[0]:legend_items[1]],labels=labels[legend_items[0]:legend_items[1]]) # Only retains specified labels
            else: move_dist_legend(ax,legend_loc,legend_title_props,legend_size,legend_bbox_to_anchor,legend_ncol)

    # Save & show fig
    save_fig(file=file, fig=ax.figure, dpi=dpi, transparent=transparent, PDB_pt=PDB_pt, icon=icon)
    if show:
        ext = os.path.basename(file).split('.')[-1].lower() if file is not None else ''
        if ext not in ('html', 'json'):
            plt.show()
        else: 
            mpld3.show()

# Facet Handling Methods
def _is_faceted(facetx: str=None, facety: str=None) -> bool:
    return facetx is not None or facety is not None

def _subset_for_facet(df: pd.DataFrame, facetx: str=None, facety: str=None, c=None, r=None) -> pd.DataFrame:
    """
    Return facet subset:
    - facetx -> columns, value c
    - facety -> rows, value r
    """
    if facetx is not None and facety is not None:
        return df[(df[facetx] == c) & (df[facety] == r)].copy()
    elif facetx is not None:
        return df[df[facetx] == c].copy()
    elif facety is not None:
        return df[df[facety] == r].copy()
    return df.copy()

def _is_axis_dims_list(axis_dims) -> bool:
    '''
    _is_axis_dims_list(): True when axis dimensions are a list of (start, end) tuples (i.e., 1 per facet panel)

    Parameters:
    axis_dims: x_axis_dims or y_axis_dims value
    '''
    return isinstance(axis_dims, (list, tuple)) and len(axis_dims) > 0 and all(isinstance(dims, (list, tuple)) for dims in axis_dims)

def _norm_axis_dims(axis_dims):
    '''
    _norm_axis_dims(): Return a (start, end) tuple, or a list of them when more than 1 is supplied

    Parameters:
    axis_dims: x_axis_dims or y_axis_dims value (i.e., (0,10), [(0,10)], or [(0,10),(0,20)])
    '''
    if _is_axis_dims_list(axis_dims):
        if len(axis_dims) == 1: # 1 entry applies to all panels (i.e., a single CLI value)
            return tuple(axis_dims[0])
        return [tuple(dims) for dims in axis_dims]
    return tuple(axis_dims) if isinstance(axis_dims, list) else axis_dims

def _axis_dims_mode(axis_dims, axis: str, nrows: int, ncols: int) -> str:
    '''
    _axis_dims_mode(): Return how axis dimensions map onto facet panels ('all', 'col', 'row', or 'panel')

    Parameters:
    axis_dims: x_axis_dims or y_axis_dims value
    axis (str): 'x' (lists map to facetx columns) or 'y' (lists map to facety rows)
    nrows (int): number of facet rows
    ncols (int): number of facet columns
    '''
    if not _is_axis_dims_list(axis_dims):
        return 'all'
    n = len(axis_dims)
    if n == 1:
        return 'all'
    if axis == 'x' and n == ncols:
        return 'col'
    if axis == 'y' and n == nrows:
        return 'row'
    if n == nrows * ncols:
        return 'panel'
    group = f'{ncols} (1 per facetx column)' if axis == 'x' else f'{nrows} (1 per facety row)'
    raise ValueError(f"{axis}_axis_dims has {n} entries; expected 1, {group}, or {nrows * ncols} (1 per panel).")

def _axis_dims_share(axis_dims, axis: str, nrows: int, ncols: int, share: bool) -> bool | str:
    '''
    _axis_dims_share(): Return the subplots() sharex/sharey value that allows the requested panel dimensions

    Parameters:
    axis_dims: x_axis_dims or y_axis_dims value
    axis (str): 'x' or 'y'
    nrows (int): number of facet rows
    ncols (int): number of facet columns
    share (bool): default sharing when 1 set of dimensions applies to all panels
    '''
    mode = _axis_dims_mode(axis_dims, axis, nrows, ncols)
    if mode == 'all':
        return share
    if mode == 'panel':
        return False
    return mode if share else False # 'col' or 'row'

def _facet_panel_dims(df: pd.DataFrame, x_axis_dims, y_axis_dims, *, i: int, j: int, c=None, r=None,
                      nrows: int = 1, ncols: int = 1, facetx: str = None, facety: str = None, autoscale=None) -> tuple:
    '''
    _facet_panel_dims(): Return the (x_axis_dims, y_axis_dims) for 1 facet panel

    Parameters:
    df (pd.DataFrame): full dataframe (used to autoscale list entries of (0,0))
    x_axis_dims: (start, end) for all panels, or a list with 1 per facetx column or 1 per panel (row-major)
    y_axis_dims: (start, end) for all panels, or a list with 1 per facety row or 1 per panel (row-major)
    i (int), j (int): panel row & column index
    c, r: panel facetx & facety values
    nrows (int), ncols (int): number of facet rows & columns
    facetx (str), facety (str): facet column names
    autoscale (callable, optional): autoscale(df, x_axis_dims, y_axis_dims) -> (x_axis_dims, y_axis_dims);
                                    list entries of (0,0) are autoscaled from the facet column, row, or panel they apply to
    '''
    panel_dims = []
    for axis, axis_dims in (('x', x_axis_dims), ('y', y_axis_dims)):
        mode = _axis_dims_mode(axis_dims, axis, nrows, ncols)
        if mode == 'all':
            panel_dims.append(tuple(axis_dims[0]) if _is_axis_dims_list(axis_dims) else axis_dims)
            continue
        dims = tuple(axis_dims[{'col': j, 'row': i, 'panel': i * ncols + j}[mode]])
        if dims == (0, 0) and autoscale is not None:
            df_dims = _subset_for_facet(df, facetx=facetx if mode != 'row' else None,
                                        facety=facety if mode != 'col' else None, c=c, r=r)
            x_dims, y_dims = autoscale(df_dims, (0, 0) if axis == 'x' else None, (0, 0) if axis == 'y' else None)
            dims = x_dims if axis == 'x' else y_dims
        panel_dims.append(dims)
    return tuple(panel_dims)

def _axis_label_for_panel(axis_label: str | list | tuple, index: int, expected_len: int | None) -> str:
    """
    _axis_label_for_panel(): Return the appropriate label for a specific panel based on its position.

    Parameters:
    axis_label (str | list | tuple): The label(s) for the axis.
    index (int): The column (j) or row (i) index for the panel.
    expected_len (int | None): The number of columns (if axis_label maps to columns) or rows (if mapping to rows).
    """
    # scalar string -> use directly
    if axis_label is None:
        return ''
    if isinstance(axis_label, str):
        return axis_label
    if isinstance(axis_label, (list, tuple)):
        if expected_len is None:
            # fallback to first element
            return axis_label[0] if len(axis_label) > 0 else ''
        # if lengths match expected, use matching element
        if len(axis_label) == expected_len:
            if index < len(axis_label):
                return axis_label[index]
            else:
                return axis_label[0]
        # if only one element present, use that
        if len(axis_label) == 1:
            return axis_label[0]
        # otherwise fallback to first element
        return axis_label[0]
    # anything else -> string-cast
    return str(axis_label)

def _facet_axis_labels(x_axis, y_axis, *,
                    x_default: str, y_default: str,
                    facetx: str=None, facety: str=None,
                    c=None, r=None, # no longer needed since we handle all panels in one loop, but keeping for potential future use
                    j: int=0, i: int=0,
                    ncols: int=1, nrows: int=1,
                    space_capitalize: bool=True):
    """
    Return panel-specific x/y axis labels using the same conventions as scat/cat.
    """
    x_axis_panel = _axis_label_for_panel(x_axis, j, expected_len=ncols if facetx is not None else None)
    y_axis_panel = _axis_label_for_panel(y_axis, i, expected_len=nrows if facety is not None else None)

    if _is_blank_label(x_axis):
        x_axis_panel = _fmt_name(x_default, space_capitalize)

    if _is_blank_label(y_axis):
        y_axis_panel = _fmt_name(y_default, space_capitalize)

    return x_axis_panel, y_axis_panel

def _hide_inner_axis_labels(ax, i: int, j: int, nrows: int, ncols: int):
    """
    Keep only left-column y labels and bottom-row x labels.
    """
    if j != 0:
        ax.set_ylabel("")
    if i != nrows - 1:
        ax.set_xlabel("")


def _handle_panel_legend(ax, *, legend_mode: str, i: int, j: int):
    """
    Standard subplot legend handling.
    """
    leg = ax.get_legend()
    if legend_mode in ("none", "figure"):
        if leg is not None:
            leg.remove()
    elif legend_mode == "first":
        if (i != 0 or j != 0) and leg is not None:
            leg.remove()

def _facet_values(df: pd.DataFrame, col: str, order: list=None):
    """
    _facet_values(): Return ordered unique facet values.
    
    Parameters:
    df (pd.DataFrame): DataFrame containing the facet column.
    col (str): Column name for facetting.
    order (list, optional): Desired order of facet values. If None, uses appearance order in DataFrame."""
    if col is None:
        return [None]
    if order is not None:
        return [v for v in order if v in set(df[col].dropna().unique())]
    # stable-ish ordering: keep pandas appearance order
    return df[col].dropna().drop_duplicates().tolist()

def _resolve_fig(fig, figsize: tuple):
    """
    _resolve_fig(): Return the figure to draw into & whether this call owns it.

    Parameters:
    fig (Figure | SubFigure | None): figure supplied by the caller (i.e., a grid() cell); None makes a new figure
    figsize (tuple): figure size, which only applies to a new figure
    """
    if fig is not None: # The caller owns the layout, saving & showing
        return fig, False
    return plt.figure(figsize=figsize), True

def _final_save_show(fig, file: str=None, dpi: int=0, transparent: bool=True, PDB_pt: str=None, icon: str='python', show: bool=True):
    """
    _final_save_show(): Save/show once for the whole figure using your conventions.
    
    Parameters:
    fig (matplotlib.figure.Figure): Matplotlib figure object to save/show.
    file (str, optional): Output file path for the figure. If None, no file is saved.
    dpi (int, optional): DPI for saving the figure. If 0, uses default DPI (1200 for static, 150 for HTML).
    transparent (bool, optional): Whether to save static images with transparent background (default: True).
    PDB_pt (str, optional): Path to PDB file for Mol* visualization; only intended for fastq plots (Default: None).
    icon (str, optional): HTML file icon (Default: python logo).
    show (bool, optional): Whether to display the figure after saving (default: True).
    """
    # Save
    save_fig(file=file, fig=fig, dpi=dpi, transparent=transparent, PDB_pt=PDB_pt, icon=icon)

    # Show
    if show:
        ext = os.path.basename(file).split('.')[-1].lower() if file is not None else ''
        if ext not in ('html', 'json'):
            plt.show()
        else:
            mpld3.show()
        
    plt.close()

def _legend_proxy(handle):
    """
    _legend_proxy(): Return a new artist that looks like a legend handle.

    Parameters:
    handle: legend handle drawn in another figure (i.e., a grid() panel)

    Note: matplotlib refuses to put 1 artist in 2 figures, so a figure legend built from
    subfigure panels needs copies of the handles rather than the handles themselves.
    """
    label = handle.get_label()

    def _first_color(color, default='none'):
        if color is None:
            return default
        if isinstance(color, str):
            return color
        color = np.asarray(color)
        if color.ndim == 2: # Collections hold 1 color per element
            return tuple(color[0]) if len(color) else default
        if color.ndim == 1:
            return tuple(color)
        return default

    if isinstance(handle, Line2D):
        return Line2D([], [], color=handle.get_color(), linestyle=handle.get_linestyle(), linewidth=handle.get_linewidth(),
                      marker=handle.get_marker(), markersize=handle.get_markersize(),
                      markerfacecolor=handle.get_markerfacecolor(), markeredgecolor=handle.get_markeredgecolor(),
                      alpha=handle.get_alpha(), label=label)

    if isinstance(handle, PathCollection): # Scatter points keep their marker
        return Line2D([], [], linestyle='none', marker='o',
                      markerfacecolor=_first_color(handle.get_facecolor()),
                      markeredgecolor=_first_color(handle.get_edgecolor()),
                      alpha=handle.get_alpha(), label=label)

    face = _first_color(handle.get_facecolor()) if hasattr(handle, 'get_facecolor') else 'none'
    edge = _first_color(handle.get_edgecolor()) if hasattr(handle, 'get_edgecolor') else 'none'
    return Patch(facecolor=face, edgecolor=edge, alpha=handle.get_alpha(), label=label)

def _make_figure_legend(fig, axes,
                        legend_title: str, legend_title_size: int, legend_title_weight: str, legend_size: int,
                        legend_bbox_to_anchor: tuple, legend_loc: str,
                        legend_items: tuple, legend_ncol: int, proxy: bool = False):
    """
    Build one shared figure legend by combining legend entries from all subplot axes.
    Deduplicates by label while preserving first-seen order.
    Set proxy when the axes belong to subfigures of fig (i.e., grid() panels), which
    copies the handles since matplotlib cannot place 1 artist in 2 figures.
    """

    handles_all = []
    labels_all = []

    def _collect(handles, labels):
        for h, l in zip(handles, labels):
            if l is None or l == "" or l.startswith("_"):
                continue

            if l not in labels_all:
                handles_all.append(h)
                labels_all.append(l)

    for subfig in getattr(fig, 'subfigs', []): # Panel legends (i.e., grid() cells) are folded in before their axes
        for panel_legend in list(subfig.legends):
            _collect(panel_legend.legend_handles, [txt.get_text() for txt in panel_legend.get_texts()])
            panel_legend.remove()

    for ax in np.array(axes).flatten():
        leg = ax.get_legend()

        if leg is not None:
            _collect(leg.legend_handles, [txt.get_text() for txt in leg.get_texts()])
        else:
            _collect(*ax.get_legend_handles_labels())

    # Remove all subplot legends
    for ax in np.array(axes).flatten():
        leg = ax.get_legend()
        if leg is not None:
            leg.remove()

    if len(handles_all) == 0:
        return

    if legend_items != (0, 0):
        handles_all = handles_all[legend_items[0]:legend_items[1]]
        labels_all = labels_all[legend_items[0]:legend_items[1]]

    if proxy: # The handles still belong to their own panel
        handles_all = [_legend_proxy(handle) for handle in handles_all]

    legend_title_props = FontProperties(
        weight=legend_title_weight,
        size=legend_title_size
    )

    fig.legend(
        handles_all,
        labels_all,
        title=legend_title,
        title_fontproperties=legend_title_props,
        fontsize=legend_size,
        bbox_to_anchor=legend_bbox_to_anchor,
        loc=legend_loc,
        ncol=legend_ncol
    )

def _subplot_title(idx: int, c=None, r=None, 
                facetx=None, facety=None, subplot_titles=None, title=None) -> str:
    if facetx is None and facety is None:
        return title

    if isinstance(subplot_titles, list):
        return subplot_titles[idx] if idx < len(subplot_titles) else ''

    if subplot_titles == 'facet_values':
        parts = []
        if facety is not None:
            parts.append(f"{r}")
        if facetx is not None:
            parts.append(f"{c}")
        return "\n".join(parts)

    if subplot_titles == 'facet_labels':
        parts = []
        if facety is not None:
            parts.append(f"{facety}={r}")
        if facetx is not None:
            parts.append(f"{facetx}={c}")
        return "\n".join(parts)

    if subplot_titles in [None, False, 'none', 'None', '']:
        return ''

    return str(subplot_titles)

def _apply_formatter_on_ax(*, ax, df_sub: pd.DataFrame, graph: str,
                           x: str, y: str, cols: str, file: str | None, title: str | None, title_size: float, title_weight: str, title_font: str,
                           x_axis: str | None, x_axis_size: float, x_axis_weight: str, x_axis_font: str, x_axis_scale: str, x_axis_dims: tuple[float, float], x_axis_pad: float,
                           x_ticks_size: float, x_ticks_rot: float, x_ticks_font: str, x_ticks: list[str] | None,
                           y_axis: str | None, y_axis_size: float, y_axis_weight: str, y_axis_font: str, y_axis_scale: str, y_axis_dims: tuple[float, float], y_axis_pad: float,
                           y_ticks_size: float, y_ticks_rot: float, y_ticks_font: str, y_ticks: list[str] | None,
                           legend_title: str | None, legend_title_size: float, legend_title_weight: str, legend_size: float, legend_bbox_to_anchor: tuple[float, float] | None, legend_loc: str | None, legend_items: list[str] | None, legend_ncol: int | None,
                           legend_columnspacing: float, legend_handletextpad: float, legend_labelspacing: float, legend_borderpad: float, legend_handlelength: float,
                           dpi: int, transparent: bool, show: bool, space_capitalize: bool, PDB_pt: str | None, icon: str | None, cats_order: list[str] | None,
                           x_minor_ticks_size: float = None, y_minor_ticks_size: float = None) -> None:
    """
    _apply_formatter_on_ax(): Apply the formatter to a specific axis with the appropriate subset of data and parameters for that panel.

    Parameters:
    ax: The specific Matplotlib axis to format.
    df_sub (pd.DataFrame): The subset of the DataFrame corresponding to this facet panel.
    graph (str): The type of graph to plot (e.g., 'scat', 'bar', etc.).
    x (str), y (str), cols (str): The column names for x-axis, y-axis, and color grouping.
    file (str | None): The output file path for saving the plot (if applicable).
    title (str | None), title_size (float), title_weight (str), title_font (str): The title and its formatting parameters.
    x_axis (str | None), x_axis_size (float), x_axis_weight (str), x_axis_font (str), x_axis_scale (str), x_axis_dims (tuple[float, float]), x_axis_pad (float), x_ticks_size (float), x_ticks_rot (float), x_ticks_font (str), x_ticks (list[str] | None): The x-axis label and its formatting parameters.
    y_axis (str | None), y_axis_size (float), y_axis_weight (str), y_axis_font (str), y_axis_scale (str), y_axis_dims (tuple[float, float]), y_axis_pad (float), y_ticks_size (float), y_ticks_rot (float), y_ticks_font (str), y_ticks (list[str] | None): The y-axis label and its formatting parameters.
    legend_title (str | None), legend_title_size (float), legend_title_weight (str), legend_size (float), legend_bbox_to_anchor (tuple[float, float] | None), legend_loc (str | None), legend_items (list[str] | None), legend_ncol (int | None), legend_columnspacing
    cats_order: Order of categories for categorical plots (if applicable).
    x_minor_ticks_size (float), y_minor_ticks_size (float): minor tick label font size on a log scale.
    """
    plt.sca(ax)  # make this axis current for plt.title/xlabel/etc in formatter
    formatter(
        graph=graph, ax=ax, df=df_sub, x=x, y=y, cols=cols,
        file=None, # <- don't save per facet
        title=title, title_size=title_size, title_weight=title_weight, title_font=title_font,
        x_axis=x_axis, x_axis_size=x_axis_size, x_axis_weight=x_axis_weight, x_axis_font=x_axis_font,
        x_axis_scale=x_axis_scale, x_axis_dims=x_axis_dims, x_axis_pad=x_axis_pad,
        x_ticks_size=x_ticks_size, x_ticks_rot=x_ticks_rot, x_ticks_font=x_ticks_font, x_ticks=x_ticks,
        y_axis=y_axis, y_axis_size=y_axis_size, y_axis_weight=y_axis_weight, y_axis_font=y_axis_font,
        y_axis_scale=y_axis_scale, y_axis_dims=y_axis_dims, y_axis_pad=y_axis_pad,
        y_ticks_size=y_ticks_size, y_ticks_rot=y_ticks_rot, y_ticks_font=y_ticks_font, y_ticks=y_ticks,
        legend_title=legend_title, legend_title_size=legend_title_size, legend_title_weight=legend_title_weight, legend_size=legend_size,
        legend_bbox_to_anchor=legend_bbox_to_anchor, legend_loc=legend_loc,
        legend_items=legend_items, legend_ncol=legend_ncol,
        legend_columnspacing=legend_columnspacing, legend_handletextpad=legend_handletextpad,
        legend_labelspacing=legend_labelspacing, legend_borderpad=legend_borderpad,
        legend_handlelength=legend_handlelength,
        dpi=dpi, transparent=transparent, show=False,  # <- don't show per facet
        space_capitalize=space_capitalize, PDB_pt=PDB_pt, icon=icon, cats_order=cats_order,
        x_minor_ticks_size=x_minor_ticks_size, y_minor_ticks_size=y_minor_ticks_size
    )

# Graph methods
def scat(graph: str, df: pd.DataFrame | str, x: str, y: str,
        cols: str = None, cols_order: list = None, cols_exclude: list | str = None,
        stys: str = None, stys_order: list = None, mark_order: list = None, mark_shift: int = 0, label: str | None = None,
        facetx: str = None, facety: str = None, facetx_order: list = None, facety_order: list = None, subplot_titles: str | list = 'facet_values',
        file: str = None, palette_or_cmap: str | list | dict | mcolors.Colormap = 'colorblind', palette_shift: int = 0, alpha: float = 1.0, size: float | str = None, edgecol: str = 'black',
        figsize: tuple=(6,6), title: str = '', title_size: int = 12, title_weight: str = 'bold', title_font: str = 'Arial',
        x_axis: str | list = '', x_axis_size: int = 12, x_axis_weight: str = 'bold', x_axis_font: str = 'Arial',
        x_axis_scale: str = 'linear', x_axis_dims: tuple | list[tuple] = (0, 0), x_axis_pad: int = None,
        x_ticks_size: int = 12, x_ticks_rot: int = 0, x_ticks_font: str = 'Arial', x_ticks: list = [], x_minor_ticks_size: float = None,
        y_axis: str | list = '', y_axis_size: int = 12, y_axis_weight: str = 'bold', y_axis_font: str = 'Arial',
        y_axis_scale: str = 'linear', y_axis_dims: tuple | list[tuple] = (0, 0), y_axis_pad: int = None,
        y_ticks_size: int = 12, y_ticks_rot: int = 0, y_ticks_font: str = 'Arial', y_ticks: list = [], y_minor_ticks_size: float = None,
        x_err: str = None, y_err: str = None, err_capsize: float = 0.2, err_alpha: float = 1.0, err_color: str = 'black',
        legend_title: str = '', legend_title_size: int = 12, legend_title_weight: str = 'bold', legend_size: int = 12,
        legend_bbox_to_anchor: tuple = (1, 1), legend_loc: str = 'upper left',
        legend_items: tuple = (0, 0), legend_ncol: int = 1, legend_mode: str = "figure",
        legend_columnspacing: int=0, legend_handletextpad: float=0.5, legend_labelspacing: float=0.5,
        legend_borderpad: float=0.5, legend_handlelength: float=1, html_size_multiplier: float=1.5,
        dpi: int = 0, transparent: bool = True, show: bool = True, space_capitalize: bool = True,
        corr_method: str = None, corr_weight: str = None,
        fig=None, **kwargs):
    ''' 
    scat(): creates scatter plot related graphs

    Parameters:
    graph (str): graph type (scat, line, line_scat, scat_line; scat_line connects same-color points with a line without aggregation or error band)
    df (dataframe | str): pandas dataframe (or file path)
    x (str): x-axis column name
    y (str): y-axis column name
    cols (str, optional): color column name
    cols_order (list, optional): color column values order
    cols_exclude (list | str, optional): color column values exclude
    stys (str, optional): styles column name
    stys_order (list, optional): styles order (Default: None; order inferred from the data)
    mark_order (list, optional): marker order (Default: None; distinct markers assigned automatically)
    mark_shift (int, optional): shift the markers by n (Default: 0; i.e., 1 starts at the 2nd marker & -1 starts at the last marker)
    label (str, optional): column name for point labels; static text for images, interactive tooltips for HTML
    facetx (str, optional): column name for facet columns (creates one subplot per category in this column, arranged in separate columns)
    facety (str, optional): column name for facet rows (creates one subplot per category in this column, arranged in separate rows)
    facetx_order (list, optional): order of facet columns
    facety_order (list, optional): order of facet rows
    subplot_titles (str | list, optional): Subplot titles can be set to facet values (Default: 'facet_values'), facet labels with values ('facet_labels'), custom titles (must provide same number of titles as subplots), or none
    file (str, optional): output plot file path
    palette_or_cmap (str | list | dict | Colormap, optional): seaborn color palette name,
                                                            matplotlib color map (name or object),
                                                            list of colors (i.e., ['#4EC569','red']),
                                                            or {category: color} dictionary
    palette_shift (int, optional): shift palette_or_cmap colors by n (Default: 0; i.e., 1 starts at the 2nd color & -1 shifts the other direction)
    alpha (float, optional): Alpha (transparency) for scatter points (0 to 1)
    size (float | str, optional): marker size as diameter in points, matching cat(),
                                  or a column name to scale marker size by that column's values
                                  (Default: None; seaborn default)
    edgecol (str, optional): point edge color
    figsize (tuple, optional): figure size
    title (str, optional): plot title
    title_size (int, optional): plot title font size
    title_weight (str, optional): plot title bold, italics, etc.
    title_font (str, optional): plot title font
    x_axis (str, optional): x-axis name
    x_axis_size (int, optional): x-axis name font size
    x_axis_weight (str, optional): x-axis name bold, italics, etc.
    x_axis_font (str, optional): x-axis font
    x_axis_scale (str, optional): x-axis scale linear, log, etc.
    x_axis_dims (tuple | list[tuple], optional): x-axis dimensions (start, end); a list sets 1 per facetx column or 1 per panel (row-major), where (0,0) autoscales
    x_axis_pad (int, optional): x-axis padding
    x_ticks_size (int, optional): x-axis tick font size
    x_minor_ticks_size (float, optional): x-axis minor tick label font size on a log scale (Default: None; see log_ticks())
    x_ticks_rot (int, optional): x-axis ticks rotation
    x_ticks_font (str, optional): x-ticks font
    x_ticks (list, optional): x-axis tick values
    y_axis (str, optional): y-axis name
    y_axis_size (int, optional): y-axis name font size
    y_axis_weight (str, optional): y-axis name bold, italics, etc.
    y_axis_font (str, optional): y-axis font
    y_axis_scale (str, optional): y-axis scale linear, log, etc.
    y_axis_dims (tuple | list[tuple], optional): y-axis dimensions (start, end); a list sets 1 per facety row or 1 per panel (row-major), where (0,0) autoscales
    y_axis_pad (int, optional): y-axis padding
    y_ticks_size (int, optional): y-axis tick font size
    y_minor_ticks_size (float, optional): y-axis minor tick label font size on a log scale (Default: None; see log_ticks())
    y_ticks_rot (int, optional): y-axis ticks rotation
    y_ticks_font (str, optional): y_ticks font
    y_ticks (list, optional): y-axis tick values
    x_err (str, optional): column name for x error bars
    y_err (str, optional): column name for y error bars
    err_capsize (float, optional): error bar cap size
    err_alpha (float, optional): error bar transparency
    err_color (str, optional): error bar color
    legend_title (str, optional): legend title
    legend_title_size (str, optional): legend title font size
    legend_title_weight (str, optional): legend title bold, italics, etc.
    legend_size (str, optional): legend font size
    legend_bbox_to_anchor (tuple, optional): coordinates for bbox anchor
    legend_loc (str): legend location
    legend_ncol (tuple, optional): # of columns
    legend_mode (str, optional): legend mode (options: "figure", "first", "none")
    legend_columnspacing (int, optional): space between columns (Default: 0; only for html plots)
    legend_handletextpad (float, optional): space between marker and text (Default: 0.5; only for html plots)
    legend_labelspacing (float, optional): vertical space between entries (Default: 0.5; only for html plots)
    legend_borderpad (float, optional): padding inside legend box (Default: 0.5; only for html plots)
    legend_handlelength (float, optional): marker length (Default: 1; only for html plots)
    html_size_multiplier (float, optional): multiplier for font size in html plots (Default: 1.5)
    dpi (int, optional): figure dpi (Default: 1200 for non-HTML, 150 for HTML)
    transparent (bool, optional): whether to save static images with transparent background (default: True)
    show (bool, optional): show plot (Default: True)
    space_capitalize (bool, optional): use re_un_cap() method when applicable (Default: True)
    corr_method (str, optional): add a correlation line of best fit with (Default: None; Options: 'pearson', 'spearman', 'kendall')
    corr_weight (str, optional): weights column name for correlation line (Default: None; not weighted correlation)
    fig (Figure | SubFigure, optional): draw into this figure instead of making one, which ignores figsize
                                       & leaves the layout, saving & showing to the caller (Default: None; see grid())

    Dependencies: os, matplotlib, seaborn, formatter(), re_un_cap(), & round_up_pow_10()
    '''
    # Get dataframe from file path if needed
    if type(df) == str:
        df = io.get(pt=df)

    # Omit excluded data
    if type(cols_exclude) == list:
        for exclude in cols_exclude:
            df = df[df[cols] != exclude]
    elif type(cols_exclude) == str:
        df = df[df[cols] != cols_exclude]

    # Determine if html
    is_html = (file is not None and file.endswith('.html'))

    # Increase fontsize for html plots
    if is_html==True:
        title_size=title_size*html_size_multiplier
        x_axis_size=x_axis_size*html_size_multiplier
        y_axis_size=y_axis_size*html_size_multiplier
        x_ticks_size=x_ticks_size*html_size_multiplier
        y_ticks_size=y_ticks_size*html_size_multiplier
        legend_title_size=legend_title_size*html_size_multiplier
        legend_size=legend_size*html_size_multiplier*.75

    # Let seaborn infer style order & markers when unspecified (empty list == unspecified)
    if not stys_order:
        stys_order = None
    if stys is not None and mark_shift: # Shift markers across the style levels
        n_stys = len(stys_order) if stys_order else df[stys].dropna().nunique()
        mark_order = shift_markers(mark_order, n_markers=n_stys, shift=mark_shift)
    if not mark_order:
        mark_order = True

    # Set up color palette
    if cols is not None:
        palette = _category_color_map(
            df[cols],
            palette_or_cmap=palette_or_cmap,
            order=cols_order,
            shift=palette_shift
        )
    else: # Nothing is mapped onto hue, so there is nothing for a palette to color
        palette = None

    # Set global autoscale limits if not provided (lists hold 1 entry per facet column/row/panel)
    x_axis_dims, y_axis_dims = _norm_axis_dims(x_axis_dims), _norm_axis_dims(y_axis_dims)
    def _autoscale(df_dims, x_dims, y_dims):
        return autoscale_xy(
            df=df_dims, x=x, y=y, x_axis_dims=x_dims, y_axis_dims=y_dims,
            x_axis_scale=x_axis_scale, y_axis_scale=y_axis_scale
        )
    x_axis_dims, y_axis_dims = _autoscale(df, x_axis_dims, y_axis_dims)

    # --- Build facet layout ---
    col_vals = _facet_values(df, facetx, order=facetx_order)
    row_vals = _facet_values(df, facety, order=facety_order)
    ncols = len(col_vals)
    nrows = len(row_vals)

    # If no faceting requested, fall back to single-plot behavior
    faceting = (facetx is not None) or (facety is not None)

    # --- Faceted plotting ---
    fig, owns_fig = _resolve_fig(fig, figsize)
    axes = fig.subplots(
        nrows=nrows, ncols=ncols,
        sharex=_axis_dims_share(x_axis_dims, 'x', nrows, ncols, facety is not None),
        sharey=_axis_dims_share(y_axis_dims, 'y', nrows, ncols, facetx is not None)
    )
    axes = np.array(axes).reshape(nrows, ncols)

    # Marker size: column name scales size by that column, number sets a fixed
    # diameter in points (matching cat()); omitted when unspecified
    if size is None:
        scat_size_kwargs = {}
        line_size_kwargs = {}
    elif isinstance(size, str):
        if size not in df.columns:
            raise ValueError(f"size column '{size}' is not in the dataframe!")
        scat_size_kwargs = {'size': size}
        line_size_kwargs = {'size': size}
    else:
        scat_size_kwargs = {'s': size ** 2}
        line_size_kwargs = {'markersize': size}

    # Column driving the legend; the size column stands in when it is the only one mapped
    legend_col = cols if cols is not None else (size if isinstance(size, str) else None)

    def _draw_panel(df_sub: pd.DataFrame, ax: plt.Axes):
        '''
        _draw_panel(): Helper to draw one panel
        
        Parameters:
        df_sub (pd.DataFrame): subset of the data for this facet panel
        ax (plt.Axes): the specific axis to draw on
        '''
        # scat_line: connect raw points sharing a color (no aggregation or error band) beneath the scatter drawn below
        if graph == 'scat_line':
            hue_kwargs = {'hue': cols, 'hue_order': cols_order, 'palette': palette} if cols is not None else {'color': kwargs.get('color')}
            sns.lineplot(data=df_sub, x=x, y=y, estimator=None, errorbar=None, sort=True,
                         legend=False, zorder=1, ax=ax, **hue_kwargs)

        # seaborn plots
        if cols is not None and stys is not None:
            if graph in ('scat', 'scat_line'):
                sns.scatterplot(data=df_sub, x=x, y=y, hue=cols, hue_order=cols_order,
                                style=stys, style_order=stys_order, markers=mark_order,
                                edgecolor=edgecol, alpha=alpha, palette=palette, ax=ax, **scat_size_kwargs, **kwargs)
            elif graph == 'line':
                sns.lineplot(data=df_sub, x=x, y=y, hue=cols, hue_order=cols_order,
                             style=stys, style_order=stys_order, markers=mark_order,
                             palette=palette, ax=ax, **line_size_kwargs, **kwargs)
            elif graph == 'line_scat':
                sns.lineplot(data=df_sub, x=x, y=y, hue=cols, hue_order=cols_order,
                             style=stys, style_order=stys_order, markers=mark_order,
                             palette=palette, ax=ax, **line_size_kwargs, **kwargs)
                sns.scatterplot(data=df_sub, x=x, y=y, hue=cols, hue_order=cols_order,
                                style=stys, style_order=stys_order, markers=mark_order,
                                edgecolor=edgecol, alpha=alpha, palette=palette, ax=ax, **scat_size_kwargs, **kwargs)
            else:
                raise ValueError("Invalid graph! scat, line, line_scat, or scat_line")

        elif cols is not None:
            if graph in ('scat', 'scat_line'):
                sns.scatterplot(data=df_sub, x=x, y=y, hue=cols, hue_order=cols_order,
                                edgecolor=edgecol, alpha=alpha, palette=palette, ax=ax, **scat_size_kwargs, **kwargs)
            elif graph == 'line':
                sns.lineplot(data=df_sub, x=x, y=y, hue=cols, hue_order=cols_order,
                             ax=ax, palette=palette, **line_size_kwargs, **kwargs)
            elif graph == 'line_scat':
                sns.lineplot(data=df_sub, x=x, y=y, hue=cols, hue_order=cols_order,
                             palette=palette, ax=ax, **line_size_kwargs, **kwargs)
                sns.scatterplot(data=df_sub, x=x, y=y, hue=cols, hue_order=cols_order,
                                edgecolor=edgecol, alpha=alpha, palette=palette, ax=ax, **scat_size_kwargs, **kwargs)
            else:
                raise ValueError("Invalid graph! scat, line, line_scat, or scat_line")

        # No cols, so nothing is mapped onto hue & seaborn has no use for a palette: passing
        # one anyway is dropped with a warning on every panel. The color comes from a color
        # in **kwargs where the caller gave one, & from the matplotlib cycle where they did not.
        elif stys is not None:
            if graph in ('scat', 'scat_line'):
                sns.scatterplot(data=df_sub, x=x, y=y, style=stys, style_order=stys_order,
                                markers=mark_order, edgecolor=edgecol,
                                alpha=alpha, ax=ax, **scat_size_kwargs, **kwargs)
            elif graph == 'line':
                sns.lineplot(data=df_sub, x=x, y=y, style=stys, style_order=stys_order,
                             markers=mark_order, ax=ax, **line_size_kwargs, **kwargs)
            elif graph == 'line_scat':
                sns.lineplot(data=df_sub, x=x, y=y, style=stys, style_order=stys_order,
                             markers=mark_order, ax=ax, **line_size_kwargs, **kwargs)
                sns.scatterplot(data=df_sub, x=x, y=y, style=stys, style_order=stys_order,
                                markers=mark_order, edgecolor=edgecol,
                                alpha=alpha, ax=ax, **scat_size_kwargs, **kwargs)
            else:
                raise ValueError("Invalid graph! scat, line, line_scat, or scat_line")

        else:
            if graph in ('scat', 'scat_line'):
                sns.scatterplot(data=df_sub, x=x, y=y, edgecolor=edgecol,
                                alpha=alpha, ax=ax, **scat_size_kwargs, **kwargs)
            elif graph == 'line':
                sns.lineplot(data=df_sub, x=x, y=y, ax=ax, **line_size_kwargs, **kwargs)
            elif graph == 'line_scat':
                sns.lineplot(data=df_sub, x=x, y=y, ax=ax, **line_size_kwargs, **kwargs)
                sns.scatterplot(data=df_sub, x=x, y=y, edgecolor=edgecol,
                                alpha=alpha, ax=ax, **scat_size_kwargs, **kwargs)
            else:
                raise ValueError("Invalid graph! scat, line, line_scat, or scat_line")

        # Optional point labels: static for images, interactive for HTML
        if label is not None and label in df.columns:
            if is_html:
                # Use invisible points to carry click-to-toggle tooltips in HTML;
                # zorder keeps them above lines (zorder=2) so line/line_scat strokes don't block hover
                pts = ax.scatter(
                    df_sub[x],
                    df_sub[y],
                    s=20,
                    alpha=0,
                    zorder=10
                )
                labels_list = df_sub[label].fillna("").astype(str).tolist()
                tooltip = SafeHTMLTooltip(pts, labels_list)
                clicker = ClickTooltip(pts, labels_list)
                mpld3.plugins.connect(fig, tooltip, clicker)

            else:
                # For static images, draw permanent text labels
                for i, txt in enumerate(df_sub[label]):
                    ax.text(
                        df_sub.iloc[i][x],
                        df_sub.iloc[i][y],
                        txt
                    )
        
        # Add error bars if specified
        if graph in ('scat', 'scat_line') and (x_err in df.columns or y_err in df.columns):
            for i in range(len(df_sub)):
                x_val = df_sub.iloc[i][x]
                y_val = df_sub.iloc[i][y]
                x_err_val = df_sub.iloc[i][x_err] if x_err in df.columns else 0
                y_err_val = df_sub.iloc[i][y_err] if y_err in df.columns else 0

                # Draw x error bar
                if x_err in df.columns:
                    ax.errorbar(x_val, y_val, xerr=x_err_val, fmt='none', ecolor=err_color, alpha=err_alpha, capsize=err_capsize, zorder=0)

                # Draw y error bar
                if y_err in df.columns:
                    ax.errorbar(x_val, y_val, yerr=y_err_val, fmt='none', ecolor=err_color, alpha=err_alpha, capsize=err_capsize, zorder=0)

        # Add correlation line of best fit if specified
        if graph == 'scat' and corr_method is not None and not df_sub.empty:
            if corr_weight is not None and corr_weight in df.columns: # Weighted correlation
                
                coeff = st.weighted_correlation(
                    df=df_sub,
                    x=x,
                    y=y,
                    weight=corr_weight,
                    method=corr_method)
                
                a,b = st.weighted_corr_line(df=df_sub, ax=ax,
                                            x=x, 
                                            y=y, 
                                            weight=corr_weight)
            else: # Unweighted correlation
                coeff = st.weighted_correlation(df=df_sub, x=x, y=y, method=corr_method)
                a,b = st.corr_line(df=df_sub, ax=ax, x=x, y=y)

            # correlation equation string
            m = "?"
            if corr_method == 'pearson': m = "R"
            if corr_method == 'spearman': m = "ρ"
            if corr_method == 'kendall': m = "τ"
            
            if np.isfinite(a) and np.isfinite(b):
                if a >= 0:
                    return f"y = {b:.2f}·x + {a:.2f}; {m}² = {coeff**2:.2g}"
                else:
                    return f"y = {b:.2f}·x - {abs(a):.2f}; {m}² = {coeff**2:.2g}"
            else:
                return f"y = {b:.2f}·x + {a:.2f}; {m}² = {coeff**2:.2g}"
        
        elif df_sub.empty:
            return ""

        else:
            return title # = title_sub (important for single-plot case)

    for i, r in enumerate(row_vals):
        for j, c in enumerate(col_vals):
            ax = axes[i, j]
            if facetx is not None and facety is not None:
                df_sub = df[(df[facetx] == c) & (df[facety] == r)].copy()
            elif facetx is not None:
                df_sub = df[df[facetx] == c].copy()
            elif facety is not None:
                df_sub = df[df[facety] == r].copy()
            else:
                df_sub = df.copy()
            title_sub = _draw_panel(df_sub, ax)
            x_axis_dims_panel, y_axis_dims_panel = _facet_panel_dims(
                df, x_axis_dims, y_axis_dims, i=i, j=j, c=c, r=r, nrows=nrows, ncols=ncols,
                facetx=facetx, facety=facety, autoscale=_autoscale
            )

            x_axis_panel, y_axis_panel = _facet_axis_labels(
                x_axis,
                y_axis,
                x_default=x,
                y_default=y,
                facetx=facetx,
                facety=facety,
                c=c,
                r=r,
                j=j,
                i=i,
                ncols=ncols,
                nrows=nrows,
                space_capitalize=space_capitalize
            )

            # apply formatter with the appropriate subset of data and parameters for this panel
            _apply_formatter_on_ax(
                ax=ax, df_sub=df_sub, graph=graph,
                x=x, y=y, cols=legend_col, file=file, 
                title=title_sub if corr_method is not None else '', title_size=title_size, title_weight=title_weight, title_font=title_font,
                x_axis=x_axis_panel, x_axis_size=x_axis_size, x_axis_weight=x_axis_weight, x_axis_font=x_axis_font,
                x_axis_scale=x_axis_scale, x_axis_dims=x_axis_dims_panel, x_axis_pad=x_axis_pad,
                x_ticks_size=x_ticks_size, x_ticks_rot=x_ticks_rot, x_ticks_font=x_ticks_font, x_ticks=x_ticks,
                y_axis=y_axis_panel, y_axis_size=y_axis_size, y_axis_weight=y_axis_weight, y_axis_font=y_axis_font,
                y_axis_scale=y_axis_scale, y_axis_dims=y_axis_dims_panel, y_axis_pad=y_axis_pad,
                y_ticks_size=y_ticks_size, y_ticks_rot=y_ticks_rot, y_ticks_font=y_ticks_font, y_ticks=y_ticks,
                legend_title=legend_title, legend_title_size=legend_title_size, legend_title_weight=legend_title_weight, legend_size=legend_size,
                legend_bbox_to_anchor=legend_bbox_to_anchor, legend_loc=legend_loc,
                legend_items=legend_items, legend_ncol=legend_ncol,
                legend_columnspacing=legend_columnspacing, legend_handletextpad=legend_handletextpad,
                legend_labelspacing=legend_labelspacing, legend_borderpad=legend_borderpad,
                legend_handlelength=legend_handlelength,
                dpi=dpi, transparent=transparent, show=False, space_capitalize=space_capitalize,
                PDB_pt=None, icon='scatter', cats_order=None,
                x_minor_ticks_size=x_minor_ticks_size, y_minor_ticks_size=y_minor_ticks_size
            )

            panel_title = _subplot_title(
                idx=i * ncols + j,
                c=c,
                r=r,
                facetx=facetx,
                facety=facety,
                subplot_titles=subplot_titles,
                title=title
            )

            # Correlation annotation (from _draw_panel) and the subplot title are
            # both written to the axis title; keep both by stacking them.
            corr_title = title_sub if (graph == 'scat' and corr_method is not None) else ''
            if corr_title and panel_title:
                ax_title = f"{panel_title}\n{corr_title}"
            else:
                ax_title = panel_title or corr_title

            if ax_title != '':
                ax.set_title(
                    ax_title,
                    fontsize=title_size,
                    fontweight=title_weight,
                    fontfamily=title_font
                )

            if legend_col is not None and legend_mode != "figure":
                _handle_panel_legend(ax, legend_mode=legend_mode, i=i, j=j)

            if j != 0:
                ax.set_ylabel("")
            if i != nrows - 1:
                ax.set_xlabel("")

    # overall title
    if title != '' and faceting:
        fig.suptitle(title, fontsize=title_size, fontweight=title_weight, family=title_font)

    # Build single shared legend for entire figure
    if legend_col is not None and legend_mode == "figure":
        if legend_title == '':
            legend_title = legend_col

        _make_figure_legend(
            fig, axes,
            legend_title=legend_title,
            legend_title_size=legend_title_size,
            legend_title_weight=legend_title_weight,
            legend_size=legend_size,
            legend_bbox_to_anchor=legend_bbox_to_anchor,
            legend_loc=legend_loc,
            legend_items=legend_items,
            legend_ncol=legend_ncol
        )

    if owns_fig: # The caller saves, shows & closes a provided figure
        # save/show once
        _tight_layout_with_suptitle(fig)
        _final_save_show(fig, file=file, dpi=dpi, transparent=transparent, PDB_pt=None, icon='scatter', show=show)
    return fig, axes

def cat(graph: str, df: pd.DataFrame | str, x: str = '', y: str = '',
        cats_order: list = None, cats_exclude: list|str = None,
        cols: str = None, cols_order: list = None, cols_exclude: list | str = None,
        line: float | list[float] = None, facetx: str = None, facety: str = None,
        facetx_order: list = None, facety_order: list = None, subplot_titles: str | list = 'facet_values',
        file: str = None, palette_or_cmap: str | list | dict | mcolors.Colormap = 'colorblind', palette_shift: int = 0, alpha: float = 1.0,
        dodge: bool = False, jitter: bool = True, size: float = 5,
        edgecol: str = 'black', lw: int = 1, errorbar: str = 'sd', errwid: int = 1, errcap: float = 0.1,
        figsize: tuple=(6,6), title: str = '', title_size: int = 12, title_weight: str = 'bold', title_font: str = 'Arial',
        x_axis: str | list = '', x_axis_size: int = 12, x_axis_weight: str = 'bold', x_axis_font: str = 'Arial',
        x_axis_scale: str = 'linear', x_axis_dims: tuple | list[tuple] = (0, 0), x_axis_pad: int = None,
        x_ticks_size: int = 12, x_ticks_rot: int = 0, x_ticks_font: str = 'Arial', x_ticks: list = [], x_minor_ticks_size: float = None,
        y_axis: str | list = '', y_axis_size: int = 12, y_axis_weight: str = 'bold', y_axis_font: str = 'Arial',
        y_axis_scale: str = 'linear', y_axis_dims: tuple | list[tuple] = (0, 0), y_axis_pad: int = None,
        y_ticks_size: int = 12, y_ticks_rot: int = 0, y_ticks_font: str = 'Arial', y_ticks: list = [], y_minor_ticks_size: float = None,
        legend_title: str = '', legend_title_size: int = 12, legend_title_weight: str = 'bold', legend_size: int = 12,
        legend_bbox_to_anchor: tuple = (1, 1), legend_loc: str = 'upper left',
        legend_items: tuple = (0, 0), legend_ncol: int = 1, legend_mode: str = "figure",
        legend_columnspacing: int=0, legend_handletextpad: float=0.5, legend_labelspacing: float=0.5,
        legend_borderpad: float=0.5, legend_handlelength: float=1, html_size_multiplier: float=1.5,
        dpi: int = 0, transparent: bool = True, show: bool = True, space_capitalize: bool = True,
        PDB_pt: str = None,
        fig=None, **kwargs):
    ''' 
    cat(): creates categorical graphs

    Parameters:
    graph (str): graph type (bar, box, violin, swarm, strip, point, count, bar_strip, box_strip, violin_strip, bar_swarm, box_swarm, violin_swarm)
    df (dataframe | str): pandas dataframe (or file path)
    x (str, optional): x-axis column name
    y (str, optional): y-axis column name
    cats_order (list, optional): category column values order (x- or y-axis)
    cats_exclude (list | str, optional): category column values exclude (x- or y-axis)
    cols (str, optional): color column name
    cols_order (list, optional): color column values order
    cols_exclude (list | str, optional): color column values exclude
    line (float | list[float], optional): add horizontal line(s) at y value(s) or vertical line(s) at x value(s)
    facetx (str, optional): column name for facet columns (creates one subplot per category in this column, arranged in separate columns)
    facety (str, optional): column name for facet rows (creates one subplot per category in this column, arranged in seperate rows)
    facetx_order (list, optional): order of facet columns
    facety_order (list, optional): order of facet rows
    subplot_titles (str | list, optional): Subplot titles can be set to facet values (Default: 'facet_values'), facet labels with values ('facet_labels'), custom titles (must provide same number of titles as subplots), or none
    file (str, optional): output plot file path
    palette_or_cmap (str | list | dict | Colormap, optional): seaborn color palette name,
                                                            matplotlib color map (name or object),
                                                            list of colors (i.e., ['#4EC569','red']),
                                                            or {category: color} dictionary
    palette_shift (int, optional): shift palette_or_cmap colors by n (Default: 0; i.e., 1 starts at the 2nd color & -1 shifts the other direction)
    alpha (float, optional): Alpha (transparency) for scatter points (0 to 1)
    dodge (bool, optional): whether to separate points by color category
    jitter (bool, optional): whether to add jitter to points (for strip plots)
    size (float, optional): Marker size for scatter points
    edgecol (str, optional): point edge color
    lw (int, optional): line width
    errorbar (str, optional): error bar type (sd)
    errwid (int, optional): error bar line width
    errcap (int, optional): error bar cap line width
    figsize (tuple, optional): figure size
    title (str, optional): plot title
    title_size (int, optional): plot title font size
    title_weight (str, optional): plot title bold, italics, etc.
    title_font (str, optional): plot title font
    x_axis (str, optional): x-axis name
    x_axis_size (int, optional): x-axis name font size
    x_axis_weight (str, optional): x-axis name bold, italics, etc.
    x_axis_font (str, optional): x-axis font
    x_axis_scale (str, optional): x-axis scale linear, log, etc.
    x_axis_dims (tuple | list[tuple], optional): x-axis dimensions (start, end); a list sets 1 per facetx column or 1 per panel (row-major), where (0,0) autoscales
    x_axis_pad (int, optional): x-axis padding
    x_ticks_size (int, optional): x-axis ticks font size
    x_minor_ticks_size (float, optional): x-axis minor tick label font size on a log scale (Default: None; see log_ticks())
    x_ticks_rot (int, optional): x-axis ticks rotation
    x_ticks_font (str, optional): x-ticks font
    x_ticks (list, optional): x-axis tick values
    y_axis (str, optional): y-axis name
    y_axis_size (int, optional): y-axis name font size
    y_axis_weight (str, optional): y-axis name bold, italics, etc.
    y_axis_font (str, optional): y-axis font
    y_axis_scale (str, optional): y-axis scale linear, log, etc.
    y_axis_dims (tuple | list[tuple], optional): y-axis dimensions (start, end); a list sets 1 per facety row or 1 per panel (row-major), where (0,0) autoscales
    y_axis_pad (int, optional): y-axis padding
    y_ticks_size (int, optional): y-axis ticks font size
    y_minor_ticks_size (float, optional): y-axis minor tick label font size on a log scale (Default: None; see log_ticks())
    y_ticks_font (str, optional): y_ticks font
    y_ticks_rot (int, optional): y-axis ticks rotation
    y_ticks (list, optional): y-axis tick values
    legend_title (str, optional): legend title
    legend_title_size (str, optional): legend title font size
    legend_title_weight (str, optional): legend title bold, italics, etc.
    legend_size (str, optional): legend font size
    legend_bbox_to_anchor (tuple, optional): coordinates for bbox anchor
    legend_loc (str): legend location
    legend_ncol (tuple, optional): # of columns
    legends_items (tuple, optional): legend items to show (start, end)
    legend_mode (str, optional): legend mode (options: "figure", "first", "none")
    legend_columnspacing (int, optional): space between columns (Default: 0; only for html plots)
    legend_handletextpad (float, optional): space between marker and text (Default: 0.5; only for html plots)
    legend_labelspacing (float, optional): vertical space between entries (Default: 0.5; only for html plots)
    legend_borderpad (float, optional): padding inside legend box (Default: 0.5; only for html plots)
    legend_handlelength (float, optional): marker length (Default: 1; only for html plots)
    html_size_multiplier (float, optional): multiplier for font size in html plots (Default: 1.5)
    dpi (int, optional): figure dpi (Default: 1200 for non-HTML, 150 for HTML)
    transparent (bool, optional): whether to save static images with transparent background (default: True)
    show (bool, optional): show plot (Default: True)
    space_capitalize (bool, optional): use re_un_cap() method when applicable (Default: True)
    PDB_pt (str, optional): Path to PDB file for mol* visualization; only intended for fastq plots (Default: None)
    fig (Figure | SubFigure, optional): draw into this figure instead of making one, which ignores figsize
                                       & leaves the layout, saving & showing to the caller (Default: None; see grid())

    Dependencies: os, matplotlib, seaborn, formatter(), re_un_cap(), & round_up_pow_10()
    '''
    # Get dataframe from file path if needed
    if type(df) == str:
        df = io.get(pt=df)

    # Increase fontsize for html plots
    is_html = (file is not None and file.endswith('.html'))
    if is_html==True:
        title_size=title_size*html_size_multiplier
        x_axis_size=x_axis_size*html_size_multiplier
        y_axis_size=y_axis_size*html_size_multiplier
        x_ticks_size=x_ticks_size*html_size_multiplier
        y_ticks_size=y_ticks_size*html_size_multiplier
        legend_title_size=legend_title_size*html_size_multiplier
        legend_size=legend_size*html_size_multiplier*.75

    # Omit excluded data
    if type(cats_exclude) == list:
        for exclude in cats_exclude:
            if x != '': df = df[df[x] != exclude]
            if y != '': df = df[df[y] != exclude]
    elif type(cats_exclude) == str:
        if x != '': df = df[df[x] != cats_exclude]
        if y != '': df = df[df[y] != cats_exclude]

    if type(cols_exclude) == list and cols is not None:
        for exclude in cols_exclude:
            df = df[df[cols] != exclude]
    elif type(cols_exclude) == str and cols is not None:
        df = df[df[cols] != cols_exclude]

    # Set up color palette
    # (without cols, the categorical axis is handed to hue so that seaborn keeps coloring
    #  by it now that a palette without a hue is deprecated; see _draw_panel() & _cats_axis())
    cats_axis = _cats_axis(df, x=x, y=y)
    if cols is not None:
        palette = _category_color_map(
            df[cols],
            palette_or_cmap=palette_or_cmap,
            order=cols_order,
            shift=palette_shift
        )
    else:
        # Without cols, seaborn colors the categorical axis itself; map the colors onto
        # those categories so that color lists/maps are assigned in cats_order and stay
        # consistent across facets (numeric axes fall back to seaborn's own cycling).
        if cats_order:
            cats_palette = list(cats_order)
        elif cats_axis is not None and not pd.api.types.is_numeric_dtype(df[cats_axis]):
            cats_palette = df[cats_axis].dropna().drop_duplicates().tolist()
        else:
            cats_palette = None
        palette = resolve_palette(palette_or_cmap, cats=cats_palette, shift=palette_shift)

    # Set global autoscale limits if not provided
    # (cat()'s own x/y "not specified" sentinel is '', unlike autoscale_xy's
    # `is not None` convention used elsewhere - e.g. dist() passes y=None -
    # so translate '' to None here rather than looking up df[''].)
    # (lists hold 1 entry per facet column/row/panel)
    x_axis_dims, y_axis_dims = _norm_axis_dims(x_axis_dims), _norm_axis_dims(y_axis_dims)
    def _autoscale(df_dims, x_dims, y_dims):
        return autoscale_xy(
            df=df_dims, x=(x if x != '' else None), y=(y if y != '' else None),
            x_axis_dims=x_dims, y_axis_dims=y_dims,
            x_axis_scale=x_axis_scale, y_axis_scale=y_axis_scale, graph=graph
        )
    x_axis_dims, y_axis_dims = _autoscale(df, x_axis_dims, y_axis_dims)

    # --- Build facet layout ---
    col_vals = _facet_values(df, facetx, order=facetx_order)
    row_vals = _facet_values(df, facety, order=facety_order)
    ncols = len(col_vals)
    nrows = len(row_vals)

    faceting = (facetx is not None) or (facety is not None)

    fig, owns_fig = _resolve_fig(fig, figsize)
    axes = fig.subplots(
        nrows=nrows, ncols=ncols,
        sharex=_axis_dims_share(x_axis_dims, 'x', nrows, ncols, facety is not None),
        sharey=_axis_dims_share(y_axis_dims, 'y', nrows, ncols, facetx is not None)
    )
    axes = np.array(axes).reshape(nrows, ncols)

    def _draw_panel(df_sub: pd.DataFrame, ax: plt.Axes):
        """
        _draw_panel(): Helper to draw one panel
        
        Parameters:
        df_sub (pd.DataFrame): subset of the data for this facet panel
        ax (plt.Axes): the specific axis to draw on
        """
        # seaborn plots
        if cols is not None:
            if graph == 'bar':
                sns.barplot(data=df_sub, x=x, y=y, order=cats_order, errorbar=errorbar,
                            err_kws={'color': edgecol, 'linewidth': errwid}, capsize=errcap,
                            hue=cols, hue_order=cols_order, edgecolor=edgecol, linewidth=lw,
                            palette=palette, ax=ax, **kwargs)
            elif graph == 'box':
                sns.boxplot(data=df_sub, x=x, y=y, order=cats_order,
                            hue=cols, hue_order=cols_order, linewidth=lw, palette=palette, ax=ax, **kwargs)
            elif graph == 'violin':
                sns.violinplot(data=df_sub, x=x, y=y, order=cats_order,
                               hue=cols, hue_order=cols_order, edgecolor=edgecol, linewidth=lw,
                               palette=palette, ax=ax, **kwargs)
            elif graph == 'swarm':
                sns.swarmplot(data=df_sub, x=x, y=y, order=cats_order,
                              hue=cols, hue_order=cols_order, edgecolor=edgecol,
                              alpha=alpha, linewidth=lw, dodge=dodge, size=size,
                              palette=palette, ax=ax, **kwargs)
            elif graph == 'strip':
                sns.stripplot(data=df_sub, x=x, y=y, order=cats_order,
                              hue=cols, hue_order=cols_order, edgecolor=edgecol,
                              alpha=alpha, linewidth=lw, dodge=dodge, jitter=jitter,
                              size=size, palette=palette, ax=ax, **kwargs)
            elif graph == 'point':
                sns.pointplot(data=df_sub, x=x, y=y, order=cats_order,
                              errorbar=errorbar, err_kws={'linewidth': errwid}, capsize=errcap,
                              hue=cols, hue_order=cols_order, palette=palette, ax=ax, **kwargs)
            elif graph == 'count':
                if (x != '') and (y != ''):
                    raise ValueError("Cannot make countplot with both x and y specified.")
                elif x != '':
                    sns.countplot(data=df_sub, x=x, order=cats_order, hue=cols, hue_order=cols_order, palette=palette, ax=ax, **kwargs)
                elif y != '':
                    sns.countplot(data=df_sub, y=y, order=cats_order, hue=cols, hue_order=cols_order, palette=palette, ax=ax, **kwargs)
                else:
                    raise ValueError("Cannot make countplot without x or y specified.")
            elif graph=='bar_strip':
                sns.barplot(data=df_sub, x=x, y=y, order=cats_order, errorbar=errorbar, 
                            err_kws={'color':edgecol, 'linewidth':errwid}, capsize=errcap, 
                            hue=cols, hue_order=cols_order, edgecolor=edgecol, linewidth=lw, 
                            palette=palette, ax=ax, **kwargs)
                sns.stripplot(data=df_sub, x=x, y=y, order=cats_order, 
                            hue=cols, hue_order=cols_order, edgecolor=edgecol, 
                            alpha=alpha, linewidth=lw, dodge=dodge, jitter=jitter, 
                            size=size, palette=palette, ax=ax, **kwargs)
            elif graph=='box_strip':
                sns.boxplot(data=df_sub, x=x, y=y, order=cats_order, 
                            hue=cols, hue_order=cols_order, linewidth=lw, 
                            palette=palette, ax=ax, fill=False, fliersize=0, color=edgecol, **kwargs)
                sns.stripplot(data=df_sub, x=x, y=y, order=cats_order, 
                              hue=cols, hue_order=cols_order, edgecolor=edgecol, 
                              alpha=alpha, linewidth=lw, dodge=dodge, jitter=jitter, 
                              size=size, palette=palette, ax=ax, **kwargs)
            elif graph=='violin_strip':
                sns.violinplot(data=df_sub, x=x, y=y, order=cats_order, 
                               hue=cols, hue_order=cols_order, edgecolor=edgecol, 
                               linewidth=lw, palette=palette, ax=ax, **kwargs)
                sns.stripplot(data=df_sub, x=x, y=y, order=cats_order, 
                              hue=cols, hue_order=cols_order, edgecolor=edgecol, 
                              alpha=alpha, linewidth=lw, dodge=dodge, jitter=jitter, 
                              size=size, palette=palette, ax=ax, **kwargs)
            elif graph=='bar_swarm':
                sns.barplot(data=df_sub, x=x, y=y, order=cats_order, errorbar=errorbar, 
                            err_kws={'color':edgecol, 'linewidth':errwid}, capsize=errcap, 
                            hue=cols, hue_order=cols_order, edgecolor=edgecol, 
                            linewidth=lw, palette=palette, ax=ax, **kwargs)
                sns.swarmplot(data=df_sub, x=x, y=y, order=cats_order, 
                            hue=cols, hue_order=cols_order, edgecolor=edgecol, 
                            alpha=alpha, linewidth=lw, dodge=dodge, 
                            size=size, palette=palette, ax=ax, **kwargs)
            elif graph=='box_swarm':
                sns.boxplot(data=df_sub, x=x, y=y, order=cats_order, 
                            hue=cols, hue_order=cols_order, linewidth=lw, 
                            palette=palette, ax=ax, fill=False, fliersize=0, color=edgecol, **kwargs)
                sns.swarmplot(data=df_sub, x=x, y=y, order=cats_order, 
                            hue=cols, hue_order=cols_order, edgecolor=edgecol, 
                            alpha=alpha, linewidth=lw, dodge=dodge, size=size, 
                            palette=palette, ax=ax, **kwargs)
            elif graph=='violin_swarm':
                sns.violinplot(data=df_sub, x=x, y=y, order=cats_order, 
                               hue=cols, hue_order=cols_order, edgecolor=edgecol, 
                               linewidth=lw, palette=palette, ax=ax, **kwargs)
                sns.swarmplot(data=df_sub, x=x, y=y, order=cats_order, 
                            hue=cols, hue_order=cols_order, edgecolor=edgecol, 
                            alpha=alpha, linewidth=lw, dodge=dodge, size=size, 
                            palette=palette, ax=ax, **kwargs)
            else:
                raise ValueError("Invalid graph! bar, box, violin, swarm, strip, point, count, bar_strip, box_strip, violin_strip, bar_swarm, box_swarm, violin_swarm")
        else:
            # seaborn used to color the category axis from the palette on its own; it now
            # asks for that axis as hue, which _cats_hue() hands it (see _cats_axis())
            hue_kws = dict() if 'hue' in kwargs else _cats_hue(df_sub, cats_axis, cats_order)
            hue_kws = {kw: arg for kw, arg in hue_kws.items() if kw not in kwargs} # Caller's own wins
            if graph == 'bar':
                sns.barplot(data=df_sub, x=x, y=y, order=cats_order, errorbar=errorbar,
                            err_kws={'color': edgecol, 'linewidth': errwid}, capsize=errcap,
                            **hue_kws,
                            edgecolor=edgecol, linewidth=lw, palette=palette, ax=ax, **kwargs)
            elif graph == 'box':
                sns.boxplot(data=df_sub, x=x, y=y, order=cats_order, 
                            **hue_kws,
                            linewidth=lw, ax=ax, palette=palette, **kwargs)
            elif graph == 'violin':
                sns.violinplot(data=df_sub, x=x, y=y, order=cats_order, edgecolor=edgecol, 
                            **hue_kws,
                            linewidth=lw, palette=palette, ax=ax, **kwargs)
            elif graph == 'swarm':
                sns.swarmplot(data=df_sub, x=x, y=y, order=cats_order, color=edgecol, edgecolor=edgecol,
                              **hue_kws,
                              alpha=alpha, linewidth=lw, dodge=dodge, size=size, palette=palette, ax=ax, **kwargs)
            elif graph == 'strip':
                sns.stripplot(data=df_sub, x=x, y=y, order=cats_order, color=edgecol, edgecolor=edgecol,
                              **hue_kws,
                              alpha=alpha, linewidth=lw, dodge=dodge, jitter=jitter, size=size, palette=palette, ax=ax, **kwargs)
            elif graph == 'point':
                sns.pointplot(data=df_sub, x=x, y=y, order=cats_order, errorbar=errorbar,
                              err_kws={'linewidth': errwid}, capsize=errcap,
                              **hue_kws, palette=palette, ax=ax, **kwargs)
            elif graph == 'count':
                if (x != '') and (y != ''):
                    raise ValueError("Cannot make countplot with both x and y specified.")
                elif x != '':
                    sns.countplot(data=df_sub, x=x, order=cats_order, **hue_kws,
                                  ax=ax, palette=palette, **kwargs)
                elif y != '':
                    sns.countplot(data=df_sub, y=y, order=cats_order, **hue_kws,
                                  ax=ax, palette=palette, **kwargs)
                else:
                    raise ValueError("Cannot make countplot without x or y specified.")
            elif graph=='bar_strip':
                sns.barplot(data=df_sub, x=x, y=y, order=cats_order, errorbar=errorbar, 
                        err_kws={'color':edgecol, 'linewidth':errwid}, capsize=errcap, 
                        **hue_kws,
                        edgecolor=edgecol, linewidth=lw, palette=palette, ax=ax, **kwargs)
                sns.stripplot(data=df_sub, x=x, y=y, order=cats_order, color=edgecol, edgecolor=edgecol, 
                        **hue_kws,
                        alpha=alpha, linewidth=lw, dodge=dodge, jitter=jitter, size=size, palette=palette, ax=ax, **kwargs)
            elif graph=='box_strip':
                sns.boxplot(data=df_sub, x=x, y=y, order=cats_order, linewidth=lw, ax=ax, 
                        fill=False, fliersize=0, color=edgecol, **kwargs)
                sns.stripplot(data=df_sub, x=x, y=y, order=cats_order, color=edgecol, edgecolor=edgecol, 
                        **hue_kws,
                        alpha=alpha, linewidth=lw, dodge=dodge, jitter=jitter, size=size, palette=palette, ax=ax, **kwargs)
            elif graph=='violin_strip':
                sns.violinplot(data=df_sub, x=x, y=y, order=cats_order, edgecolor=edgecol, 
                        **hue_kws,
                        linewidth=lw, ax=ax, palette=palette, **kwargs)
                sns.stripplot(data=df_sub, x=x, y=y, order=cats_order, color=edgecol, edgecolor=edgecol, 
                        **hue_kws,
                        alpha=alpha, linewidth=lw, dodge=dodge, jitter=jitter, size=size, palette=palette, ax=ax, **kwargs)
            elif graph=='bar_swarm':
                sns.barplot(data=df_sub, x=x, y=y, order=cats_order, errorbar=errorbar, 
                        err_kws={'color':edgecol, 'linewidth':errwid}, capsize=errcap, 
                        **hue_kws,
                        edgecolor=edgecol, linewidth=lw, palette=palette, ax=ax, **kwargs)
                sns.swarmplot(data=df_sub, x=x, y=y, order=cats_order, color=edgecol, edgecolor=edgecol, 
                        **hue_kws,
                        alpha=alpha, linewidth=lw, dodge=dodge, size=size, palette=palette, ax=ax, **kwargs)
            elif graph=='box_swarm': # figure out
                sns.boxplot(data=df_sub, x=x, y=y, order=cats_order, linewidth=lw, ax=ax, 
                        fill=False, fliersize=0, color=edgecol, **kwargs)
                sns.swarmplot(data=df_sub, x=x, y=y, order=cats_order, color=edgecol, edgecolor=edgecol, 
                        **hue_kws,
                        alpha=alpha, linewidth=lw, dodge=dodge, size=size, palette=palette, ax=ax, **kwargs)
            elif graph=='violin_swarm':
                sns.violinplot(data=df_sub, x=x, y=y, order=cats_order, edgecolor=edgecol, 
                        **hue_kws,
                        linewidth=lw, palette=palette, ax=ax, **kwargs)
                sns.swarmplot(data=df_sub, x=x, y=y, order=cats_order, color=edgecol, edgecolor=edgecol, 
                        **hue_kws,
                        alpha=alpha, linewidth=lw, dodge=dodge, size=size, palette=palette, ax=ax, **kwargs)
            else:
                raise ValueError("Invalid graph! bar, box, violin, swarm, strip, point, count, bar_strip, box_strip, violin_strip, bar_swarm, box_swarm, violin_swarm")

        # Optional: add line
        if line is not None and x != '' and y != '':
            lines = [line] if np.isscalar(line) else list(line)
            if df_sub[x].apply(lambda row: isinstance(row, str)).all():
                for l in lines:
                    ax.axhline(y=l, color='black', linestyle='--', linewidth=lw, zorder=0)
            elif df_sub[y].apply(lambda row: isinstance(row, str)).all():
                for l in lines:
                    ax.axvline(x=l, color='black', linestyle='--', linewidth=lw, zorder=0)

    for i, r in enumerate(row_vals):
        for j, c in enumerate(col_vals):
            ax = axes[i, j]
            if facetx is not None and facety is not None:
                df_sub = df[(df[facetx] == c) & (df[facety] == r)].copy()
            elif facetx is not None:
                df_sub = df[df[facetx] == c].copy()
            elif facety is not None:
                df_sub = df[df[facety] == r].copy()
            else:
                df_sub = df.copy()
            _draw_panel(df_sub, ax)
            x_axis_dims_panel, y_axis_dims_panel = _facet_panel_dims(
                df, x_axis_dims, y_axis_dims, i=i, j=j, c=c, r=r, nrows=nrows, ncols=ncols,
                facetx=facetx, facety=facety, autoscale=_autoscale
            )

            x_axis_panel, y_axis_panel = _facet_axis_labels(
                x_axis,
                y_axis,
                x_default=x,
                y_default=y,
                facetx=facetx,
                facety=facety,
                c=c,
                r=r,
                j=j,
                i=i,
                ncols=ncols,
                nrows=nrows,
                space_capitalize=space_capitalize
            )

            # apply formatter with the appropriate subset of data and parameters for this panel
            _apply_formatter_on_ax(
                ax=ax, df_sub=df_sub, graph=graph,
                x=x, y=y, cols=cols, file=file, 
                title='', title_size=title_size, title_weight=title_weight, title_font=title_font,
                x_axis=x_axis_panel, x_axis_size=x_axis_size, x_axis_weight=x_axis_weight, x_axis_font=x_axis_font,
                x_axis_scale=x_axis_scale, x_axis_dims=x_axis_dims_panel, x_axis_pad=x_axis_pad,
                x_ticks_size=x_ticks_size, x_ticks_rot=x_ticks_rot, x_ticks_font=x_ticks_font, x_ticks=x_ticks,
                y_axis=y_axis_panel, y_axis_size=y_axis_size, y_axis_weight=y_axis_weight, y_axis_font=y_axis_font,
                y_axis_scale=y_axis_scale, y_axis_dims=y_axis_dims_panel, y_axis_pad=y_axis_pad,
                y_ticks_size=y_ticks_size, y_ticks_rot=y_ticks_rot, y_ticks_font=y_ticks_font, y_ticks=y_ticks,
                legend_title=legend_title, legend_title_size=legend_title_size, legend_title_weight=legend_title_weight, legend_size=legend_size,
                legend_bbox_to_anchor=legend_bbox_to_anchor, legend_loc=legend_loc,
                legend_items=legend_items, legend_ncol=legend_ncol,
                legend_columnspacing=legend_columnspacing, legend_handletextpad=legend_handletextpad,
                legend_labelspacing=legend_labelspacing, legend_borderpad=legend_borderpad,
                legend_handlelength=legend_handlelength,
                dpi=dpi, transparent=transparent, show=False, space_capitalize=space_capitalize,
                PDB_pt=None, icon='cat', cats_order=cats_order,
                x_minor_ticks_size=x_minor_ticks_size, y_minor_ticks_size=y_minor_ticks_size
            )

            panel_title = _subplot_title(
                idx=i * ncols + j,
                c=c,
                r=r,
                facetx=facetx,
                facety=facety,
                subplot_titles=subplot_titles,
                title=title
            )

            if panel_title != '':
                ax.set_title(
                    panel_title,
                    fontsize=title_size,
                    fontweight=title_weight,
                    fontfamily=title_font
                )

            if cols is not None and legend_mode != "figure":
                _handle_panel_legend(ax, legend_mode=legend_mode, i=i, j=j)

            if j != 0:
                ax.set_ylabel("")
            if i != nrows - 1:
                ax.set_xlabel("")

    # overall title
    if title != '' and faceting:
        fig.suptitle(title, fontsize=title_size, fontweight=title_weight, family=title_font)

    # Build single shared legend for entire figure
    if cols is not None and legend_mode == "figure":
        if legend_title == '':
            legend_title = cols

        _make_figure_legend(
            fig, axes,
            legend_title=legend_title,
            legend_title_size=legend_title_size,
            legend_title_weight=legend_title_weight, 
            legend_size=legend_size,
            legend_bbox_to_anchor=legend_bbox_to_anchor,
            legend_loc=legend_loc,
            legend_items=legend_items,
            legend_ncol=legend_ncol
        )

    if owns_fig: # The caller saves, shows & closes a provided figure
        # save/show once
        fig.tight_layout()
        _final_save_show(fig, file=file, dpi=dpi, transparent=transparent, PDB_pt=PDB_pt, icon='cat', show=show)
    return fig, axes

def dist(graph: str, df: pd.DataFrame | str, x: str, cols: str = None, cols_order: list = None, cols_exclude: list | str = None, bins: int = 40, log10_low: int = 0,
        offset_spacing: float = None, offset_norm: str = 'max', offset_fill: bool = True, offset_alpha: float = 1, offset_bw_adjust: float = 1, offset_grid: int = 200, offset_ticks: bool = True,
        offset_stat: str | bool = None, offset_stat_graph: str = 'swarm', offset_stat_width: float = 0.5,
        offset_stat_height: float = 0.5, offset_stat_shift: float = 0.25, offset_stat_size: float = 5,
        offset_stat_axis: str = '', offset_stat_dims: str | tuple = (0, 0),
        offset_stat_reps: str = None, offset_stat_errorbar: str = 'sd', offset_stat_errwid: int = 1, offset_stat_errcap: float = 3,
        offset_stat_ref: str | list = None, offset_stat_ref_axis: str = '', offset_stat_ref_dims: str | tuple = (0, 0),
        offset_stat_ref_paired: bool = False,
        file: str = None, palette_or_cmap: str | list | dict | mcolors.Colormap = 'colorblind', palette_shift: int = 0, edgecol: str = 'black', lw: int = 1,
        line: float | list[float] = None, facetx: str = None, facety: str = None, facetx_order: list = None, facety_order: list = None, subplot_titles: str | list = 'facet_values',
        figsize: tuple=(6,6), title: str = '', title_size: int = 12, title_weight: str = 'bold', title_font: str = 'Arial',
        x_axis: str = '', x_axis_size: int = 12, x_axis_weight: str = 'bold', x_axis_font: str = 'Arial', x_axis_scale: str = 'linear', x_axis_dims: tuple | list[tuple] = (0, 0), x_axis_pad: int = None, x_ticks_size: int = 12, x_ticks_rot: int = 0, x_ticks_font: str = 'Arial', x_ticks: list = [],
        y_axis: str = '', y_axis_size: int = 12, y_axis_weight: str = 'bold', y_axis_font: str = 'Arial', y_axis_scale: str = 'linear', y_axis_dims: tuple | list[tuple] = (0, 0), y_axis_pad: int = None, y_ticks_size: int = 12, y_ticks_rot: int = 0, y_ticks_font: str = 'Arial', y_ticks: list = [],
        legend_title: str = '', legend_title_size: int = 12, legend_title_weight: str = 'bold', legend_size: int = 12, legend_bbox_to_anchor: tuple = (1, 1), legend_loc: str = 'upper left', legend_items: tuple = (0, 0), legend_ncol: int = 1, legend_mode: str = "figure",
        dpi: int = 0, transparent: bool = True, show: bool = True, space_capitalize: bool = True, fig=None, **kwargs):
    ''' 
    dist(): creates distribution graphs

    Parameters:
    graph (str): graph type (hist, kde, hist_kde, offset, half_offset;
                             offset & half_offset stack one density curve per cols value on its own baseline,
                             which do not overlap for offset & overlap by half for half_offset)
    df (dataframe | str): pandas dataframe (or file path)
    x (str): x-axis column name
    cols (str, optional): color column name
    cols_order (list, optional): color column values order
    cols_exclude (list | str, optional): color column values exclude
    bins (int, optional): # of bins for histogram
    log10_low (int, optional): log scale lower bound
    offset_spacing (float, optional): baseline spacing for offset graphs in trace heights (Default: None; 1 for offset & 0.5 for half_offset)
    offset_norm (str, optional): offset graph trace scaling; 'max' gives every trace the same height & 'common' keeps densities comparable (Default: 'max')
    offset_fill (bool, optional): fill offset graph traces with their color (Default: True)
    offset_alpha (float, optional): offset graph fill transparency (0 to 1; Default: 1)
    offset_bw_adjust (float, optional): multiplier for the offset graph kernel bandwidth (Default: 1; < 1 is less smooth)
    offset_grid (int, optional): # of points that offset graph densities are evaluated on (Default: 200)
    offset_ticks (bool, optional): label offset graph baselines with cols values instead of making a legend (Default: True)
    offset_stat (str | bool, optional): add a cat() style panel to the right of each offset graph panel holding 1 summary
                                       statistic per baseline (Default: None; 'mean', 'gmean', or 'auto'/True, which is
                                       'gmean' when x_axis_scale is 'log' & 'mean' otherwise)
    offset_stat_graph (str, optional): the cat() graph type the statistic is drawn as (Default: 'swarm'; bar, box, violin,
                                      swarm, strip, point & the pairs bar_swarm, box_swarm, violin_swarm, bar_strip,
                                      box_strip, violin_strip, whose layers are drawn in the order they are named).
                                      swarm, strip, box & violin draw every offset_stat_reps replicate, so they say more
                                      than a bar does but need replicates; box & violin fall back to a point below 2 of
                                      them. Error bars belong to the bar & point layers, since the rest show the spread.
    offset_stat_width (float, optional): width of each offset_stat panel relative to its offset graph panel
                                        (Default: 0.5, which gives the offset graph 2/3 of the pair & the statistic 1/3;
                                        1 splits them evenly & 0.4 makes the statistic panel a narrow sidebar)
    offset_stat_height (float, optional): offset_stat mark thickness in offset_spacing units (Default: 0.5)
    offset_stat_shift (float, optional): raise each offset_stat mark off its baseline by this many offset_spacing units
                                        (Default: 0.25, half of offset_stat_height, which rests a bar on its baseline
                                        the way its trace does; 0 centers the mark on the baseline instead)
    offset_stat_size (float, optional): marker size for the point, swarm & strip marks (Default: 5)
    offset_stat_axis (str, optional): offset_stat panel axis name (Default: ''; the statistic's name)
    offset_stat_dims (str | tuple, optional): offset_stat panel axis dimensions (Default: (0,0), which autoscales over the
                                             statistics & replicates of every panel, closing in on them so that small
                                             differences are readable, or out to whole decades / 0 when offset_stat_graph
                                             holds a bar, which has to start at the axis & still have length to read;
                                             'match' takes the same window as the offset graph beside it, so both panels
                                             carry the same ticks, & (start, end) sets them outright)
    offset_stat_reps (str, optional): replicate column name (Default: None; a baseline's values are pooled into 1 statistic).
                                     Given one, offset_stat is computed per replicate & the mark is drawn from those, so it
                                     summarizes replicates rather than pooled values.
    offset_stat_errorbar (str, optional): offset_stat_reps spread, 'sd' or 'sem' (Default: 'sd'; None leaves the error bars out).
                                         A geometric mean takes its spread in log space, so its error bar is multiplicative.
    offset_stat_errwid (int, optional): offset_stat error bar line width (Default: 1)
    offset_stat_errcap (float, optional): offset_stat error bar cap size in points (Default: 3)
    offset_stat_ref (str | list, optional): cols value(s) whose statistic is the reference for a further panel holding every
                                           baseline's % difference from it, 100 * (value / reference - 1), so the reference
                                           sits at 0 (Default: None; several values are combined into 1 reference).
                                           Setting it turns offset_stat on as 'auto' when it is not set already.
    offset_stat_ref_axis (str, optional): offset_stat_ref panel axis name (Default: ''; '% difference')
    offset_stat_ref_paired (bool, optional): divide each offset_stat_reps replicate by its own replicate's reference rather
                                            than by 1 reference shared by them all (Default: False). Pairing cancels what a
                                            replicate shares across baselines, so it suits replicates that are batches, but
                                            it puts every reference replicate at exactly 0% & so hides the noise floor the
                                            other baselines are read against.
    offset_stat_ref_dims (tuple, optional): offset_stat_ref panel axis dimensions (Default: (0,0), which autoscales over every
                                           panel's % differences; (start, end) sets them outright. 'match' is not available,
                                           since a % difference is not in x units.)
    file (str, optional): output plot file path
    palette_or_cmap (str | list | dict | Colormap, optional): seaborn color palette name,
                                                            matplotlib color map (name or object),
                                                            list of colors (i.e., ['#4EC569','red']),
                                                            or {category: color} dictionary
    palette_shift (int, optional): shift palette_or_cmap colors by n (Default: 0; i.e., 1 starts at the 2nd color & -1 shifts the other direction)
    edgecol (str, optional): point edge color
    lw (int, optional): line width
    line (float | list[float], optional): add vertical line(s) at x value(s), which are given in x units even when the
                                         graph is drawn on a log scale & are also drawn on the offset_stat bar panels
    facetx (str, optional): column name for facet columns (creates one subplot per category in this column, arranged in separate columns)
    facety (str, optional): column name for facet rows (creates one subplot per category in this column, arranged in seperate rows)
    facetx_order (list, optional): order of facet columns
    facety_order (list, optional): order of facet rows
    subplot_titles (str | list, optional): Subplot titles can be set to facet values (Default: 'facet_values'), facet labels with values ('facet_labels'), custom titles (must provide same number of titles as subplots), or none
    figsize (tuple, optional): figure size
    title (str, optional): plot title
    title_size (int, optional): plot title font size
    title_weight (str, optional): plot title bold, italics, etc.
    title_font (str, optional): plot title font
    x_axis (str, optional): x-axis name
    x_axis_size (int, optional): x-axis name font size
    x_axis_weight (str, optional): x-axis name bold, italics, etc.
    x_axis_font (str, optional): x-axis font
    x_axis_scale (str, optional): x-axis scale linear, log, etc.
    x_axis_dims (tuple | list[tuple], optional): x-axis dimensions (start, end); a list sets 1 per facetx column or 1 per panel (row-major), where (0,0) autoscales
    x_axis_pad (int, optional): x-axis label padding
    x_ticks_size (int, optional): x-axis ticks font size
    x_ticks_rot (int, optional): x-axis ticks rotation
    x_ticks_font (str, optional): x-ticks font
    x_ticks (list, optional): x-axis tick values
    y_axis (str, optional): y-axis name
    y_axis_size (int, optional): y-axis name font size
    y_axis_weight (str, optional): y-axis name bold, italics, etc.
    y_axis_font (str, optional): y-axis font
    y_axis_scale (str, optional): y-axis scale linear, log, etc.
    y_axis_dims (tuple | list[tuple], optional): y-axis dimensions (start, end); a list sets 1 per facety row or 1 per panel (row-major), where (0,0) autoscales
    y_axis_pad (int, optional): y-axis label padding
    y_ticks_size (int, optional): y-axis ticks font size
    y_ticks_rot (int, optional): y-axis ticks rotation
    y_ticks_font (str, optional): y_ticks font
    y_ticks (list, optional): y-axis tick values
    legend_title (str, optional): legend title
    legend_title_size (str, optional): legend title font size
    legend_title_weight (str, optional): legend title bold, italics, etc.
    legend_size (str, optional): legend font size
    legend_bbox_to_anchor (tuple, optional): coordinates for bbox anchor
    legend_loc (str): legend location
    legends_items (tuple, optional): legend items to show (start, end)
    legend_ncol (tuple, optional): # of columns
    legend_mode (str, optional): legend mode (options: "figure", "first",
    dpi (int, optional): figure dpi (Default: 1200 for non-HTML, 150 for HTML)
    transparent (bool, optional): whether to save static images with transparent background (default: True)
    show (bool, optional): show plot (Default: True)
    space_capitalize (bool, optional): use re_un_cap() method when applicable (Default: True)
    fig (Figure | SubFigure, optional): draw into this figure instead of making one, which ignores figsize
                                       & leaves the layout, saving & showing to the caller (Default: None; see grid())

    Dependencies: os, matplotlib, seaborn, io, formatter(), _offset_density(), _offset_stats(),
                  _offset_stats_relative(), _offset_cat_marks(), re_un_cap(), & round_up_pow_10()
    '''
    # Get dataframe from file path if needed
    if type(df) == str:
        df = io.get(pt=df)
    else:
        df = df.copy()

    # Omit excluded data
    if type(cols_exclude) == list and cols is not None:
        for exclude in cols_exclude:
            df = df[df[cols] != exclude]
    elif type(cols_exclude) == str and cols is not None:
        df = df[df[cols] != cols_exclude]

    faceting = (facetx is not None) or (facety is not None)

    # Global hue palette so colors do not restart per subplot
    if cols is not None:
        palette = _category_color_map(
            df[cols],
            palette_or_cmap=palette_or_cmap,
            order=cols_order,
            shift=palette_shift
        )
    else:
        palette = resolve_palette(palette_or_cmap, shift=palette_shift)

    # Offset graph setup (baselines are shared across facets so traces line up)
    offsets = ['offset', 'half_offset']
    if graph in offsets:
        if offset_norm not in ['max', 'common']:
            raise ValueError("Invalid offset_norm! max, common")
        offset_cats = _facet_values(df, cols, order=cols_order) # [None] when cols is not specified
        offset_spacing = offset_spacing if offset_spacing is not None else (1 if graph == 'offset' else 0.5)
        if cols is None:
            offset_colors = {None: palette_colors(palette_or_cmap, n_colors=1, shift=palette_shift)[0]}
        else:
            offset_colors = palette

    # Summary statistic panel(s) beside every offset graph panel
    if offset_stat_ref is not None and offset_stat is None:
        offset_stat = 'auto' # The % difference panel is of a statistic, so turn the statistic on
    if offset_stat_ref is not None and not isinstance(offset_stat_ref, (list, tuple)):
        offset_stat_ref = [offset_stat_ref]

    def _check_stat_dims(dims, name):
        if dims != 'match' and not (isinstance(dims, (tuple, list)) and len(dims) == 2):
            raise ValueError(f"Invalid {name}! 'match', (0,0), or (start, end)")

    if offset_stat is not None and offset_stat is not False:
        if graph not in offsets:
            raise ValueError("offset_stat only applies to offset & half_offset graphs!")
        if offset_stat is True or offset_stat == 'auto':
            offset_stat = 'gmean' if x_axis_scale == 'log' else 'mean' # A log scale asks for the geometric mean
        if offset_stat not in ('mean', 'gmean'):
            raise ValueError("Invalid offset_stat! mean, gmean, auto")
        if offset_stat_errorbar not in ('sd', 'sem', None):
            raise ValueError("Invalid offset_stat_errorbar! sd, sem, None")
        for layer in str(offset_stat_graph).split('_'):
            if layer not in ('bar', 'box', 'violin', 'swarm', 'strip', 'point'):
                raise ValueError("Invalid offset_stat_graph! bar, box, violin, swarm, strip, point & their _ pairs")
        _check_stat_dims(offset_stat_dims, 'offset_stat_dims')
        _check_stat_dims(offset_stat_ref_dims, 'offset_stat_ref_dims')
        if offset_stat_ref is not None and offset_stat_ref_dims == 'match':
            raise ValueError("offset_stat_ref_dims cannot match the offset graph! % difference is not in x units")
    else:
        offset_stat, offset_stat_ref = None, None

    legend_cols = None if (graph in offsets and offset_ticks) else cols # Offset graphs label baselines instead of making a legend

    # Set global autoscale limits if not provided (lists hold 1 entry per facet column/row/panel)
    x_axis_dims, y_axis_dims = _norm_axis_dims(x_axis_dims), _norm_axis_dims(y_axis_dims)
    def _autoscale(df_dims, x_dims, y_dims):
        return autoscale_xy(
            df=df_dims, x=x, y=None, x_axis_dims=x_dims, y_axis_dims=y_dims,
            x_axis_scale=x_axis_scale, y_axis_scale=y_axis_scale
        )
    x_axis_dims, y_axis_dims = _autoscale(df, x_axis_dims, y_axis_dims)

    # --- Build facet layout ---
    col_vals = _facet_values(df, facetx, order=facetx_order)
    row_vals = _facet_values(df, facety, order=facety_order)
    ncols = len(col_vals)
    nrows = len(row_vals)

    # 1 statistic per baseline per panel, computed up front so every stat panel shares 1 set of limits
    stat_values, ref_values = {}, {}
    stat_dims_auto, ref_dims_auto = (0, 1), (0, 1) # Fallback when there is nothing to summarize

    # A bar runs from the axis, so it needs 0 or a whole decade to start at & still have length
    # to read. Every other mark sits where its value is, so its window can close in on the values
    # instead, which is what makes small differences between baselines visible.
    anchored = offset_stat is not None and 'bar' in str(offset_stat_graph).split('_')

    def _stat_autoscale(panels, scale, zero=False):
        """1 window wide enough for every panel's marks, replicates & error bars alike."""
        finite = [value for panel in panels.values() for summary in panel.values()
                  if summary is not None
                  for value in list(summary['reps'].values()) + [summary['center'], summary['lower'],
                                                                 summary['upper']]
                  if value is not None and np.isfinite(value)]
        if not finite:
            return None
        if scale == 'log':
            positive = [value for value in finite if value > 0]
            if not positive:
                return None
            low, high = np.log10(min(positive)), np.log10(max(positive))
            if anchored:
                return (float(10 ** np.floor(low)), float(10 ** np.ceil(high)))
            pad = max((high - low) * 0.1, 0.05) # A tenth of the span, & never a hairline window
            return (float(10 ** (low - pad)), float(10 ** (high + pad)))
        lower, upper = autoscale_limits(finite + ([0] if (anchored or zero) else []))
        if not (anchored or zero):
            return (lower, upper)
        return (0 if min(finite) >= 0 else lower, 0 if max(finite) <= 0 else upper)

    if offset_stat is not None:
        for i, r in enumerate(row_vals):
            for j, c in enumerate(col_vals):
                df_stat = _subset_for_facet(df, facetx=facetx, facety=facety, c=c, r=r)
                if len(df_stat) > 0:
                    stat_values[(i, j)] = _offset_stats(df_stat, x, cols=cols, cats=offset_cats, stat=offset_stat,
                                                        reps=offset_stat_reps, errorbar=offset_stat_errorbar)
        stat_dims_auto = _stat_autoscale(stat_values, x_axis_scale) or stat_dims_auto

        if offset_stat_ref is not None: # Every panel against its own reference baseline(s)
            missing = [cat for cat in offset_stat_ref if cat not in offset_cats]
            if missing:
                raise ValueError(f"offset_stat_ref is not among the traces! {missing}")
            ref_values = {key: _offset_stats_relative(panel, offset_stat_ref, stat=offset_stat,
                                                      errorbar=offset_stat_errorbar,
                                                      paired=offset_stat_ref_paired)
                          for key, panel in stat_values.items()}
            # 0 is the reference itself, so it belongs in view whatever the marks are
            ref_dims_auto = _stat_autoscale(ref_values, 'linear', zero=True) or ref_dims_auto

    fig, owns_fig = _resolve_fig(fig, figsize)
    sharex = _axis_dims_share(x_axis_dims, 'x', nrows, ncols, facety is not None)
    sharey = _axis_dims_share(y_axis_dims, 'y', nrows, ncols, facetx is not None)
    subplots_kwargs = {}
    # Each facet column holds a distribution panel plus its statistic panel(s)
    stat_panels = 0 if offset_stat is None else (2 if offset_stat_ref is not None else 1)
    span = 1 + stat_panels
    if stat_panels:
        if sharex is True:
            sharex = 'col' # The panel types alternate across a row, so only share down each column
        subplots_kwargs['gridspec_kw'] = {'width_ratios': [1] + [offset_stat_width] * stat_panels}
        subplots_kwargs['gridspec_kw']['width_ratios'] *= ncols
    axes = fig.subplots(
        nrows=nrows,
        ncols=ncols * span,
        sharex=sharex,
        sharey=sharey,
        **subplots_kwargs
    )
    axes = np.array(axes).reshape(nrows, -1)
    if stat_panels: # 1 distribution panel then its statistic panel(s), repeated per facet column
        grid = axes
        axes, stat_axes = grid[:, 0::span], grid[:, 1::span]
        ref_axes = grid[:, 2::span] if stat_panels == 2 else None
    else:
        stat_axes, ref_axes = None, None

    # Helper to determine bins for histogram-based graphs
    def _make_bins(df_sub):
        if not isinstance(bins, int):
            return bins

        if x_axis_scale == 'log':
            return np.logspace(
                np.log10(df_sub[x]).min(),
                np.log10(df_sub[x]).max(),
                bins + 1
            )
        return np.linspace(df_sub[x].min(), df_sub[x].max(), bins + 1)


    def _draw_panel(df_sub, ax, *, c=None, r=None, i=0, j=0):
        plt.sca(ax)

        x_plot = x
        x_axis_scale_panel = x_axis_scale
        x_axis_panel_default = x
        x_axis_dims_panel, y_axis_dims_panel = _facet_panel_dims(
            df, x_axis_dims, y_axis_dims, i=i, j=j, c=c, r=r, nrows=nrows, ncols=ncols,
            facetx=facetx, facety=facety, autoscale=_autoscale
        )

        if x_axis_scale == 'log' and graph in ['kde', 'hist_kde'] + offsets:
            x_plot = f'log10({x})'
            df_sub = df_sub.copy()
            df_sub[x_plot] = np.maximum(np.log10(df_sub[x]), log10_low)
            x_axis_scale_panel = 'linear'
            x_axis_panel_default = x # The ticks read 10^n, so the label is the column, not log10(column)
            if x_axis_dims_panel != (0, 0): # Limits are in x units, so move them to log10 units too
                x_axis_dims_panel = tuple(max(np.log10(dim), log10_low) if dim > 0 else log10_low
                                          for dim in x_axis_dims_panel)

        if graph == 'hist':
            sns.histplot(
                data=df_sub,
                x=x_plot,
                kde=False,
                bins=_make_bins(df_sub),
                hue=cols,
                hue_order=cols_order,
                edgecolor=edgecol,
                linewidth=lw,
                palette=palette,
                ax=ax,
                **kwargs
            )
            y_plot = ''
            y_axis_default = 'Count'
            ax.yaxis.set_major_locator(MaxNLocator(integer=True))

        elif graph == 'kde':
            sns.kdeplot(
                data=df_sub,
                x=x_plot,
                hue=cols,
                hue_order=cols_order,
                linewidth=lw,
                palette=palette,
                cut=0,
                common_norm=False,
                ax=ax,
                **kwargs
            )
            y_plot = ''
            y_axis_default = 'Density'

        elif graph == 'hist_kde':
            sns.histplot(
                data=df_sub,
                x=x_plot,
                kde=True,
                bins=_make_bins(df_sub),
                hue=cols,
                hue_order=cols_order,
                edgecolor=edgecol,
                linewidth=lw,
                palette=palette,
                ax=ax,
                **kwargs
            )
            y_plot = ''
            y_axis_default = 'Count'
            ax.yaxis.set_major_locator(MaxNLocator(integer=True))

        elif graph in offsets:
            vals = pd.to_numeric(df_sub[x_plot], errors='coerce').dropna()
            grid = np.linspace(vals.min(), vals.max(), offset_grid)

            # Density per cols value on the shared grid
            curves = {cat: _offset_density(vals if cat is None else df_sub.loc[df_sub[cols] == cat, x_plot],
                                           grid, bw_adjust=offset_bw_adjust)
                      for cat in offset_cats}
            peaks = [curve.max() for curve in curves.values() if curve is not None and curve.max() > 0]
            peak = max(peaks) if peaks else 1

            n = len(offset_cats)
            for k, cat in enumerate(offset_cats): # First cols value on top, later ones drawn in front
                curve = curves[cat]
                if curve is None:
                    continue
                scale = curve.max() if offset_norm == 'max' else peak
                if scale > 0:
                    curve = curve / scale

                base = (n - 1 - k) * offset_spacing
                color = offset_colors.get(cat, offset_colors.get(str(cat), 'grey'))

                if offset_fill:
                    ax.fill_between(grid, base, base + curve, color=color, alpha=offset_alpha,
                                    lw=0, zorder=2 * k, label=str(cat), **kwargs)
                    outline = edgecol
                else:
                    outline = color
                ax.plot(grid, base + curve, color=outline, lw=lw, zorder=2 * k + 1,
                        label=None if offset_fill else str(cat), **({} if offset_fill else kwargs))
                ax.plot([grid[0], grid[-1]], [base, base], color=outline, lw=lw, zorder=2 * k + 1)

            ax.set_ylim(-0.05, (n - 1) * offset_spacing + 1.05)
            if offset_ticks and cols is not None: # Label each baseline with its cols value
                ax.set_yticks([(n - 1 - k) * offset_spacing for k in range(n)])
                ax.set_yticklabels([_fmt_name(str(cat), space_capitalize) for cat in offset_cats])
            elif cols is None:
                ax.set_yticks([])
            else:
                ax.set_yticks([])
                ax.legend(title=legend_title if legend_title != '' else cols)

            y_plot = ''
            y_axis_default = cols if (cols is not None and offset_ticks) else 'Density'

        else:
            raise ValueError("Invalid graph! hist, kde, hist_kde, offset, half_offset")

        # Optional: add line
        if line is not None:
            for value in ([line] if np.isscalar(line) else list(line)):
                if x_plot != x: # The panel holds log10 values, so move the line there too
                    if value <= 0:
                        continue # log10 of 0 or a negative value is undefined
                    value = max(np.log10(value), log10_low)
                ax.axvline(x=value, color='black', linestyle='--', linewidth=lw, zorder=0)

        x_axis_panel, y_axis_panel = _facet_axis_labels(
            x_axis,
            y_axis,
            x_default=x_axis_panel_default,
            y_default=y_axis_default,
            facetx=facetx,
            facety=facety,
            c=c,
            r=r,
            j=j,
            i=i,
            ncols=ncols,
            nrows=nrows,
            space_capitalize=space_capitalize
        )

        _apply_formatter_on_ax(
            ax=ax,
            df_sub=df_sub,
            graph=graph,
            x=x_plot,
            y=y_plot,
            cols=legend_cols,
            file=file,
            title='' if faceting else title,
            title_size=title_size,
            title_weight=title_weight,
            title_font=title_font,
            x_axis=x_axis_panel,
            x_axis_size=x_axis_size,
            x_axis_weight=x_axis_weight,
            x_axis_font=x_axis_font,
            x_axis_scale=x_axis_scale_panel,
            x_axis_dims=x_axis_dims_panel,
            x_axis_pad=x_axis_pad,
            x_ticks_size=x_ticks_size,
            x_ticks_rot=x_ticks_rot,
            x_ticks_font=x_ticks_font,
            x_ticks=x_ticks,
            y_axis=y_axis_panel,
            y_axis_size=y_axis_size,
            y_axis_weight=y_axis_weight,
            y_axis_font=y_axis_font,
            y_axis_scale=y_axis_scale,
            y_axis_dims=y_axis_dims_panel,
            y_axis_pad=y_axis_pad,
            y_ticks_size=y_ticks_size,
            y_ticks_rot=y_ticks_rot,
            y_ticks_font=y_ticks_font,
            y_ticks=y_ticks,
            legend_title=legend_title,
            legend_title_size=legend_title_size,
            legend_title_weight=legend_title_weight,
            legend_size=legend_size,
            legend_bbox_to_anchor=legend_bbox_to_anchor,
            legend_loc=legend_loc,
            legend_items=legend_items,
            legend_ncol=legend_ncol,
            legend_columnspacing=0,
            legend_handletextpad=0.5,
            legend_labelspacing=0.5,
            legend_borderpad=0.5,
            legend_handlelength=1,
            dpi=dpi,
            transparent=transparent,
            show=False,
            space_capitalize=space_capitalize,
            PDB_pt=None,
            icon='histogram',
            cats_order=None
        )

        if x_plot != x: # The values were log10 transformed, so the axis is linear in decades
            log10_ticks(ax, 'x')

    def _draw_stat_panel(ax, dist_ax, stats, *, c=None, r=None, i=0, j=0, relative=False):
        """
        _draw_stat_panel(): Draw 1 cat() style mark per offset graph baseline on the panel beside it

        Parameters:
        ax (plt.Axes): statistic panel axis
        dist_ax (plt.Axes): the offset graph panel that the marks line up with
        stats (dict): {cols value: statistic} for this panel
        c, r: facet column & row values (Default: None)
        i, j (int, optional): facet row & column indices (Default: 0)
        relative (bool, optional): the panel holds % difference from offset_stat_ref rather than the
                                   statistic itself, which is a linear quantity whatever the x-axis
                                   scale is & which reads against 0 (Default: False)
        """
        scale = 'linear' if relative else x_axis_scale
        dims_spec = offset_stat_ref_dims if relative else offset_stat_dims
        dims_auto = ref_dims_auto if relative else stat_dims_auto

        if dims_spec == 'match': # The same window as the offset graph, in x units
            dims, _ = _facet_panel_dims(
                df, x_axis_dims, y_axis_dims, i=i, j=j, c=c, r=r, nrows=nrows, ncols=ncols,
                facetx=facetx, facety=facety, autoscale=_autoscale
            )
            dims = dims_auto if tuple(dims) == (0, 0) else tuple(dims)
        elif tuple(dims_spec) == (0, 0):
            dims = dims_auto
        else:
            dims = tuple(dims_spec)

        ax.set_xscale(scale) # Set before the marks, so a swarm spreads against the window it is drawn in
        ax.set_xlim(dims[0], dims[1])

        n = len(offset_cats)
        if relative: # Every mark reads against the reference at 0
            base = 0
        else: # A log axis cannot start a bar at 0, & neither can an axis that opens above it
            base = dims[0] if (scale == 'log' or dims[0] > 0) else 0

        for k, cat in enumerate(offset_cats): # Same baselines as the offset graph, so the rows line up
            summary = stats.get(cat)
            if summary is None:
                continue
            value = summary['center']
            if value is None or not np.isfinite(value) or (scale == 'log' and value <= 0):
                continue

            _offset_cat_marks(
                ax, offset_stat_graph,
                (n - 1 - k) * offset_spacing + offset_spacing * offset_stat_shift, summary,
                scale=scale, dims=dims, base=base, height=offset_spacing * offset_stat_height,
                color=offset_colors.get(cat, offset_colors.get(str(cat), 'grey')),
                edgecol=edgecol, lw=lw, alpha=offset_alpha, size=offset_stat_size,
                errwid=offset_stat_errwid, errcap=offset_stat_errcap, seed=k
            )

        ax.set_xlim(dims[0], dims[1]) # A box or violin autoscales as it is drawn, so pin it again
        ax.set_ylim(*dist_ax.get_ylim())
        if scale == 'log':
            # 10^n majors with the decade in between as minors, labeled a step under them
            log_ticks(ax, 'x', minor_size=_MINOR_TICK_SCALE*x_ticks_size)

        if relative: # The reference itself, which every other baseline is read against
            ax.axvline(x=0, color='black', linestyle='--', linewidth=lw, zorder=0)
        elif line is not None: # The marks are in x units too, so the same reference applies
            for value in ([line] if np.isscalar(line) else list(line)):
                if scale == 'log' and value <= 0:
                    continue
                ax.axvline(x=value, color='black', linestyle='--', linewidth=lw, zorder=0)

        stat_axis = offset_stat_ref_axis if relative else offset_stat_axis
        if stat_axis == '':
            stat_axis = '% difference' if relative else ('Geometric mean' if offset_stat == 'gmean' else 'Mean')
        ax.set_xlabel(stat_axis if i == nrows - 1 else '', fontsize=x_axis_size, fontweight=x_axis_weight,
                      fontfamily=x_axis_font, labelpad=x_axis_pad)
        ax.set_ylabel('')
        ax.tick_params(axis='y', left=False, labelleft=False) # The baselines are labeled on the offset graph panel
        ax.tick_params(axis='x', labelsize=x_ticks_size, labelrotation=x_ticks_rot)
        plt.setp(ax.get_xticklabels(), fontfamily=x_ticks_font,
                 ha='center' if x_ticks_rot == 0 else 'right')

    for i, r in enumerate(row_vals):
        for j, c in enumerate(col_vals):
            ax = axes[i, j]
            df_sub = _subset_for_facet(df, facetx=facetx, facety=facety, c=c, r=r)

            if len(df_sub) == 0:
                ax.set_visible(False)
                if stat_axes is not None:
                    stat_axes[i, j].set_visible(False)
                if ref_axes is not None:
                    ref_axes[i, j].set_visible(False)
                continue

            _draw_panel(df_sub, ax, c=c, r=r, i=i, j=j)

            if stat_axes is not None:
                _draw_stat_panel(stat_axes[i, j], ax, stat_values.get((i, j), {}), c=c, r=r, i=i, j=j)
            if ref_axes is not None:
                _draw_stat_panel(ref_axes[i, j], ax, ref_values.get((i, j), {}), c=c, r=r, i=i, j=j,
                                 relative=True)

            panel_title = _subplot_title(idx=i * ncols + j, c=c, r=r, 
                                        facetx=facetx, facety=facety, 
                                        subplot_titles=subplot_titles, title=title)

            if panel_title != '':
                ax.set_title(
                    panel_title,
                    fontsize=title_size,
                    fontweight=title_weight,
                    fontfamily=title_font
                )

            if legend_cols is not None and legend_mode != "figure":
                _handle_panel_legend(ax, legend_mode=legend_mode, i=i, j=j)

            _hide_inner_axis_labels(ax, i=i, j=j, nrows=nrows, ncols=ncols)

    if title != '' and faceting:
        fig.suptitle(title, fontsize=title_size, fontweight=title_weight, family=title_font)

    if legend_cols is not None and legend_mode == "figure":
        _legend_title = legend_title if legend_title != '' else cols

        _make_figure_legend(
            fig,
            axes,
            legend_title=_legend_title,
            legend_title_size=legend_title_size,
            legend_title_weight=legend_title_weight,
            legend_size=legend_size,
            legend_bbox_to_anchor=legend_bbox_to_anchor,
            legend_loc=legend_loc,
            legend_items=legend_items,
            legend_ncol=legend_ncol
        )

    if owns_fig: # The caller saves, shows & closes a provided figure
        fig.tight_layout()

        _final_save_show(
            fig,
            file=file,
            dpi=dpi,
            transparent=transparent,
            PDB_pt=None,
            icon='histogram',
            show=show
        )

        plt.close()
    return fig, axes

def heat(df: pd.DataFrame | str, x: str = None, y: str = None, vals: str = None, vals_dims: tuple = None,
        facetx: str = None, facety: str = None, facetx_order: list = None, facety_order: list = None, subplot_titles: str | list = 'facet_values',
        file: str = None, edgecol: str = 'black', lw: int = 1, annot: bool = False, center: float = None, cmap: str | list | mcolors.Colormap = "Reds", sq: bool = True,
        cbar: bool=True, cbar_label: str=None, cbar_label_size: int=None, cbar_label_weight: str='bold', cbar_tick_size: int=None, cbar_shrink: float=None, cbar_aspect: int=None, cbar_pad: float=None, cbar_orientation: str=None, cbar_mode: str = "figure",
        title: str = '', title_size: int = 12, title_weight: str = 'bold', title_font: str = 'Arial', figsize: tuple=(6,6),
        x_axis: str = '', x_axis_size: int = 12, x_axis_weight: str = 'bold', x_axis_font: str = 'Arial', x_axis_pad: int = None, x_ticks_size: int = 12, x_ticks_rot: int = 45, x_ticks_font: str = 'Arial',
        y_axis: str = '', y_axis_size: int = 12, y_axis_weight: str = 'bold', y_axis_font: str = 'Arial', y_axis_pad: int = None, y_ticks_size: int = 12, y_ticks_rot: int = 0, y_ticks_font: str = 'Arial',
        dpi: int = 0, transparent: bool = True, show: bool = True, space_capitalize: bool = True, fig=None, **kwargs):
    '''
    heat(): creates heat plot related graphs

    Parameters:
    df (dataframe | str): pandas dataframe (or file path)
    x (str, optional): x-axis column name to split tidy-formatted dataframe into a dictionary pivot-formatted dataframes (Default: None)
    y (str, optional): y-axis column name to split tidy-formatted dataframe into a dictionary pivot-formatted dataframes (Default: None)
    vals (str, optional): value column name to split tidy-formatted dataframe into a dictionary pivot-formatted dataframes (Default: None)
    vals_dims (tuple, optional): value column minimum and maximum formatted (vmin, vmax; Default: None)
    facetx (str, optional): column name for facet columns (creates one subplot per category in this column, arranged in separate columns)
    facety (str, optional): column name for facet rows (creates one subplot per category in this column, arranged in seperate rows)
    facetx_order (list, optional): order of facet columns
    facety_order (list, optional): order of facet rows
    subplot_titles (str | list, optional): Subplot titles can be set to facet values (Default: 'facet_values'), facet labels with values ('facet_labels'), custom titles (must provide same number of titles as subplots), or none
    file (str, optional): output plot file path
    edgecol (str, optional): point edge color
    lw (int, optional): line width
    annot (bool, optional): annotate values
    center (float, optional): center value for colormap
    cmap (str | list | Colormap, optional): matplotlib color map (name or object),
                                           seaborn color palette name, or list of colors
    sq (bool, optional): square dimensions (Default: True)
    cbar (bool, optional): show colorbar (Default: True)
    cbar_label (str, optional): colorbar label
    cbar_label_size (int, optional): colorbar label font size
    cbar_label_weight (str, optional): colorbar label bold, normal, & heavy
    cbar_tick_size (int, optional): colorbar tick font size
    cbar_shrink (float, optional): colorbar shrink factor
    cbar_aspect (int, optional): colorbar aspect ratio
    cbar_pad (float, optional): colorbar padding
    cbar_orientation (str, optional): colorbar orientation ('vertical' | 'horizontal')
    cbar_mode (str, optional): colorbar mode ('figure', 'each', 'none')
    title (str, optional): plot title
    title_size (int, optional): plot title font size
    title_weight (str, optional): plot title bold, italics, etc.
    title_font (str, optional): plot title font
    figsize (tuple, optional): figure size per subplot
    x_axis (str, optional): x-axis name
    x_axis_size (int, optional): x-axis name font size
    x_axis_weight (str, optional): x-axis name bold, italics, etc.
    x_axis_font (str, optional): x-axis font
    x_axis_pad (int, optional): x-axis label padding
    x_ticks_size (int, optional): x-axis ticks font size
    x_ticks_rot (int, optional): x-axis ticks rotation
    x_ticks_font (str, optional): x-ticks font
    y_axis (str, optional): y-axis name
    y_axis_size (int, optional): y-axis name font size
    y_axis_weight (str, optional): y-axis name bold, italics, etc.
    y_axis_font (str, optional): y-axis font
    y_axis_pad (int, optional): y-axis label padding
    y_ticks_size (int, optional): y-axis ticks font size
    y_ticks_rot (int, optional): y-axis ticks rotation
    y_ticks_font (str, optional): y-ticks font
    dpi (int, optional): figure dpi (Default: 1200 for non-HTML, 150 for HTML)
    transparent (bool, optional): whether to save static images with transparent background (default: True)
    show (bool, optional): show plot (Default: True)
    space_capitalize (bool, optional): use re_un_cap() method when applicable (Default: True)
    fig (Figure | SubFigure, optional): draw into this figure instead of making one, which ignores figsize
                                       & leaves the layout, saving & showing to the caller (Default: None; see grid())

    Dependencies: os, matplotlib, seaborn, formatter(), re_un_cap(), & round_up_pow_10()
    '''
    # Get dataframe from file path if needed
    if type(df) == str:
        df = io.get(pt=df)
    else:
        df = df.copy()

    faceting = (facetx is not None) or (facety is not None)

    if (x is None or y is None or vals is None) and faceting:
        raise ValueError(
            "facetx/facety require tidy-formatted input with x, y, and vals specified."
        )

    # Accept a list of colors, a seaborn palette name, or a color map (name or object)
    cmap = _as_cmap(cmap)

    # colorbar kwargs
    cbar_kws = {}
    if cbar_label is not None:
        cbar_kws['label'] = cbar_label
    if cbar_shrink is not None:
        cbar_kws['shrink'] = cbar_shrink
    if cbar_aspect is not None:
        cbar_kws['aspect'] = cbar_aspect
    if cbar_pad is not None:
        cbar_kws['pad'] = cbar_pad
    if cbar_orientation is not None:
        cbar_kws['orientation'] = cbar_orientation

    # Global value normalization
    if vals_dims is None:
        if x is None or y is None or vals is None:
            vmin = df.min().min()
            vmax = df.max().max()
        else:
            vmin = df[vals].min()
            vmax = df[vals].max()
    else:
        vmin, vmax = vals_dims

    # Single-pivot input path
    if x is None or y is None or vals is None:
        dc = {'Pivot Table': df}
        x_default = df.columns.name if df.columns.name is not None else ''
        y_default = df.index.name if df.index.name is not None else ''

        nrows = 1
        ncols = 1

        fig, owns_fig = _resolve_fig(fig, figsize)
        axes = fig.subplots(
            nrows=nrows,
            ncols=ncols
        )
        axes = np.array(axes).reshape(1, 1)

        facet_specs = [(0, 0, None, None, dc['Pivot Table'])]

    else:
        x_default = x
        y_default = y

        col_vals = _facet_values(df, facetx, order=facetx_order)
        row_vals = _facet_values(df, facety, order=facety_order)

        ncols = len(col_vals)
        nrows = len(row_vals)

        fig, owns_fig = _resolve_fig(fig, figsize)
        axes = fig.subplots(
            nrows=nrows,
            ncols=ncols,
            sharex=facety is not None,
            sharey=facetx is not None
        )
        axes = np.array(axes).reshape(nrows, ncols)

        facet_specs = []
        for i, r in enumerate(row_vals):
            for j, c in enumerate(col_vals):
                df_sub = _subset_for_facet(
                    df,
                    facetx=facetx,
                    facety=facety,
                    c=c,
                    r=r
                )

                if len(df_sub) == 0:
                    facet_specs.append((i, j, c, r, None))
                    continue

                pivot = pd.pivot_table(
                    df_sub,
                    index=y,
                    columns=x,
                    values=vals,
                    aggfunc='mean'
                )

                facet_specs.append((i, j, c, r, pivot))

    # shared figure colorbar axis
    cbar_ax = None
    draw_fig_cbar = cbar and cbar_mode == "figure"

    if draw_fig_cbar and owns_fig: # Room for these coordinates is made by tight_layout(rect=...) below,
        if cbar_orientation == "horizontal": # so a provided figure lets seaborn place the colorbar instead
            cbar_ax = fig.add_axes([0.25, 0.04, 0.5, 0.03])
        else:
            cbar_ax = fig.add_axes([0.92, 0.15, 0.03, 0.7])

    def _format_heat_axis(ax, *, i=0, j=0, c=None, r=None, panel_title=''):
        if x is None or y is None or vals is None:
            x_axis_panel = x_axis if x_axis != '' else x_default
            y_axis_panel = y_axis if y_axis != '' else y_default
        else:
            nrows_, ncols_ = axes.shape

            x_axis_panel, y_axis_panel = _facet_axis_labels(
                x_axis,
                y_axis,
                x_default=x_default,
                y_default=y_default,
                facetx=facetx,
                facety=facety,
                c=c,
                r=r,
                j=j,
                i=i,
                ncols=ncols_,
                nrows=nrows_,
                space_capitalize=space_capitalize
            )

        ax.set_xlabel(
            x_axis_panel,
            fontsize=x_axis_size,
            fontweight=x_axis_weight,
            fontfamily=x_axis_font,
            labelpad=x_axis_pad
        )
        ax.set_ylabel(
            y_axis_panel,
            fontsize=y_axis_size,
            fontweight=y_axis_weight,
            fontfamily=y_axis_font,
            labelpad=y_axis_pad
        )

        if x_ticks_rot == 0:
            plt.setp(
                ax.get_xticklabels(),
                rotation=x_ticks_rot,
                ha="center",
                va='top',
                rotation_mode="anchor",
                fontname=x_ticks_font,
                fontsize=x_ticks_size
            )
        elif x_ticks_rot == 90:
            plt.setp(
                ax.get_xticklabels(),
                rotation=x_ticks_rot,
                ha="right",
                va='center',
                rotation_mode="anchor",
                fontname=x_ticks_font,
                fontsize=x_ticks_size
            )
        else:
            plt.setp(
                ax.get_xticklabels(),
                rotation=x_ticks_rot,
                ha="right",
                va='top',
                rotation_mode="anchor",
                fontname=x_ticks_font,
                fontsize=x_ticks_size
            )

        plt.setp(
            ax.get_yticklabels(),
            rotation=y_ticks_rot,
            va='center',
            ha="right",
            rotation_mode="anchor",
            fontname=y_ticks_font,
            fontsize=y_ticks_size
        )

        if panel_title != '':
            ax.set_title(
                panel_title,
                fontsize=title_size,
                fontweight=title_weight,
                fontfamily=title_font
            )

        ax.set_facecolor('white')

    def _format_cbar(ax):
        if len(ax.collections) == 0:
            return

        cb = ax.collections[0].colorbar
        if cb is None:
            return

        _center = center
        if _center is None:
            _center = (vmin + vmax) / 2

        if cbar_label is not None:
            cb.set_label(
                cbar_label,
                fontsize=cbar_label_size,
                fontweight=cbar_label_weight
            )

        cb.set_ticks([vmin, _center, vmax])

        if cbar_tick_size is not None:
            cb.ax.tick_params(labelsize=cbar_tick_size)

    # draw panels
    for idx, (i, j, c, r, pivot) in enumerate(facet_specs):
        ax = axes[i, j]

        if pivot is None or pivot.empty:
            ax.set_visible(False)
            continue

        panel_cbar = cbar and (
            cbar_mode == "each" or
            (cbar_mode == "figure" and idx == 0)
        )

        panel_cbar_ax = cbar_ax if (cbar_mode == "figure" and idx == 0) else None

        sns.heatmap(
            pivot,
            annot=annot,
            cmap=cmap,
            ax=ax,
            linecolor=edgecol,
            linewidths=lw,
            cbar=panel_cbar,
            cbar_ax=panel_cbar_ax,
            square=sq,
            vmin=vmin,
            vmax=vmax,
            center=center,
            cbar_kws=cbar_kws,
            **kwargs
        )

        panel_title = _subplot_title(idx=i * ncols + j, c=c, r=r, 
                                    facetx=facetx, facety=facety, subplot_titles=subplot_titles, title=title)

        _format_heat_axis(ax, i=i, j=j, c=c, r=r, panel_title=panel_title)

        if panel_cbar:
            _format_cbar(ax)

        if faceting:
            _hide_inner_axis_labels(ax, i=i, j=j, nrows=axes.shape[0], ncols=axes.shape[1])

    if title != '' and faceting:
        fig.suptitle(
            title,
            fontsize=title_size,
            fontweight=title_weight,
            family=title_font
        )

    if title == '' and file is not None and not faceting:
        _title = re_un_cap(".".join(file.split(".")[:-1])) if space_capitalize else ".".join(file.split(".")[:-1])
        axes[0, 0].set_title(
            _title,
            fontsize=title_size,
            fontweight=title_weight,
            fontfamily=title_font
        )

    if owns_fig: # The caller saves, shows & closes a provided figure
        if draw_fig_cbar:
            # leave room for shared cbar
            if cbar_orientation == "horizontal":
                fig.tight_layout(rect=[0, 0.08, 1, 1])
            else:
                fig.tight_layout(rect=[0, 0, 0.9, 1])
        else:
            fig.tight_layout()

        save_fig(
            file=file,
            fig=fig,
            dpi=dpi,
            transparent=transparent,
            icon='heat'
        )

        if show:
            ext = os.path.basename(file).split('.')[-1].lower() if file is not None else ''
            if ext not in ('html', 'json'):
                plt.show()
            else:
                mpld3.show()

        plt.close()
    return fig, axes

def stack(df: pd.DataFrame | str, x: str, y: str, cols: str, cutoff_group: str = '', cutoff_value: float = 0, cutoff_keep: bool = True, cols_order: list = [], x_order: list = [],
        facetx: str = None, facety: str = None, facetx_order: list = None, facety_order: list = None, subplot_titles: str | list = 'facet_values',
        file: str = None, palette_or_cmap: str | list | dict | mcolors.Colormap = 'tab20', palette_shift: int = 0, repeats: int = 1, errcap: int = 4, vertical: bool = True,
        figsize: tuple=(6,6), title: str = '', title_size: int = 12, title_weight: str = 'bold', title_font: str = 'Arial',
        x_axis: str = '', x_axis_size: int = 12, x_axis_weight: str = 'bold', x_axis_font: str = 'Arial', x_axis_pad: int = None, x_ticks_size: int = 12, x_ticks_rot: int = 0, x_ticks_font: str = 'Arial',
        y_axis: str = '', y_axis_size: int = 12, y_axis_weight: str = 'bold', y_axis_font: str = 'Arial', y_axis_dims: tuple | list[tuple] = (0, 0),  y_axis_pad: int = None, y_ticks_size: int = 12, y_ticks_rot: int = 0, y_ticks_font: str = 'Arial',
        legend_title: str = '', legend_title_size: int = 12, legend_title_weight: str = 'bold', legend_size: int = 12, legend_bbox_to_anchor: tuple = (1, 1), legend_loc: str = 'upper left', legend_ncol: int = 1, legend_mode: str = "figure",
        legend_columnspacing: int=0, legend_handletextpad: float=0.5, legend_labelspacing: float=0.5, legend_borderpad: float=0.5, legend_handlelength: float=1, html_size_multiplier: float=1.5,
        dpi: int = 0, transparent: bool = True, show: bool = True, space_capitalize: bool = True, PDB_pt: str = None, fig=None, **kwargs):
    ''' 
    stack(): creates stacked bar plot

    Parameters:
    df (dataframe | str): pandas dataframe (or file path)
    x (str, optional): x-axis column name
    y (str, optional): y-axis column name
    cols (str, optional): color column name
    cutoff_group (str, optional): column name to group by when applying cutoff
    cutoff_value (float, optional): y-axis values needs be greater than (e.g. 0)
    cutoff_keep (bool, optional): keep cutoff group even if below cutoff (Default: True)
    cols_order (list, optional): color column values order
    x_order (list, optional): x-axis column values order
    facetx (str, optional): column name for x-axis faceting
    facety (str, optional): column name for y-axis faceting
    facetx_order (list, optional): order of x-axis facet values
    facety_order (list, optional): order of y-axis facet values
    subplot_titles (str | list, optional): Subplot titles can be set to facet values (Default: 'facet_values'), facet labels with values ('facet_labels'), custom titles (must provide same number of titles as subplots), or none
    file (str, optional): output plot file path
    palette_or_cmap (str | list | dict | Colormap, optional): seaborn color palette name,
                                                            matplotlib color map (name or object),
                                                            list of colors (i.e., ['#4EC569','red']),
                                                            or {category: color} dictionary
    palette_shift (int, optional): shift palette_or_cmap colors by n (Default: 0; i.e., 1 starts at the 2nd color & -1 shifts the other direction)
    repeats (int, optional): number of color palette or map repeats (Default: 1)
    errcap (int, optional): error bar cap line width
    vertical (bool, optional): vertical orientation; otherwise horizontal (Default: True)
    figsize (tuple, optional): figure size
    title (str, optional): plot title
    title_size (int, optional): plot title font size
    title_weight (str, optional): plot title bold, italics, etc.
    title_font (str, optional): plot title font
    x_axis (str, optional): x-axis name
    x_axis_size (int, optional): x-axis name font size
    x_axis_weight (str, optional): x-axis name bold, italics, etc.
    x_axis_font (str, optional): x-axis font
    x_axis_pad (int, optional): x-axis label padding
    x_ticks_size (int, optional): x-axis ticks font size
    x_ticks_rot (int, optional): x-axis ticks rotation
    x_ticks_font (str, optional): x-axis ticks font
    y_axis (str, optional): y-axis name
    y_axis_size (int, optional): y-axis name font size
    y_axis_weight (str, optional): y-axis name bold, italics, etc.
    y_axis_font (str, optional): y-axis font
    y_axis_dims (tuple | list[tuple], optional): y-axis dimensions (start, end); a list sets 1 per facety row or 1 per panel (row-major), where (0,0) autoscales
    y_axis_pad (int, optional): y-axis label padding
    y_ticks_size (int, optional): y-axis ticks font size
    y_ticks_rot (int, optional): y-axis ticks rotation
    y_ticks_font (str, optional): y-ticks font
    legend_title (str, optional): legend title
    legend_title_size (str, optional): legend title font size
    legend_title_weight (str, optional): legend title bold, italics, etc.
    legend_size (str, optional): legend font size
    legend_bbox_to_anchor (tuple, optional): coordinates for bbox anchor
    legend_loc (str): legend location
    legend_ncol (tuple, optional): # of columns
    legend_mode (str, optional): legend mode (options: "figure", "first", "none")
    legend_columnspacing (int, optional): spacing between legend columns (Default: 0; only for html plots)
    legend_handletextpad (float, optional): pad between legend handle and text (Default: 0.5; only for html plots)
    legend_labelspacing (float, optional): vertical space between legend entries (Default: 0.5; only for html plots)
    legend_borderpad (float, optional): pad between legend and axes (Default: 0.5; only for html plots)
    legend_handlelength (float, optional): length of legend handle (Default: 1; only for html plots)
    html_size_multiplier (float, optional): legend size multiplier for HTML plots (Default: 1.5)
    dpi (int, optional): figure dpi (Default: 1200 for non-HTML, 150 for HTML)
    transparent (bool, optional): whether to save static images with transparent background (default: True)
    show (bool, optional): show plot (Default: True)
    space_capitalize (bool, optional): use re_un_cap() method when applicable (Default: True)
    PDB_pt (str, optional): Path to PDB file for mol* visualization; only intended for fastq plots (Default: None)
    fig (Figure | SubFigure, optional): draw into this figure instead of making one, which ignores figsize
                                       & leaves the layout, saving & showing to the caller (Default: None; see grid())

    Dependencies: re, os, pandas, numpy, matplotlib.pyplot, & io
    '''
    # Get dataframe from file path if needed
    if type(df) == str:
        df = io.get(pt=df)
    else:
        df = df.copy()

    # Determine if HTML output
    is_html = file is not None and file.endswith('.html')

    # Increase fontsize for html plots
    if is_html:
        title_size = title_size * html_size_multiplier
        x_axis_size = x_axis_size * html_size_multiplier
        y_axis_size = y_axis_size * html_size_multiplier
        x_ticks_size = x_ticks_size * html_size_multiplier
        y_ticks_size = y_ticks_size * html_size_multiplier
        legend_title_size = legend_title_size * html_size_multiplier
        legend_size = legend_size * html_size_multiplier * 0.75

    # Apply cutoff and convert it to <cutoff before faceting
    if cutoff_group in df.columns and cutoff_value > 0:
        df_cut = df[df[y] >= cutoff_value].copy()

        if cutoff_keep: # Keep cutoff group even if below cutoff
            df_other = df[df[y] < cutoff_value].copy()

            for group in list(df_other[cutoff_group].value_counts().keys()):
                df_temp = df_other[df_other[cutoff_group] == group].copy()
                df_temp[y] = df_temp[y].sum()
                df_temp[cols] = f'<{cutoff_value}'
                df_cut = pd.concat([df_cut, df_temp.iloc[:1]], ignore_index=True)
    else: # Otherwise use full dataframe
        df_cut = df.copy()

    # Set global autoscale limits if not provided (lists hold 1 entry per facet row/panel)
    y_axis_dims = _norm_axis_dims(y_axis_dims)
    def _autoscale(df_dims, x_dims, y_dims):
        return autoscale_xy(
            df=df_dims, x=x, y=y, x_axis_dims=None, y_axis_dims=y_dims,
            x_axis_scale='linear', y_axis_scale='linear'
        )
    x_axis_dims, y_axis_dims = _autoscale(df, None, y_axis_dims)

    # Get facet values and number of rows and columns for subplots
    col_vals = _facet_values(df_cut, facetx, order=facetx_order)
    row_vals = _facet_values(df_cut, facety, order=facety_order)

    ncols = len(col_vals)
    nrows = len(row_vals)
    faceting = _is_faceted(facetx, facety)

    # Create subplots
    fig, owns_fig = _resolve_fig(fig, figsize)
    axes = fig.subplots(
        nrows=nrows,
        ncols=ncols,
        sharex=facety is not None if vertical else _axis_dims_share(y_axis_dims, 'y', nrows, ncols, facety is not None), # horizontal bars put y_axis_dims on the x-axis
        sharey=_axis_dims_share(y_axis_dims, 'y', nrows, ncols, facetx is not None) if vertical else facetx is not None
    )
    axes = np.array(axes).reshape(nrows, ncols)

    # global category ordering
    if cols_order != []:
        all_categories = cols_order
    else:
        all_categories = (
            df_cut[cols]
            .dropna()
            .drop_duplicates()
            .tolist()
        )

    # generate colors once
    cmap = repeat_palette_cmap(
        palette_or_cmap,
        shift=palette_shift,
        repeats=max(
            repeats,
            int(np.ceil(len(all_categories)/20))
        )
    )

    colors = [
        cmap(i/(max(len(all_categories)-1,1)))
        for i in range(len(all_categories))
    ]

    category_colors = dict(zip(all_categories, colors))

    # Methods for plotting and formatting
    def _make_pivots(df_sub: pd.DataFrame): # Make pivot table
        # The aggregations are named rather than handed to pandas as np.mean & np.std. pandas
        # currently maps those callables onto its own groupby methods, so the error bar is a
        # sample sd (ddof=1); it warns that a later version will call them directly, where
        # np.std is a population sd (ddof=0) & every bar here would quietly shrink by
        # sqrt((n-1)/n) -- 18% off 3 replicates. Naming them keeps today's arithmetic.
        df_pivot = pd.pivot_table(
            df_sub,
            index=x,
            columns=cols,
            values=y,
            aggfunc='mean'
        )

        df_pivot_err = pd.pivot_table(
            df_sub,
            index=x,
            columns=cols,
            values=y,
            aggfunc='std'
        )

        if cols_order != []:
            df_pivot = df_pivot.reindex(columns=cols_order)
            df_pivot_err = df_pivot_err.reindex(columns=cols_order)

        if x_order != []:
            df_pivot = df_pivot.reindex(index=x_order)
            df_pivot_err = df_pivot_err.reindex(index=x_order)

        return df_pivot, df_pivot_err

    def _format_ticks(ax): # Format ticks
        plt.sca(ax)

        if vertical:
            if x_ticks_rot == 0:
                plt.xticks(rotation=x_ticks_rot, ha='center', va='top',
                           fontfamily=x_ticks_font, fontsize=x_ticks_size)
            elif x_ticks_rot == 90:
                plt.xticks(rotation=x_ticks_rot, ha='right', va='center',
                           fontfamily=x_ticks_font, fontsize=x_ticks_size)
            else:
                plt.xticks(rotation=x_ticks_rot, ha='right',
                           fontfamily=x_ticks_font, fontsize=x_ticks_size)

            plt.yticks(rotation=y_ticks_rot, fontfamily=y_ticks_font, fontsize=y_ticks_size)

        else:
            plt.yticks(rotation=x_ticks_rot, fontfamily=x_ticks_font, fontsize=x_ticks_size)

            if y_ticks_rot == 0:
                plt.xticks(rotation=y_ticks_rot, ha='center', va='top',
                           fontfamily=y_ticks_font, fontsize=y_ticks_size)
            elif y_ticks_rot == 90:
                plt.xticks(rotation=y_ticks_rot, ha='right', va='center',
                           fontfamily=y_ticks_font, fontsize=y_ticks_size)
            else:
                plt.xticks(rotation=y_ticks_rot, ha='right',
                           fontfamily=y_ticks_font, fontsize=y_ticks_size)

    def _set_legend(ax): # Format legend
        if legend_mode == "none":
            leg = ax.get_legend()
            if leg is not None:
                leg.remove()
            return

        _legend_title = legend_title
        if _legend_title == '':
            _legend_title = re_un_cap(cols) if space_capitalize else cols

        legend_title_props = FontProperties(
            weight=legend_title_weight,
            size=legend_title_size
        )

        if is_html: # HTML
            bbox = legend_bbox_to_anchor
            if bbox == (1, 1):
                bbox = (-0.1, -0.15)

            ax.legend(
                title=_legend_title,
                title_fontproperties=legend_title_props,
                fontsize=legend_size,
                bbox_to_anchor=bbox,
                loc=legend_loc,
                ncol=legend_ncol,
                columnspacing=legend_columnspacing,    # space between columns
                handletextpad=legend_handletextpad,    # space between marker and text
                labelspacing=legend_labelspacing,      # vertical space between entries
                borderpad=legend_borderpad,            # padding inside legend box
                handlelength=legend_handlelength       # marker length
            )
        else:
            ax.legend(
                title=_legend_title,
                title_fontproperties=legend_title_props,
                fontsize=legend_size,
                bbox_to_anchor=legend_bbox_to_anchor,
                loc=legend_loc,
                ncol=legend_ncol
            )

    def _draw_panel(df_sub: pd.DataFrame, ax, *, c=None, r=None, i=0, j=0):
        _, y_axis_dims_panel = _facet_panel_dims(
            df, None, y_axis_dims, i=i, j=j, c=c, r=r, nrows=nrows, ncols=ncols,
            facetx=facetx, facety=facety, autoscale=_autoscale
        )
        df_pivot, df_pivot_err = _make_pivots(df_sub)

        panel_colors = [category_colors[col] for col in df_pivot.columns]

        # Plotting method depends on orientation; horizontal bar plots swap x and y axes, so error bars need to be swapped as well
        if vertical: # orientation
            df_pivot.plot(
                kind='bar',
                yerr=df_pivot_err,
                capsize=errcap,
                color=panel_colors,
                stacked=True,
                ax=ax,
                **kwargs
            )
        else: # horizontal orientation swaps x and y axes
            df_pivot.plot(
                kind='barh',
                xerr=df_pivot_err,
                capsize=errcap,
                color=panel_colors,
                stacked=True,
                ax=ax,
                **kwargs
            )

        x_axis_panel, y_axis_panel = _facet_axis_labels(
            x_axis,
            y_axis,
            x_default=x,
            y_default=y,
            facetx=facetx,
            facety=facety,
            c=c,
            r=r,
            j=j,
            i=i,
            ncols=ncols,
            nrows=nrows,
            space_capitalize=space_capitalize
        )

        plt.sca(ax)

        # Make axis labels and dimensions conditional on orientation
        if vertical: # orientation
            plt.xlabel(
                x_axis_panel,
                fontsize=x_axis_size,
                fontweight=x_axis_weight,
                fontfamily=x_axis_font,
                labelpad=x_axis_pad
            )
            plt.ylabel(
                y_axis_panel,
                fontsize=y_axis_size,
                fontweight=y_axis_weight,
                fontfamily=y_axis_font,
                labelpad=y_axis_pad
            )

            if y_axis_dims_panel == (0, 0):
                pass
            else:
                plt.ylim(y_axis_dims_panel[0], y_axis_dims_panel[1])

        else: # horizontal orientation swaps x and y axes
            plt.ylabel(
                x_axis_panel,
                fontsize=x_axis_size,
                fontweight=x_axis_weight,
                fontfamily=x_axis_font,
                labelpad=x_axis_pad
            )
            plt.xlabel(
                y_axis_panel,
                fontsize=y_axis_size,
                fontweight=y_axis_weight,
                fontfamily=y_axis_font,
                labelpad=y_axis_pad
            )

            if y_axis_dims_panel == (0, 0):
                pass
            else:
                plt.xlim(y_axis_dims_panel[0], y_axis_dims_panel[1])

        _format_ticks(ax)
        _set_legend(ax)

    for i, r in enumerate(row_vals):
        for j, c in enumerate(col_vals):
            ax = axes[i, j]
            df_sub = _subset_for_facet(df_cut, facetx=facetx, facety=facety, c=c, r=r)

            if len(df_sub) == 0:
                ax.set_visible(False)
                continue

            _draw_panel(df_sub, ax, c=c, r=r, i=i, j=j)

            panel_title = _subplot_title(
                idx=i * ncols + j,
                c=c,
                r=r,
                facetx=facetx,
                facety=facety,
                subplot_titles=subplot_titles,
                title=title
            )

            if panel_title != '':
                ax.set_title(
                    panel_title,
                    fontsize=title_size,
                    fontweight=title_weight,
                    fontfamily=title_font
                )

            if legend_mode != "figure":
                _handle_panel_legend(ax, legend_mode=legend_mode, i=i, j=j)

            _hide_inner_axis_labels(ax, i=i, j=j, nrows=nrows, ncols=ncols)

    if title == '' and file is not None:
        title = re_un_cap(".".join(file.split(".")[:-1]))

    if title != '' and faceting:
        fig.suptitle(title, fontsize=title_size, fontweight=title_weight, family=title_font)

    # Set legend
    if legend_mode == "figure":
        _legend_title = legend_title
        if _legend_title == '':
            _legend_title = re_un_cap(cols) if space_capitalize else cols

        _make_figure_legend(
            fig,
            axes,
            legend_title=_legend_title,
            legend_title_size=legend_title_size,
            legend_title_weight=legend_title_weight,
            legend_size=legend_size,
            legend_bbox_to_anchor=legend_bbox_to_anchor,
            legend_loc=legend_loc,
            legend_items=(0, 0),
            legend_ncol=legend_ncol
        )

    if owns_fig: # The caller saves, shows & closes a provided figure
        fig.tight_layout()

        _final_save_show(
            fig,
            file=file,
            dpi=dpi,
            transparent=transparent,
            PDB_pt=PDB_pt,
            icon='bar',
            show=show
        )

        plt.close()
    return fig, axes

# Layers of 1 category's own color, told apart by shade & hatch
_LAYER_HATCHES = [None, '///', '...', 'xxx', '\\\\\\', 'ooo', '+++']

def shade_color(color, fraction: float = 1) -> tuple:
    '''
    shade_color(): blend a color toward white

    Parameters:
    color: matplotlib color (name, hex, or rgb tuple)
    fraction (float, optional): how much of the color to keep; 1 is all of it & 0 is white (Default: 1)

    Note: this is how stack_layers() tells its layers apart without a 2nd palette, which would cost
    the category its own color & with it the thread a reader follows between plots.

    Dependencies: matplotlib.colors
    '''
    return tuple(channel * fraction + (1 - fraction) for channel in mcolors.to_rgb(color))

def _layer_spec(layer, i: int = 0, n: int = 1) -> dict:
    '''
    _layer_spec(): fill 1 stack_layers() layer specification out to every setting

    Parameters:
    layer (str | tuple | dict): column name, (column, legend label), or a dictionary of
                                {y, label, hatch, shade}
    i (int, optional): the layer's position in the stack, bottom first (Default: 0)
    n (int, optional): how many layers the stack holds (Default: 1)

    Note: the defaults spread the shades evenly from the full color down to a quarter of it & cycle
    the hatches, so a stack is readable without naming either; 'hatch' of None keeps a layer bare.

    Dependencies: numpy
    '''
    if isinstance(layer, str):
        layer = {'y': layer}
    elif isinstance(layer, (list, tuple)):
        if not 1 <= len(layer) <= 2:
            raise ValueError(f'Invalid layer {layer}! (column,) or (column, legend label)')
        layer = dict(zip(('y', 'label'), layer))
    elif isinstance(layer, dict):
        layer = dict(layer)
    else:
        raise ValueError(f'Invalid layer {layer}! a column name, (column, legend label), or a dictionary')

    unknown = [key for key in layer if key not in ('y', 'label', 'hatch', 'shade')]
    if unknown:
        raise ValueError(f'Invalid layer setting(s) {unknown}! y, label, hatch, shade')
    if layer.get('y') is None:
        raise ValueError(f"A layer needs a 'y' column! {layer}")

    if layer.get('label') is None:
        layer['label'] = layer['y']
    if 'hatch' not in layer: # Given explicitly, None leaves the layer bare
        layer['hatch'] = _LAYER_HATCHES[i % len(_LAYER_HATCHES)]
    if layer.get('shade') is None:
        layer['shade'] = 1.0 if n < 2 else float(np.linspace(1, 0.25, n)[i])
    return layer

def stack_layers(df: pd.DataFrame | str, x: str, layers: list, x_order: list = None, total: str = None,
        points: bool = True, size: float = 22, jitter: float = 0.13, seed: int = 0, missing: str = 'n.d.',
        points_label: str = 'Replicate (total)', width: float = 0.75,
        facetx: str = None, facety: str = None, facetx_order: list = None, facety_order: list = None, subplot_titles: str | list = 'facet_values',
        file: str = None, palette_or_cmap: str | list | dict | mcolors.Colormap = 'colorblind', palette_shift: int = 0, edgecol: str = 'black', lw: int = 1,
        figsize: tuple = (6, 6), title: str = '', title_size: int = 12, title_weight: str = 'bold', title_font: str = 'Arial',
        x_axis: str = '', x_axis_size: int = 12, x_axis_weight: str = 'bold', x_axis_font: str = 'Arial', x_axis_pad: int = None, x_ticks_size: int = 12, x_ticks_rot: int = 0, x_ticks_font: str = 'Arial',
        y_axis: str = '', y_axis_size: int = 12, y_axis_weight: str = 'bold', y_axis_font: str = 'Arial', y_axis_scale: str = 'linear', y_axis_dims: tuple = (0, 0), y_axis_pad: int = None, y_ticks_size: int = 12, y_ticks_rot: int = 0, y_ticks_font: str = 'Arial',
        legend_title: str = '', legend_title_size: int = 12, legend_title_weight: str = 'bold', legend_size: int = 12, legend_bbox_to_anchor: tuple = (1, 1), legend_loc: str = 'upper left', legend_items: tuple = (0, 0), legend_ncol: int = 1, legend_mode: str = 'figure',
        dpi: int = 0, transparent: bool = True, show: bool = True, space_capitalize: bool = True, fig=None, **kwargs):
    '''
    stack_layers(): creates a stacked bar plot whose layers are columns of 1 category's own color

    Parameters:
    df (dataframe | str): pandas dataframe (or file path); 1 row per replicate
    x (str): x-axis column name; 1 bar per value, which is also what the bar is colored by
    layers (list): stacked columns, bottom first, each a column name, a (column, legend label) pair,
                   or a dictionary of {y, label, hatch, shade} (see Note)
    x_order (list, optional): x-axis column values order (Default: None; appearance order)
    total (str, optional): column the replicate points are drawn at (Default: None; the layers' sum
                           per row, which is what the stack adds up to)
    points (bool, optional): draw 1 point per replicate at its total (Default: True)
    size (float, optional): replicate point size (Default: 22)
    jitter (float, optional): replicate point spread either side of the bar, in bar widths (Default: 0.13)
    seed (int, optional): jitter seed, so that the points redraw the same way (Default: 0)
    missing (str, optional): mark an x value with no rows with this text rather than leaving the
                             blank that reads as 0 (Default: 'n.d.'; None leaves it blank)
    points_label (str, optional): legend label for the replicate points (Default: 'Replicate (total)')
    width (float, optional): bar width (Default: 0.75)
    facetx (str, optional): column name for facet columns (Default: None)
    facety (str, optional): column name for facet rows (Default: None)
    facetx_order (list, optional): order of facet columns
    facety_order (list, optional): order of facet rows
    subplot_titles (str | list, optional): 'facet_values', 'facet_labels', custom titles, or none
    file (str, optional): output plot file path
    palette_or_cmap (str | list | dict | Colormap, optional): seaborn palette name, matplotlib color
                                                              map, list of colors, or {x value: color}
    palette_shift (int, optional): shift palette_or_cmap colors by n (Default: 0)
    edgecol (str, optional): bar edge & replicate point color
    lw (int, optional): bar edge line width
    figsize (tuple, optional): figure size
    title (str, optional): plot title
    title_size, title_weight, title_font: plot title font
    x_axis (str, optional): x-axis name
    x_axis_size, x_axis_weight, x_axis_font, x_axis_pad: x-axis name font & padding
    x_ticks_size, x_ticks_rot, x_ticks_font: x-axis tick font & rotation
    y_axis (str, optional): y-axis name (Default: ''; the total column's name)
    y_axis_size, y_axis_weight, y_axis_font, y_axis_scale, y_axis_dims, y_axis_pad: y-axis settings
    y_ticks_size, y_ticks_rot, y_ticks_font: y-axis tick font & rotation
    legend_title, legend_title_size, legend_title_weight, legend_size, legend_bbox_to_anchor,
    legend_loc, legend_items, legend_ncol, legend_mode: legend settings ('figure' or 'none')
    dpi (int, optional): figure dpi (Default: 0, which is save_fig()'s default)
    transparent (bool, optional): save with a transparent background (Default: True)
    show (bool, optional): show plot (Default: True)
    space_capitalize (bool, optional): format names for display (Default: True)
    fig (Figure | SubFigure, optional): draw into this figure instead of making one, which leaves
                                        the layout, saving & showing to the caller (Default: None)
    **kwargs: passed through to ax.bar()

    Returns: (fig, axes)

    Dependencies: numpy, pandas, matplotlib, io, shade_color(), & _layer_spec()

    Note: stack() stacks 1 color per cols value, which answers what a bar is made of. This stacks
    columns measured on the same rows & keeps every layer in the bar's own color, blended toward
    white & hatched, which answers how much of a category's total each measure accounts for while
    the category keeps the color it carries in every other plot. The bars are means over the rows of
    each x value; the points are the replicates themselves, so the spread behind a mean stays visible.
    '''
    # Get dataframe from file path if needed
    df = io.get(pt=df) if isinstance(df, str) else df.copy()
    if x not in df.columns.tolist():
        raise ValueError(f"x '{x}' is not a column! {list(df.columns)}")
    if not layers:
        raise ValueError('stack_layers() needs at least 1 layer!')

    specs = [_layer_spec(layer, i, len(layers)) for i, layer in enumerate(layers)]
    missing_cols = [spec['y'] for spec in specs if spec['y'] not in df.columns.tolist()]
    if missing_cols:
        raise ValueError(f'Layer column(s) {missing_cols} are not columns! {list(df.columns)}')

    if total is None: # The points mark what the layers add up to, so they read against the stack
        total = 'Total'
        while total in df.columns.tolist():
            total += '_'
        df[total] = df[[spec['y'] for spec in specs]].sum(axis=1)
    elif total not in df.columns.tolist():
        raise ValueError(f"total '{total}' is not a column! {list(df.columns)}")

    cats = _facet_values(df, x, order=x_order)
    colors = _category_color_map(df[x], palette_or_cmap=palette_or_cmap, order=x_order, shift=palette_shift)

    col_vals = _facet_values(df, facetx, order=facetx_order)
    row_vals = _facet_values(df, facety, order=facety_order)
    ncols, nrows = len(col_vals), len(row_vals)
    faceting = (facetx is not None) or (facety is not None)

    fig, owns_fig = _resolve_fig(fig, figsize)
    axes = np.array(fig.subplots(nrows=nrows, ncols=ncols, sharey=True)).reshape(nrows, ncols)

    positions = np.arange(len(cats))
    rng = np.random.default_rng(seed)

    for i, r in enumerate(row_vals):
        for j, c in enumerate(col_vals):
            ax = axes[i, j]
            df_sub = _subset_for_facet(df, facetx=facetx, facety=facety, c=c, r=r)
            if len(df_sub) == 0:
                ax.set_visible(False)
                continue
            plt.sca(ax)
            groups = {cat: df_sub[df_sub[x] == cat] for cat in cats}

            bottom = np.zeros(len(cats))
            for spec in specs: # Every layer in its bar's own color, parted by shade & hatch
                values = np.nan_to_num(np.array([groups[cat][spec['y']].mean() if len(groups[cat]) > 0
                                                 else np.nan for cat in cats], dtype=float))
                ax.bar(positions, values, bottom=bottom, width=width, hatch=spec['hatch'],
                       color=[shade_color(colors.get(cat, colors.get(str(cat), 'grey')), spec['shade'])
                              for cat in cats],
                       edgecolor=edgecol, linewidth=lw, zorder=2, **kwargs)
                bottom += values

            for k, cat in enumerate(cats):
                group = groups[cat]
                if len(group) == 0: # Say it was not measured rather than leave a blank that reads as 0
                    if missing:
                        ax.text(k, 0, str(missing), rotation=90, fontsize=max(x_ticks_size - 3, 1),
                                style='italic', color='0.45', family=x_ticks_font, ha='center', va='bottom')
                    continue
                if points:
                    ax.scatter(k + rng.uniform(-jitter, jitter, len(group)), group[total],
                               s=size, color=edgecol, zorder=3, linewidths=0)

            ax.set_xticks(positions)
            ax.set_xticklabels([_fmt_name(str(cat), space_capitalize) for cat in cats])
            ax.set_xlim(-0.5 - width / 2, len(cats) - 0.5 + width / 2)

            x_axis_panel, y_axis_panel = _facet_axis_labels(
                x_axis, y_axis, x_default=x, y_default=total, facetx=facetx, facety=facety,
                c=c, r=r, j=j, i=i, ncols=ncols, nrows=nrows, space_capitalize=space_capitalize
            )
            _apply_formatter_on_ax(
                ax=ax, df_sub=df_sub, graph='bar', x=x, y=total, cols=None, file=file,
                title='' if faceting else title, title_size=title_size, title_weight=title_weight, title_font=title_font,
                x_axis=x_axis_panel, x_axis_size=x_axis_size, x_axis_weight=x_axis_weight, x_axis_font=x_axis_font,
                x_axis_scale='linear', x_axis_dims=(0, 0), x_axis_pad=x_axis_pad,
                x_ticks_size=x_ticks_size, x_ticks_rot=x_ticks_rot, x_ticks_font=x_ticks_font, x_ticks=[],
                y_axis=y_axis_panel, y_axis_size=y_axis_size, y_axis_weight=y_axis_weight, y_axis_font=y_axis_font,
                y_axis_scale=y_axis_scale, y_axis_dims=y_axis_dims, y_axis_pad=y_axis_pad,
                y_ticks_size=y_ticks_size, y_ticks_rot=y_ticks_rot, y_ticks_font=y_ticks_font, y_ticks=[],
                legend_title=legend_title, legend_title_size=legend_title_size, legend_title_weight=legend_title_weight,
                legend_size=legend_size, legend_bbox_to_anchor=legend_bbox_to_anchor, legend_loc=legend_loc,
                legend_items=legend_items, legend_ncol=legend_ncol, legend_columnspacing=0,
                legend_handletextpad=0.5, legend_labelspacing=0.5, legend_borderpad=0.5, legend_handlelength=1,
                dpi=dpi, transparent=transparent, show=False, space_capitalize=space_capitalize,
                PDB_pt=None, icon='cat', cats_order=cats
            )

            panel_title = _subplot_title(idx=i * ncols + j, c=c, r=r, facetx=facetx, facety=facety,
                                         subplot_titles=subplot_titles, title=title)
            if panel_title != '':
                ax.set_title(panel_title, fontsize=title_size, fontweight=title_weight, fontfamily=title_font)
            _hide_inner_axis_labels(ax, i=i, j=j, nrows=nrows, ncols=ncols)

    if title != '' and faceting:
        fig.suptitle(title, fontsize=title_size, fontweight=title_weight, family=title_font)

    if legend_mode == 'figure': # Grey proxies: the layers are told apart by shade & hatch, not color
        # A label the layer was given is used as typed; one that is just the column is formatted
        handles = [Patch(facecolor=shade_color('0.6', spec['shade']), edgecolor=edgecol, hatch=spec['hatch'],
                         label=_fmt_name(str(spec['label']), space_capitalize)
                         if spec['label'] == spec['y'] else str(spec['label']))
                   for spec in specs]
        if points and points_label:
            handles.append(Line2D([], [], marker='o', color=edgecol, linestyle='none',
                                  markersize=math.sqrt(size), label=points_label))
        visible = [ax for ax in np.ravel(axes) if ax.get_visible()]
        if len(visible) > 0 and len(handles) > 0:
            visible[-1].legend(handles=handles)
            _make_figure_legend(fig, axes, legend_title=legend_title, legend_title_size=legend_title_size,
                                legend_title_weight=legend_title_weight, legend_size=legend_size,
                                legend_bbox_to_anchor=legend_bbox_to_anchor, legend_loc=legend_loc,
                                legend_items=legend_items, legend_ncol=legend_ncol)

    if owns_fig: # The caller saves, shows & closes a provided figure
        fig.tight_layout()
        _final_save_show(fig, file=file, dpi=dpi, transparent=transparent, PDB_pt=None, icon='cat', show=show)

    return fig, axes

def vol(df: pd.DataFrame | str, x: str, y: str, stys: str = None, size: str = None, size_dims: tuple = None, label: str = None, stys_order: list = [], mark_order: list = [],
        x_threshold: float = 0, y_threshold: float = 0, bidirectional_x_threshold: bool = True, bidirectional_y_threshold: bool = False, 
        facetx: str = None, facety: str = None, facetx_order: list = None, facety_order: list = None, subplot_titles: str | list = 'facet_values',
        file: str = None, color: str = 'lightgray', alpha: float = 0.5, edgecol: str = 'black', vertical: bool = True,
        figsize: tuple=(6,6), title: str = '', title_size: int = 12, title_weight: str = 'bold', title_font: str = 'Arial',
        x_axis: str = '', x_axis_size: int = 12, x_axis_weight: str = 'bold', x_axis_font: str = 'Arial', x_axis_dims: tuple | list[tuple] = (0, 0), x_axis_pad: int = None, x_ticks_size: int = 12, x_ticks_rot: int = 0, x_ticks_font: str = 'Arial', x_ticks: list = [],
        y_axis: str = '', y_axis_size: int = 12, y_axis_weight: str = 'bold', y_axis_font: str = 'Arial', y_axis_dims: tuple | list[tuple] = (0, 0), y_axis_pad: int = None, y_ticks_size: int = 12, y_ticks_rot: int = 0, y_ticks_font: str = 'Arial', y_ticks: list = [],
        legend_title: str = '', legend_title_size: int = 12, legend_title_weight: str = 'bold', legend_size: int = 12, legend_bbox_to_anchor: tuple = (1, 1), legend_loc: str = 'upper left', legend_ncol: int = 1, legend_mode: str = "figure",
        legend_columnspacing: int=-4, legend_handletextpad: float=0.5, legend_labelspacing: float=0.5, legend_borderpad: float=0.5, legend_handlelength: float=0.5, html_size_multiplier: float=1.5,
        display_legend: bool = True, display_labels: str | list | bool = None, display_lines: bool = False, display_axis: bool = True, return_df: bool = True, dpi: int = 0, transparent: bool = True, show: bool = True, space_capitalize: bool = True,
        PDB_pt: str = None,
        fig=None, **kwargs) -> pd.DataFrame:
    ''' 
    vol(): creates volcano plot
    
    Parameters:
    df (dataframe | str): pandas dataframe (or file path) from st.compare()
    x (str): x-axis column name (i.e., log2(FC))
    y (str): y-axis column name (i.e., -log10(pval), tstat, etc.)
    stys (str, optional): style column name
    size (str | bool, optional): size column name (Default: None)
    size_dims (tuple, optional): (minimum,maximum) values in size column (Default: None)
    label (str, optional): label column name
    stys_order (list, optional): style column values order
    mark_order (list, optional): markers order for style column values order
    x_threshold (float, optional): x-axis threshold (Default: 0)
    y_threshold (float, optional): y-axis threshold (Default: 0)
    bidirectional_x_threshold (float, optional): both positive and negative x-axis thresholds (Default: True)
    bidirectional_y_threshold (float, optional): both positive and negative y-axis thresholds (Default: False)
    facetx (str, optional): column name for facet columns (creates one subplot per category in this column, arranged in separate columns)
    facety (str, optional): column name for facet rows (creates one subplot per category in this column, arranged in separate rows)
    facetx_order (list, optional): order of facet columns
    facety_order (list, optional): order of facet rows
    subplot_titles (str | list, optional): Subplot titles can be set to facet values (Default: 'facet_values'), facet labels with values ('facet_labels'), custom titles (must provide same number of titles as subplots), or none
    file (str, optional): output plot file path
    color (str, optional): matplotlib color for nonsignificant values
    alpha (float, optional): transparency for nonsignificant values (Default: 0.5)
    edgecol (str, optional): point edge color
    vertical (bool, optional): vertical orientation; otherwise horizontal (Default: True)
    figsize (tuple, optional): figure size
    title (str, optional): plot title
    title_size (int, optional): plot title font size
    title_weight (str, optional): plot title bold, italics, etc.
    title_font (str, optional): plot title font
    x_axis (str, optional): x-axis name
    x_axis_size (int, optional): x-axis name font size
    x_axis_weight (str, optional): x-axis name bold, italics, etc.
    x_axis_font (str, optional): x-axis font
    x_axis_dims (tuple | list[tuple], optional): x-axis dimensions (start, end); a list sets 1 per facetx column or 1 per panel (row-major), where (0,0) autoscales
    x_axis_pad (int, optional): x-axis label padding
    x_ticks_size (int, optional): x-axis ticks font size
    x_ticks_rot (int, optional): x-axis ticks rotation
    x_ticks_font (str, optional): x-axis ticks font
    x_ticks (list, optional): x-axis tick values
    y_axis (str, optional): y-axis name
    y_axis_size (int, optional): y-axis name font size
    y_axis_weight (str, optional): y-axis name bold, italics, etc.
    y_axis_font (str, optional): y-axis font
    y_axis_dims (tuple | list[tuple], optional): y-axis dimensions (start, end); a list sets 1 per facety row or 1 per panel (row-major), where (0,0) autoscales
    y_axis_pad (int, optional): y-axis label padding
    y_ticks_size (int, optional): y-axis ticks font size
    y_ticks_rot (int, optional): y-axis ticks rotation
    y_ticks_font (str, optional): y-axis ticks font
    y_ticks (list, optional): y-axis tick values
    legend_title (str, optional): legend title
    legend_title_size (str, optional): legend title font size
    legend_title_weight (str, optional): legend title bold, italics, etc
    legend_size (str, optional): legend font size
    legend_bbox_to_anchor (tuple, optional): coordinates for bbox anchor
    legend_loc (str): legend location
    legend_ncol (tuple, optional): # of columns
    legend_mode (str, optional): legend mode (options: "figure", "first", "none")
    legend_columnspacing (int, optional): space between columns (Default: -4; only for html plots)
    legend_handletextpad (float, optional): space between marker and text (Default: 0.5; only for html plots)
    legend_labelspacing (float, optional): vertical space between entries (Default: 0.5; only for html plots)
    legend_borderpad (float, optional): padding inside legend box (Default: 0.5; only for html plots)
    legend_handlelength (float, optional): marker length (Default: 0.5; only for html plots)
    html_size_multiplier (float, optional): legend size multiplier for HTML plots (Default: 1.5)
    display_legend (bool, optional): display legend on plot (Default: True)
    display_labels (str | list | bool, optional): display labels for values if label column specified (Options: 'all', [], f'{x} & {y}', f'{x}', f'{y}', 'neither', True or False)
    display_lines (bool, optional): display lines for threshold (Default: False)
    display_axis (bool, optional): display x- and y-axis lines (Default: True)
    return_df (bool, optional): return dataframe (Default: True)
    dpi (int, optional): figure dpi (Default: 1200 for non-HTML, 150 for HTML)
    transparent (bool, optional): whether to save static images with transparent background (default: True)
    show (bool, optional): show plot (Default: True)
    space_capitalize (bool, optional): use re_un_cap() method when applicable (Default: True)
    PDB_pt (str, optional): Path to PDB file for mol* visualization; only intended for fastq plots (Default: None)
    fig (Figure | SubFigure, optional): draw into this figure instead of making one, which ignores figsize
                                       & leaves the layout, saving & showing to the caller (Default: None; see grid())

    Dependencies: os, matplotlib, seaborn, & pandas
    '''
    # Get dataframe from file path if needed
    if type(df) == str:
        df = io.get(pt=df)
    else:
        df = df.copy()

    # Determine if we are saving to HTML (for interactive behavior)
    is_html = file is not None and file.endswith('.html')

    # Increase fontsize for html plots
    if is_html:
        title_size = title_size * html_size_multiplier
        x_axis_size = x_axis_size * html_size_multiplier
        y_axis_size = y_axis_size * html_size_multiplier
        x_ticks_size = x_ticks_size * html_size_multiplier
        y_ticks_size = y_ticks_size * html_size_multiplier
        legend_title_size = legend_title_size * html_size_multiplier
        legend_size = legend_size * html_size_multiplier * 0.75

    # Set global autoscale limits if not provided (lists hold 1 entry per facet column/row/panel)
    x_axis_dims, y_axis_dims = _norm_axis_dims(x_axis_dims), _norm_axis_dims(y_axis_dims)
    x_axis_dims, y_axis_dims = autoscale_xy(
        df=df, x=x, y=y, x_axis_dims=x_axis_dims, y_axis_dims=y_axis_dims,
        x_axis_scale='linear', y_axis_scale='linear'
    )

    # ----------------------------
    # Threshold classification
    # ----------------------------
    threshold = []

    if isinstance(display_labels, list) and label is not None: # Threshold based on labels specified
        for l in df[label].values:
            if l in display_labels:
                threshold.append(f'{x} & {y}')
            else:
                threshold.append('neither')

    else: # Threshold based on x and y values
        for x_val, y_val in zip(df[x], df[y]):
            if bidirectional_x_threshold and bidirectional_y_threshold: # Both positive and negative values greater than thresholds
                if (np.abs(x_val) >= x_threshold) and (np.abs(y_val) >= y_threshold):
                    threshold.append(f'{x} & {y}')
                elif (np.abs(x_val) < x_threshold) and (np.abs(y_val) >= y_threshold):
                    threshold.append(f'{y}')
                elif (np.abs(x_val) >= x_threshold) and (np.abs(y_val) < y_threshold):
                    threshold.append(f'{x}')
                else:
                    threshold.append('neither')

            elif bidirectional_x_threshold and not bidirectional_y_threshold: # Only x-axis has both positive and negative values greater than threshold
                if (np.abs(x_val) >= x_threshold) and (y_val >= y_threshold):
                    threshold.append(f'{x} & {y}')
                elif (np.abs(x_val) < x_threshold) and (y_val >= y_threshold):
                    threshold.append(f'{y}')
                elif (np.abs(x_val) >= x_threshold) and (y_val < y_threshold):
                    threshold.append(f'{x}')
                else:
                    threshold.append('neither')

            elif not bidirectional_x_threshold and bidirectional_y_threshold: # Only y-axis has both positive and negative values greater than threshold
                if (x_val >= x_threshold) and (np.abs(y_val) >= y_threshold):
                    threshold.append(f'{x} & {y}')
                elif (x_val < x_threshold) and (np.abs(y_val) >= y_threshold):
                    threshold.append(f'{y}')
                elif (x_val >= x_threshold) and (np.abs(y_val) < y_threshold):
                    threshold.append(f'{x}')
                else:
                    threshold.append('neither')

            else: # Neither x- nor y-axis has both positive and negative values greater than threshold
                if (x_val >= x_threshold) and (y_val > y_threshold):
                    threshold.append(f'{x} & {y}')
                elif (x_val < x_threshold) and (y_val >= y_threshold):
                    threshold.append(f'{y}')
                elif (x_val >= x_threshold) and (y_val < y_threshold):
                    threshold.append(f'{x}')
                else:
                    threshold.append('neither')

    df['Threshold'] = threshold

    # ----------------------------
    # Size handling, global norm
    # ----------------------------
    sizes = (1, 100)
    size_norm = None
    _vmin, _vmax = None, None

    if size in [False, 'False', 'false', None]:
        size = None
    else:
        if size is not None and size in df.columns:
            # Filter by size dimensions
            if size_dims is not None:
                df = df[(df[size] >= size_dims[0]) & (df[size] <= size_dims[1])].copy()

            if display_legend:
                if size_dims is None:
                    _vmin = df[size].min()
                    _vmax = df[size].max()
                else:
                    _vmin, _vmax = size_dims

                # Guard against degenerate case where all values are equal
                if _vmin == _vmax:
                    _vmax = _vmin + 1e-12

                size_norm = mcolors.Normalize(vmin=_vmin, vmax=_vmax)

    # ----------------------------
    # Global dims
    # ----------------------------
    if x_axis_dims == (0, 0):
        x_axis_dims = (min(df[x]), max(df[x]))
    if y_axis_dims == (0, 0):
        y_axis_dims = (0, max(df[y]))

    def _autoscale(df_dims, x_dims, y_dims): # Panel dims for list entries of (0,0)
        x_dims, y_dims = autoscale_xy(
            df=df_dims, x=x, y=y, x_axis_dims=x_dims, y_axis_dims=y_dims,
            x_axis_scale='linear', y_axis_scale='linear'
        )
        if x_dims == (0, 0):
            x_dims = (min(df_dims[x]), max(df_dims[x]))
        if y_dims == (0, 0):
            y_dims = (0, max(df_dims[y]))
        return x_dims, y_dims
    x_axis_dims_all, y_axis_dims_all = x_axis_dims, y_axis_dims

    # ----------------------------
    # Facet layout
    # ----------------------------
    col_vals = _facet_values(df, facetx, order=facetx_order)
    row_vals = _facet_values(df, facety, order=facety_order)
    ncols = len(col_vals)
    nrows = len(row_vals)
    faceting = _is_faceted(facetx, facety)

    fig, owns_fig = _resolve_fig(fig, figsize)
    axes = fig.subplots(
        nrows=nrows,
        ncols=ncols,
        sharex=_axis_dims_share(x_axis_dims if vertical else y_axis_dims, 'x' if vertical else 'y', nrows, ncols, facety is not None), # horizontal swaps the axes
        sharey=_axis_dims_share(y_axis_dims if vertical else x_axis_dims, 'y' if vertical else 'x', nrows, ncols, facetx is not None)
    )
    axes = np.array(axes).reshape(nrows, ncols)

    # ----------------------------
    # Legend helper
    # ----------------------------
    def _add_vol_legend(ax):
        if not display_legend:
            return
        if size_norm is None or size is None:
            return

        legend_title_props = FontProperties(
            weight=legend_title_weight,
            size=legend_title_size
        )

        if stys is not None and mark_order is not None and stys_order is not None and len(mark_order) > 0 and len(stys_order) > 0:
            legend_vals = np.linspace(_vmin, _vmax, len(mark_order))

            for lv, mark, sty in zip(legend_vals, mark_order, stys_order):
                ax.scatter(
                    [], [],
                    s=np.interp(lv, [_vmin, _vmax], sizes),
                    color=color,
                    label=f'{lv:.2g}; {sty}',
                    marker=mark
                )

            _legend_title = legend_title if legend_title != '' else f'{size}; {stys}'

        else:
            legend_vals = np.linspace(_vmin, _vmax, 5)

            for lv in legend_vals:
                ax.scatter(
                    [], [],
                    s=np.interp(lv, [_vmin, _vmax], sizes),
                    color=color,
                    label=f'{lv:.2g}'
                )

            _legend_title = legend_title if legend_title != '' else size

        if is_html:
            bbox = legend_bbox_to_anchor
            if bbox == (1, 1):
                bbox = (-0.1, -0.15)

            ax.legend(
                title=_legend_title,
                title_fontproperties=legend_title_props,
                fontsize=legend_size,
                bbox_to_anchor=bbox,
                loc=legend_loc,
                ncol=legend_ncol,
                columnspacing=legend_columnspacing,    # space between columns
                handletextpad=legend_handletextpad,    # space between marker and text
                labelspacing=legend_labelspacing,      # vertical space between entries
                borderpad=legend_borderpad,            # padding inside legend box
                handlelength=legend_handlelength       # marker length
            )
        else:
            ax.legend(
                title=_legend_title,
                title_fontproperties=legend_title_props,
                fontsize=legend_size,
                bbox_to_anchor=legend_bbox_to_anchor,
                loc=legend_loc,
                ncol=legend_ncol
            )

    # ----------------------------
    # Tick helper
    # ----------------------------
    def _format_ticks(ax):
        plt.sca(ax)

        if vertical: # orientation
            if x_ticks == []:
                if x_ticks_rot == 0:
                    plt.xticks(rotation=x_ticks_rot, ha='center', va='top', fontfamily=x_ticks_font, fontsize=x_ticks_size)
                elif x_ticks_rot == 90:
                    plt.xticks(rotation=x_ticks_rot, ha='right', va='center', fontfamily=x_ticks_font, fontsize=x_ticks_size)
                else:
                    plt.xticks(rotation=x_ticks_rot, ha='right', fontfamily=x_ticks_font, fontsize=x_ticks_size)
            else:
                if x_ticks_rot == 0:
                    plt.xticks(ticks=x_ticks, labels=x_ticks, rotation=x_ticks_rot, ha='center', va='top', fontfamily=x_ticks_font, fontsize=x_ticks_size)
                elif x_ticks_rot == 90:
                    plt.xticks(ticks=x_ticks, labels=x_ticks, rotation=x_ticks_rot, ha='right', va='center', fontfamily=x_ticks_font, fontsize=x_ticks_size)
                else:
                    plt.xticks(ticks=x_ticks, labels=x_ticks, rotation=x_ticks_rot, ha='right', fontfamily=x_ticks_font, fontsize=x_ticks_size)

            if y_ticks == []:
                plt.yticks(rotation=y_ticks_rot, fontfamily=y_ticks_font, fontsize=y_ticks_size)
            else:
                plt.yticks(ticks=y_ticks, labels=y_ticks, rotation=y_ticks_rot, fontfamily=y_ticks_font, fontsize=y_ticks_size)

        else: # horizontal orientation swaps x and y axes, so x_ticks formatting applies to y-axis and vice versa
            if y_ticks == []:
                if y_ticks_rot == 0:
                    plt.xticks(rotation=y_ticks_rot, ha='center', va='top', fontfamily=y_ticks_font, fontsize=y_ticks_size)
                elif y_ticks_rot == 90:
                    plt.xticks(rotation=y_ticks_rot, ha='right', va='center', fontfamily=y_ticks_font, fontsize=y_ticks_size)
                else:
                    plt.xticks(rotation=y_ticks_rot, ha='right', fontfamily=y_ticks_font, fontsize=y_ticks_size)
            else:
                if y_ticks_rot == 0:
                    plt.xticks(ticks=y_ticks, labels=y_ticks, rotation=y_ticks_rot, ha='center', va='top', fontfamily=y_ticks_font, fontsize=y_ticks_size)
                elif y_ticks_rot == 90:
                    plt.xticks(ticks=y_ticks, labels=y_ticks, rotation=y_ticks_rot, ha='right', va='center', fontfamily=y_ticks_font, fontsize=y_ticks_size)
                else:
                    plt.xticks(ticks=y_ticks, labels=y_ticks, rotation=y_ticks_rot, ha='right', fontfamily=y_ticks_font, fontsize=y_ticks_size)

            if x_ticks == []:
                plt.yticks(rotation=x_ticks_rot, fontfamily=x_ticks_font, fontsize=x_ticks_size)
            else:
                plt.yticks(ticks=x_ticks, labels=x_ticks, rotation=x_ticks_rot, fontfamily=x_ticks_font, fontsize=x_ticks_size)

    # ----------------------------
    # Label helper
    # ----------------------------
    def _label_subset(df_sub):
        if label is None or display_labels in [None, 'False', 'false', False]:
            return None

        if display_labels in [f'{x} & {y}', f'{x}', f'{y}', 'neither']:
            return df_sub[df_sub['Threshold'] == display_labels]
        elif display_labels == 'all' or display_labels is True:
            return df_sub
        elif isinstance(display_labels, list):
            return df_sub[df_sub[label].isin(display_labels)]
        else:
            print(f'Warning: defaulting to "{x} & {y}" thresholds for label display.')
            return df_sub[df_sub['Threshold'] == f'{x} & {y}']

    # ----------------------------
    # Draw one panel
    # ----------------------------
    def _draw_panel(df_sub: pd.DataFrame, ax, *, c=None, r=None, i=0, j=0):
        plt.sca(ax)
        x_axis_dims, y_axis_dims = _facet_panel_dims(
            df, x_axis_dims_all, y_axis_dims_all, i=i, j=j, c=c, r=r, nrows=nrows, ncols=ncols,
            facetx=facetx, facety=facety, autoscale=_autoscale
        )

        if vertical: # orientation
            if display_lines:
                ax.vlines(x=x_threshold, ymin=y_axis_dims[0], ymax=y_axis_dims[1],
                          colors='k', linestyles='dashed', linewidth=1)
                if bidirectional_x_threshold and x_threshold > 0:
                    ax.vlines(x=-x_threshold, ymin=y_axis_dims[0], ymax=y_axis_dims[1],
                              colors='k', linestyles='dashed', linewidth=1)

                ax.hlines(y=y_threshold, xmin=x_axis_dims[0], xmax=x_axis_dims[1],
                          colors='k', linestyles='dashed', linewidth=1)
                if bidirectional_y_threshold and y_threshold > 0:
                    ax.hlines(y=-y_threshold, xmin=x_axis_dims[0], xmax=x_axis_dims[1],
                              colors='k', linestyles='dashed', linewidth=1)

            _size = size if display_legend else None

            sns.scatterplot(
                data=df_sub[df_sub['Threshold'] != f'{x} & {y}'],
                x=x, y=y,
                color=color, alpha=alpha, edgecolor=edgecol,
                style=stys, style_order=stys_order if stys_order else None,
                markers=mark_order if mark_order else None,
                size=_size, sizes=sizes, size_norm=size_norm,
                legend=False,
                ax=ax,
                **kwargs
            )

            sns.scatterplot(
                data=df_sub[(df_sub['Threshold'] == f'{x} & {y}') & (df_sub[x] < 0)],
                x=x, y=y,
                hue=x, edgecolor=edgecol, palette='Blues_r',
                style=stys, style_order=stys_order if stys_order else None,
                markers=mark_order if mark_order else None,
                size=_size, sizes=sizes, size_norm=size_norm,
                legend=False,
                ax=ax,
                **kwargs
            )

            sns.scatterplot(
                data=df_sub[(df_sub['Threshold'] == f'{x} & {y}') & (df_sub[x] > 0)],
                x=x, y=y,
                hue=x, edgecolor=edgecol, palette='Reds',
                style=stys, style_order=stys_order if stys_order else None,
                markers=mark_order if mark_order else None,
                size=_size, sizes=sizes, size_norm=size_norm,
                legend=False,
                ax=ax,
                **kwargs
            )

            if display_axis:
                ax.plot([x_axis_dims[0], x_axis_dims[1]], [0, 0], color='black', linestyle='-', linewidth=1)
                ax.plot([0, 0], [y_axis_dims[0], y_axis_dims[1]], color='black', linestyle='-', linewidth=1)

            x_axis_panel, y_axis_panel = _facet_axis_labels(
                x_axis, y_axis,
                x_default=x,
                y_default=y,
                facetx=facetx,
                facety=facety,
                c=c,
                r=r,
                j=j,
                i=i,
                ncols=ncols,
                nrows=nrows,
                space_capitalize=space_capitalize
            )

            ax.set_xlabel(
                x_axis_panel,
                fontsize=x_axis_size,
                fontweight=x_axis_weight,
                fontfamily=x_axis_font,
                labelpad=x_axis_pad
            )
            ax.set_ylabel(
                y_axis_panel,
                fontsize=y_axis_size,
                fontweight=y_axis_weight,
                fontfamily=y_axis_font,
                labelpad=y_axis_pad
            )

            ax.set_xlim(x_axis_dims[0], x_axis_dims[1])
            ax.set_ylim(y_axis_dims[0], y_axis_dims[1])

        else: # horizontal orientation swaps visual axes, so x and y are switched in the code, but axis labels and dimensions are still applied according to their original x/y designation
            if display_lines:
                ax.hlines(y=x_threshold, xmin=y_axis_dims[0], xmax=y_axis_dims[1],
                          colors='k', linestyles='dashed', linewidth=1)
                if bidirectional_x_threshold and x_threshold > 0:
                    ax.hlines(y=-x_threshold, xmin=y_axis_dims[0], xmax=y_axis_dims[1],
                              colors='k', linestyles='dashed', linewidth=1)

                ax.vlines(x=y_threshold, ymin=x_axis_dims[0], ymax=x_axis_dims[1],
                          colors='k', linestyles='dashed', linewidth=1)
                if bidirectional_y_threshold and y_threshold > 0:
                    ax.vlines(x=-y_threshold, ymin=x_axis_dims[0], ymax=x_axis_dims[1],
                              colors='k', linestyles='dashed', linewidth=1)

            _size = size if display_legend else None

            sns.scatterplot(
                data=df_sub[df_sub['Threshold'] != f'{x} & {y}'],
                y=x, x=y,
                color=color, alpha=alpha, edgecolor=edgecol,
                style=stys, style_order=stys_order if stys_order else None,
                markers=mark_order if mark_order else None,
                size=_size, sizes=sizes, size_norm=size_norm,
                legend=False,
                ax=ax,
                **kwargs
            )

            sns.scatterplot(
                data=df_sub[(df_sub['Threshold'] == f'{x} & {y}') & (df_sub[x] < 0)],
                y=x, x=y,
                hue=x, edgecolor=edgecol, palette='Blues_r',
                style=stys, style_order=stys_order if stys_order else None,
                markers=mark_order if mark_order else None,
                size=_size, sizes=sizes, size_norm=size_norm,
                legend=False,
                ax=ax,
                **kwargs
            )

            sns.scatterplot(
                data=df_sub[(df_sub['Threshold'] == f'{x} & {y}') & (df_sub[x] > 0)],
                y=x, x=y,
                hue=x, edgecolor=edgecol, palette='Reds',
                style=stys, style_order=stys_order if stys_order else None,
                markers=mark_order if mark_order else None,
                size=_size, sizes=sizes, size_norm=size_norm,
                legend=False,
                ax=ax,
                **kwargs
            )

            if display_axis:
                ax.plot([y_axis_dims[0], y_axis_dims[1]], [0, 0], color='black', linestyle='-', linewidth=1)
                ax.plot([0, 0], [x_axis_dims[0], x_axis_dims[1]], color='black', linestyle='-', linewidth=1)

            x_axis_panel, y_axis_panel = _facet_axis_labels(
                x_axis, y_axis,
                x_default=x,
                y_default=y,
                facetx=facetx,
                facety=facety,
                c=c,
                r=r,
                j=j,
                i=i,
                ncols=ncols,
                nrows=nrows,
                space_capitalize=space_capitalize
            )

            # horizontal orientation swaps visual axes
            ax.set_xlabel(
                y_axis_panel,
                fontsize=y_axis_size,
                fontweight=y_axis_weight,
                fontfamily=y_axis_font,
                labelpad=y_axis_pad
            )
            ax.set_ylabel(
                x_axis_panel,
                fontsize=x_axis_size,
                fontweight=x_axis_weight,
                fontfamily=x_axis_font,
                labelpad=x_axis_pad
            )

            ax.set_xlim(y_axis_dims[0], y_axis_dims[1])
            ax.set_ylim(x_axis_dims[0], x_axis_dims[1])

        _format_ticks(ax)
        _add_vol_legend(ax)

        df_signif = _label_subset(df_sub)
        if df_signif is not None and len(df_signif) > 0:
            if is_html:
                if vertical:
                    pts = ax.scatter(x=df_signif[x], y=df_signif[y], s=20, alpha=0, zorder=10) # zorder above lines so they don't block hover
                else:
                    pts = ax.scatter(x=df_signif[y], y=df_signif[x], s=20, alpha=0, zorder=10)

                labels_list = df_signif[label].fillna("").astype(str).tolist()
                tooltip = SafeHTMLTooltip(pts, labels_list)
                clicker = ClickTooltip(pts, labels_list)
                mpld3.plugins.connect(fig, tooltip, clicker)
            else:
                for ii, lab in enumerate(df_signif[label]):
                    if vertical:
                        ax.text(
                            x=df_signif.iloc[ii][x],
                            y=df_signif.iloc[ii][y],
                            s=lab
                        )
                    else:
                        ax.text(
                            x=df_signif.iloc[ii][y],
                            y=df_signif.iloc[ii][x],
                            s=lab
                        )

    # ----------------------------
    # Draw facets
    # ----------------------------
    for i, r in enumerate(row_vals):
        for j, c in enumerate(col_vals):
            ax = axes[i, j]
            df_sub = _subset_for_facet(df, facetx=facetx, facety=facety, c=c, r=r)

            if len(df_sub) == 0:
                ax.set_visible(False)
                continue

            _draw_panel(df_sub, ax, c=c, r=r, i=i, j=j)

            panel_title = _subplot_title(
                idx=i * ncols + j,
                c=c,
                r=r,
                facetx=facetx,
                facety=facety,
                subplot_titles=subplot_titles,
                title=title
            )

            if panel_title != '':
                ax.set_title(
                    panel_title,
                    fontsize=title_size,
                    fontweight=title_weight,
                    fontfamily=title_font
                )

            if legend_mode != "figure":
                _handle_panel_legend(ax, legend_mode=legend_mode, i=i, j=j)

            _hide_inner_axis_labels(ax, i=i, j=j, nrows=nrows, ncols=ncols)

    # ----------------------------
    # Title
    # ----------------------------
    if title == '' and file is not None:
        title = re_un_cap(".".join(file.split(".")[:-1])) if space_capitalize else ".".join(file.split(".")[:-1])

    if title != '' and faceting:
        fig.suptitle(title, fontsize=title_size, fontweight=title_weight, family=title_font)

    # ----------------------------
    # Figure legend
    # ----------------------------
    if display_legend and legend_mode == "figure":
        if legend_title != '':
            _legend_title = legend_title
        elif size is not None and stys is not None:
            _legend_title = f'{size}; {stys}'
        elif size is not None:
            _legend_title = size
        elif stys is not None:
            _legend_title = stys
        else:
            _legend_title = ''

        _make_figure_legend(
            fig,
            axes,
            legend_title=_legend_title,
            legend_title_size=legend_title_size,
            legend_title_weight=legend_title_weight,
            legend_size=legend_size,
            legend_bbox_to_anchor=legend_bbox_to_anchor,
            legend_loc=legend_loc,
            legend_items=(0, 0),
            legend_ncol=legend_ncol
        )

    if owns_fig: # The caller saves, shows & closes a provided figure
        fig.tight_layout()

        _final_save_show(
            fig,
            file=file,
            dpi=dpi,
            transparent=transparent,
            PDB_pt=PDB_pt,
            icon='volcano',
            show=show
        )

        plt.close()

    if return_df:
        return df
    return fig, axes

def caterpillar(df: pd.DataFrame | str, y: str, yerr: str = None, lower: str = None, upper: str = None, label: str = None, cols: str = None,
                sort: bool = True, ascending: bool = True, reference: float = None, reference_color: str = 'black', reference_style: str = '--', reference_width: float = 1,
                palette_or_cmap='Set2', palette_shift: int = 0, color: str = 'tab:blue', marker: str = 'o', marker_size: float = 3, alpha: float = 0.9,
                err_color: str = 'gray', err_width: float = 0.8, err_alpha: float = 0.4, err_capsize: float = 0,
                file: str = None, figsize: tuple = (8, 5), title: str = '', title_size: int = 12, title_weight: str = 'bold', title_font: str = 'Arial',
                x_axis: str = '', x_axis_size: int = 12, x_axis_weight: str = 'bold', x_axis_font: str = 'Arial', x_axis_dims: tuple = (0, 0), x_axis_pad: int = None, x_ticks_size: int = 12, x_ticks_rot: int = 0, x_ticks_font: str = 'Arial', x_ticks: list = [],
                y_axis: str = '', y_axis_size: int = 12, y_axis_weight: str = 'bold', y_axis_font: str = 'Arial', y_axis_dims: tuple = (0, 0), y_axis_pad: int = None, y_ticks_size: int = 12, y_ticks_rot: int = 0, y_ticks_font: str = 'Arial', y_ticks: list = [],
                legend_title: str = '', legend_title_size: int = 12, legend_title_weight: str = 'bold', legend_size: int = 12, legend_bbox_to_anchor: tuple = (1, 1), legend_loc: str = 'upper left', legend_ncol: int = 1,
                legend_columnspacing: int = -4, legend_handletextpad: float = 0.5, legend_labelspacing: float = 0.5, legend_borderpad: float = 0.5, legend_handlelength: float = 0.5,
                display_labels: bool = None, return_df: bool = True, dpi: int = 0, transparent: bool = True, show: bool = True, space_capitalize: bool = True,
                PDB_pt: str = None, fig=None) -> pd.DataFrame:
    '''
    caterpillar(): creates caterpillar plot (estimates ranked along x with error bars)

    Parameters:
    df (dataframe | str): pandas dataframe (or file path) from st.shrink_estimates()
    y (str): estimate column name (i.e., mean or shrunk)
    yerr (str, optional): symmetric error column name (i.e., se or shrunk_se); scaled by 1 SE
    lower (str, optional): lower bound column name (i.e., ci_lower); overrides yerr
    upper (str, optional): upper bound column name (i.e., ci_upper); overrides yerr
    label (str, optional): entity column name used for x-axis tick labels
    cols (str, optional): color column name (i.e., n)
    sort (bool, optional): rank entities by the estimate (Default: True)
    ascending (bool, optional): rank from smallest to largest (Default: True)
    reference (float, optional): draws a horizontal reference line (i.e., the grand mean)
    reference_color (str, optional): matplotlib color for the reference line
    reference_style (str, optional): matplotlib line style for the reference line
    reference_width (float, optional): line width for the reference line
    palette_or_cmap (str | list | dict | Colormap, optional): colors for the color column
    palette_shift (int, optional): shift palette_or_cmap colors by n (Default: 0; i.e., 1 starts at the 2nd color & -1 shifts the other direction)
    color (str, optional): matplotlib color for points when cols is not provided
    marker (str, optional): matplotlib marker style
    marker_size (float, optional): marker size
    alpha (float, optional): marker transparency
    err_color (str, optional): matplotlib color for the error bars
    err_width (float, optional): error bar line width
    err_alpha (float, optional): error bar transparency
    err_capsize (float, optional): error bar cap size
    file (str, optional): output plot file path
    figsize (tuple, optional): figure size
    display_labels (bool, optional): show x-axis tick labels (Default: None; shown when label is provided and there are <= 50 entities)
    return_df (bool, optional): return the ranked dataframe (Default: True)
    fig (Figure | SubFigure, optional): draw into this figure instead of making one, which ignores figsize
                                       & leaves the layout, saving & showing to the caller (Default: None; see grid())

    Dependencies: pandas, numpy, matplotlib, io, resolve_palette(), & formatter()

    Note: error bars are only as good as their source. Bars built from each entity's own
          1-2 replicates are unusable; pass columns derived from the pooled within-group
          noise instead (st.shrink_estimates() produces these). State which the bars are
          (SE or CI) in the figure caption.
    '''
    # Get dataframe from file path if needed
    if type(df) == str:
        df = io.get(pt=df)
    else:
        df = df.copy()

    # Rank entities along the x-axis
    df = df.dropna(subset=[y])
    if sort:
        df = df.sort_values(by=y, ascending=ascending)
    df = df.reset_index(drop=True)
    df['rank'] = np.arange(len(df))

    # Resolve error bars: explicit bounds take priority over a symmetric error column
    if (lower is not None) and (upper is not None):
        err = np.vstack([(df[y] - df[lower]).to_numpy(), (df[upper] - df[y]).to_numpy()])
    elif yerr is not None:
        err = df[yerr].to_numpy()
    else:
        err = None

    fig, owns_fig = _resolve_fig(fig, figsize)
    ax = fig.subplots()

    # Error bars first so the markers sit on top
    if err is not None:
        ax.errorbar(df['rank'], df[y], yerr=err, fmt='none',
                    ecolor=err_color, elinewidth=err_width, alpha=err_alpha, capsize=err_capsize, zorder=1)

    # Markers, optionally colored by category
    if cols is not None:
        cats = df[cols].drop_duplicates().tolist()
        try: cats = sorted(cats)
        except TypeError: pass
        palette = resolve_palette(palette_or_cmap, cats=cats, shift=palette_shift)
        if not isinstance(palette, dict): # seaborn palette names pass through resolve_palette() untouched
            palette = dict(zip(cats, palette_colors(palette_or_cmap, n_colors=len(cats), shift=palette_shift)))
        for cat in cats:
            sub = df[df[cols] == cat]
            ax.plot(sub['rank'], sub[y], linestyle='none', marker=marker, markersize=marker_size,
                    color=palette[cat], alpha=alpha, label=str(cat), zorder=2)
    else:
        ax.plot(df['rank'], df[y], linestyle='none', marker=marker, markersize=marker_size,
                color=color, alpha=alpha, zorder=2)

    # Reference line (i.e., the grand mean)
    if reference is not None:
        ax.axhline(reference, color=reference_color, linestyle=reference_style, linewidth=reference_width, zorder=0)

    # Tick labels are unreadable past a few dozen entities
    if display_labels is None:
        display_labels = (label is not None) and (len(df) <= 50)
    if display_labels and (label is not None):
        ax.set_xticks(df['rank'])
        ax.set_xticklabels(df[label].astype(str))
    else:
        ax.set_xticks([])

    # Format, save & display plot
    if x_axis == '':
        x_axis = 'rank'
    formatter(graph='scat', ax=ax, df=df, x='rank', y=y, cols=cols, file=file if owns_fig else None,
              title=title, title_size=title_size, title_weight=title_weight, title_font=title_font,
              x_axis=x_axis, x_axis_size=x_axis_size, x_axis_weight=x_axis_weight, x_axis_font=x_axis_font,
              x_axis_scale='linear', x_axis_dims=x_axis_dims, x_axis_pad=x_axis_pad,
              x_ticks_size=x_ticks_size, x_ticks_rot=x_ticks_rot, x_ticks_font=x_ticks_font, x_ticks=x_ticks,
              y_axis=y_axis, y_axis_size=y_axis_size, y_axis_weight=y_axis_weight, y_axis_font=y_axis_font,
              y_axis_scale='linear', y_axis_dims=y_axis_dims, y_axis_pad=y_axis_pad,
              y_ticks_size=y_ticks_size, y_ticks_rot=y_ticks_rot, y_ticks_font=y_ticks_font, y_ticks=y_ticks,
              legend_title=legend_title if legend_title != '' else (cols if cols is not None else ''),
              legend_title_size=legend_title_size, legend_title_weight=legend_title_weight, legend_size=legend_size,
              legend_bbox_to_anchor=legend_bbox_to_anchor, legend_loc=legend_loc, legend_items=(0, 0), legend_ncol=legend_ncol,
              legend_columnspacing=legend_columnspacing, legend_handletextpad=legend_handletextpad,
              legend_labelspacing=legend_labelspacing, legend_borderpad=legend_borderpad, legend_handlelength=legend_handlelength,
              dpi=dpi, transparent=transparent, show=show and owns_fig, space_capitalize=space_capitalize, PDB_pt=PDB_pt)

    if return_df:
        return df


def grid(panels: list[dict], nrows: int = 1, ncols: int = None,
        figsize: tuple = (12, 5), width_ratios: list = None, height_ratios: list = None,
        panel_labels: bool | list = False, panel_labels_size: int = 14, panel_labels_weight: str = 'bold', panel_labels_font: str = 'Arial',
        title: str = '', title_size: int = 14, title_weight: str = 'bold', title_font: str = 'Arial',
        legend_mode: str = 'panels', legend_title: str = '', legend_title_size: int = 12, legend_title_weight: str = 'bold', legend_size: int = 12,
        legend_bbox_to_anchor: tuple = (1, 1), legend_loc: str = 'upper left', legend_items: tuple = (0, 0), legend_ncol: int = 1,
        dpi: int = 0, transparent: bool = True, show: bool = True, file: str = None):
    '''
    grid(): combines graph methods into 1 figure

    Parameters:
    panels (list[dict]): 1 dictionary per panel, each holding the graph method as 'func' & that method's
                         arguments as the remaining keys (i.e., {'func': dist, 'graph': 'half_offset',
                         'df': df, 'x': 'GFP', 'cols': 'Sample'}); every panel keeps its own faceting,
                         while file, show & fig are set by grid()
    nrows (int, optional): # of panel rows (Default: 1)
    ncols (int, optional): # of panel columns (Default: None; enough columns to hold the panels)
    figsize (tuple, optional): figure size
    width_ratios (list, optional): relative width per panel column (i.e., [2,1])
    height_ratios (list, optional): relative height per panel row
    panel_labels (bool | list, optional): label panels A, B, C... (True) or with the given labels (Default: False)
    panel_labels_size (int, optional): panel label font size
    panel_labels_weight (str, optional): panel label bold, italics, etc.
    panel_labels_font (str, optional): panel label font
    title (str, optional): figure title
    title_size (int, optional): figure title font size
    title_weight (str, optional): figure title bold, italics, etc.
    title_font (str, optional): figure title font
    legend_mode (str, optional): keep every panel's own legend ('panels') or combine them into 1 figure legend ('figure'; Default: 'panels')
    legend_title (str, optional): figure legend title
    legend_title_size (int, optional): figure legend title font size
    legend_title_weight (str, optional): figure legend title bold, italics, etc.
    legend_size (int, optional): figure legend font size
    legend_bbox_to_anchor (tuple, optional): coordinates for bbox anchor
    legend_loc (str, optional): figure legend location
    legend_items (tuple, optional): figure legend items to show (start, end)
    legend_ncol (int, optional): # of figure legend columns
    dpi (int, optional): figure dpi (Default: 1200)
    transparent (bool, optional): whether to save static images with transparent background (Default: True)
    show (bool, optional): show plot (Default: True)
    file (str, optional): output plot file path (static images only)

    Dependencies: math, matplotlib, numpy, _resolve_fig(), _make_figure_legend(), & _final_save_show()
    '''
    if len(panels) == 0:
        raise ValueError("panels is empty! Provide 1 dictionary per panel.")

    if ncols is None:
        ncols = math.ceil(len(panels) / nrows)
    if nrows * ncols < len(panels):
        raise ValueError(f"nrows x ncols ({nrows} x {ncols}) is smaller than the number of panels ({len(panels)})!")

    if legend_mode not in ['panels', 'figure']:
        raise ValueError("Invalid legend_mode! panels, figure")

    if file is not None and file.split('.')[-1].lower() in ['html', 'json']:
        raise ValueError("grid() saves static images only because mpld3 does not support subfigures!")

    # Constrained layout because tight_layout() cannot arrange subfigures
    fig = plt.figure(figsize=figsize, layout='constrained')
    subfigs = np.array(fig.subfigures(nrows, ncols, width_ratios=width_ratios, height_ratios=height_ratios)).reshape(-1)

    if panel_labels is True:
        labels = [chr(ord('A') + i) for i in range(len(panels))]
    elif isinstance(panel_labels, (list, tuple)):
        labels = list(panel_labels)
    else:
        labels = []

    panel_axes = []
    for i, (subfig, panel) in enumerate(zip(subfigs, panels)):
        panel = dict(panel) # Leave the caller's dictionary alone
        func = panel.pop('func', None)
        if func is None:
            raise ValueError("Every panel needs a 'func' key (i.e., {'func': dist, 'graph': 'half_offset', ...})!")

        panel['fig'] = subfig
        panel['file'] = None # grid() saves & shows the whole figure once
        panel['show'] = False
        func(**panel)

        panel_axes.append(np.array(subfig.axes)) # Collected from the subfigure since the methods return different things
        if i < len(labels):
            subfig.text(0, 1, labels[i], fontsize=panel_labels_size, fontweight=panel_labels_weight,
                        fontfamily=panel_labels_font, ha='left', va='top')

    for subfig in subfigs[len(panels):]: # Leave unused cells blank
        subfig.set_visible(False)

    if title != '':
        fig.suptitle(title, fontsize=title_size, fontweight=title_weight, family=title_font)

    if legend_mode == 'figure': # 1 legend built from every panel's entries, panel legends included
        _make_figure_legend(
            fig,
            np.concatenate(panel_axes),
            legend_title=legend_title,
            legend_title_size=legend_title_size,
            legend_title_weight=legend_title_weight,
            legend_size=legend_size,
            legend_bbox_to_anchor=legend_bbox_to_anchor,
            legend_loc=legend_loc,
            legend_items=legend_items,
            legend_ncol=legend_ncol,
            proxy=True
        )

    _final_save_show(fig, file=file, dpi=dpi, transparent=transparent, PDB_pt=None, icon='python', show=show)

    return fig, panel_axes

# Color display methods
def matplotlib_cmaps():
    ''' 
    matplotlib_cmaps(): view all matplotlib color maps
    
    Dependencies: matplotlib & numpy
    '''
    # Get the list of all available colormaps
    cmaps = plt.colormaps()

    # Create some data to display the colormaps
    gradient = np.linspace(0, 1, 256)
    gradient = np.vstack((gradient, gradient))

    # Define how many colormaps to show per row
    n_col = 4
    n_row = len(cmaps) // n_col + 1

    # Create a figure to display the colormaps
    fig, axes = plt.subplots(n_row, n_col, figsize=(12, 15))
    axes = axes.flatten()

    # Loop through all colormaps and display them
    for i, cmap in enumerate(cmaps):
        ax = axes[i]
        ax.imshow(gradient, aspect='auto', cmap=plt.get_cmap(cmap))
        ax.set_title(cmap, fontsize=8)
        ax.axis('off')

    # Turn off any unused subplots
    for j in range(i+1, len(axes)):
        axes[j].axis('off')

    # Display plot
    plt.tight_layout()
    plt.show()

def seaborn_palettes():
    ''' 
    seaborn_palettes(): view all seaborn color palettes
    
    Dependencies: matplotlib & seaborn
    '''
    # List of common Seaborn palettes
    palettes = [
        "deep", "muted", "bright", "pastel", "dark", "colorblind",
        "husl", "hsv", "Paired", "Set1", "Set2", "Set3", "tab10", "tab20"
    ]
    
    # Create a figure to display the color palettes
    n_col = 2  # Palettes per row
    n_row = len(palettes) // n_col + 1
    fig, axes = plt.subplots(n_row, n_col, figsize=(10, 8))
    axes = axes.flatten()

    # Loop through the palettes and display them
    for i, palette in enumerate(palettes):
        ax = axes[i]
        colors = sns.color_palette(palette, 10)  # Get the palette with 10 colors
        # Plot the colors as a series of rectangles (like palplot)
        for j, color in enumerate(colors):
            ax.add_patch(plt.Rectangle((j, 0), 1, 1, color=color))
        
        ax.set_xlim(0, len(colors))
        ax.set_ylim(0, 1)
        ax.set_title(palette, fontsize=12)
        ax.axis('off')

    # Turn off any unused subplots
    for j in range(i + 1, len(axes)):
        axes[j].axis('off')

    # Display plot
    plt.tight_layout()
    plt.show()