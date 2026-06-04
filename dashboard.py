"""Tabular data visualization dashboard for protein interaction data.

Built with Panel + HoloViews + Polars.

Run with either:

    panel serve dashboard.py --show

or, as a plain script:

    python dashboard.py
"""
from __future__ import annotations

import polars as pl
import panel as pn
import holoviews as hv

pn.extension('tabulator')
hv.extension('bokeh')

# ---------------------------------------------------------------------------
# Load data
# ---------------------------------------------------------------------------
DATA_PATH = 'output/probabilities_go_name_metadata.parquet'
df = pl.read_parquet(DATA_PATH)
df_pd = df.to_pandas()

# Field used as the X axis of the density curve.
X_FIELD_OPTIONS = [
    'Interaction_probability',
    'Interactor_A_length',
    'Interactor_B_length',
]

# Columns exposed as filter widgets.
CATEGORICAL_FILTER_COLS = [
    'Category_A', 'Category_B',
    'Location_A', 'Location_B',
    'GO_A', 'GO_B',
]
DISCRETE_FILTER_COLS = [
    'Interactor_A', 'Interactor_B',
    'Interactor_A_uniprot', 'Interactor_B_uniprot',
]
ALL_FILTER_COLS = CATEGORICAL_FILTER_COLS + DISCRETE_FILTER_COLS

# Pre-compute sorted, de-duplicated, stringified options for each filter.
OPTIONS: dict[str, list[str]] = {}
for col in ALL_FILTER_COLS:
    vals = df[col].drop_nulls().unique().to_list()
    OPTIONS[col] = sorted({str(v) for v in vals})

# Distinct colors for each curve (cycled).
PALETTE = [
    '#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd',
    '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22', '#17becf',
]

# Cap on how many fuzzy-matched options to show in the dropdown.
FUZZY_TOP_N = 30


# ---------------------------------------------------------------------------
# Fuzzy matching
# ---------------------------------------------------------------------------
def fuzzy_score(query: str, option: str) -> float:
    """Subsequence match with bonuses for prefix / consecutive chars.

    Returns 0.0 if `query` is not a subsequence of `option` (case-insensitive).
    Higher score = better match.
    """
    if not query:
        return 1.0
    q = query.lower()
    o = option.lower()
    qi = 0
    score = 0.0
    consec = 0
    for c in o:
        if qi < len(q) and c == q[qi]:
            qi += 1
            consec += 1
            score += 10.0 + consec * 5.0
        else:
            consec = 0
    if qi < len(q):
        return 0.0
    # Slight penalty for long options, bonus for prefix.
    score -= len(o) * 0.01
    if o.startswith(q):
        score += 50.0
    return score


def fuzzy_filter(query: str, options: list[str], top_n: int = FUZZY_TOP_N) -> list[str]:
    q = query.strip()
    if not q:
        return options
    scored = [(fuzzy_score(q, opt), opt) for opt in options]
    scored = [(s, o) for s, o in scored if s > 0]
    scored.sort(key=lambda x: (-x[0], x[1]))
    return [o for _, o in scored[:top_n]]


# ---------------------------------------------------------------------------
# Top-level widgets
# ---------------------------------------------------------------------------
n_curves = pn.widgets.IntSlider(
    value=1, start=1, end=5, name='Curves', width=200,
)
apply_btn = pn.widgets.Button(
    name='Apply (force recompute)', button_type='primary', width=180,
)

# ---------------------------------------------------------------------------
# Containers (filled in by `rebuild` / `update_outputs`)
# ---------------------------------------------------------------------------
curves_row = pn.Row(sizing_mode='stretch_width', scroll=True, height=560)
filter_tables_col = pn.Column(sizing_mode='stretch_width')
plot_pane = pn.pane.HoloViews(sizing_mode='stretch_width', height=430)
full_table = pn.widgets.Tabulator(
    df_pd,
    height=420, pagination='local', page_size=25, disabled=True,
    header_filters=True, layout='fit_data_stretch', show_index=False,
)

# In-memory state: one dict of widgets per curve.
curve_widgets: list[dict] = []


# ---------------------------------------------------------------------------
# Per-curve widget construction
# ---------------------------------------------------------------------------
def make_filter_widget(col: str, width: int) -> dict:
    """A filter is a TextInput (fuzzy search) stacked above a MultiChoice.

    The MultiChoice has no label because the column name is shown in the
    TextInput's placeholder. Selected chips are preserved across search updates.
    """
    search = pn.widgets.TextInput(
        placeholder=col, name='', width=width,
    )
    mc = pn.widgets.MultiChoice(
        name='', value=[],
        options=OPTIONS[col], width=width, max_items=20,
    )

    def update_options(_event=None):
        mc.options = fuzzy_filter(search.value, OPTIONS[col])

    search.param.watch(update_options, 'value')
    return {'search': search, 'mc': mc, 'col': col}


def make_curve_widgets(i: int, width: int) -> dict:
    color = pn.widgets.ColorPicker(
        value=PALETTE[i % len(PALETTE)], name='Color', width=80,
    )
    name = pn.widgets.TextInput(
        value=f'Curve {i+1}', name='Name', width=140,
    )
    x_field = pn.widgets.Select(
        value='Interaction_probability', options=X_FIELD_OPTIONS,
        name='Field', width=160,
    )
    bw = pn.widgets.FloatInput(
        value=0.05, name='Bandwidth', step=0.01,
        start=0.001, end=1.0, width=80,
    )
    filters: dict[str, dict] = {
        col: make_filter_widget(col, width) for col in ALL_FILTER_COLS
    }
    return {
        'color': color, 'name': name, 'x_field': x_field,
        'bw': bw, 'filters': filters,
    }


# ---------------------------------------------------------------------------
# Data + plot computation for a single curve
# ---------------------------------------------------------------------------
def compute_curve(widgets: dict) -> tuple[pl.DataFrame, hv.Element | None]:
    mask = pl.lit(True)
    for col, fw in widgets['filters'].items():
        vals = fw['mc'].value
        if vals:
            mask = mask & pl.col(col).cast(pl.Utf8).is_in(vals)
    sub = df.filter(mask)
    if len(sub) < 2:
        return sub, None
    x_field = widgets['x_field'].value
    data = sub.select(x_field).drop_nulls().to_pandas()
    if data.empty or data[x_field].nunique() < 2:
        return sub, None
    label = f"{widgets['name'].value} (n={len(sub)})"
    bw = widgets['bw'].value
    try:
        kde = hv.Distribution(
            data, kdims=[x_field], label=label,
        ).opts(
            color=widgets['color'].value,
            fill_alpha=0.3, line_width=2, tools=['hover'],
            bandwidth=bw,
        )
    except Exception:
        kde = hv.Distribution(
            data, kdims=[x_field], label=label,
        ).opts(
            color=widgets['color'].value,
            fill_alpha=0.3, line_width=2, tools=['hover'],
        )
    return sub, kde


# ---------------------------------------------------------------------------
# Reactive outputs: plot + per-curve filtered-data preview tables
# ---------------------------------------------------------------------------
def update_outputs() -> None:
    overlays = []
    table_panes = []
    for i, w in enumerate(curve_widgets):
        sub, kde = compute_curve(w)
        if kde is not None:
            overlays.append(kde)
        preview = sub.to_pandas() if len(sub) <= 500 else sub.head(500).to_pandas()
        title = f"**{w['name'].value}** — {len(sub):,} rows ({w['x_field'].value})"
        tp = pn.widgets.Tabulator(
            preview,
            height=200, pagination='local', page_size=8, disabled=True,
            header_filters=True, layout='fit_data_stretch', show_index=False,
        )
        table_panes.append((title, tp))
    if overlays:
        plot = hv.Overlay(overlays).opts(
            legend_position='right', width=950, height=400,
            title='Density plot',
        )
    else:
        plot = hv.Curve([]).opts(title='No data', width=950, height=400)
    plot_pane.object = plot
    filter_tables_col.clear()
    for title, tp in table_panes:
        filter_tables_col.append(pn.pane.Markdown(title))
        filter_tables_col.append(tp)


# ---------------------------------------------------------------------------
# Rebuild the per-curve control panels when n_curves changes
# ---------------------------------------------------------------------------
PANEL_WIDTH = 520
FILTER_WIDTH = PANEL_WIDTH - 20  # account for 10px padding on each side


def rebuild(event=None) -> None:
    n = n_curves.value
    curve_widgets.clear()
    curves_row.clear()
    for i in range(n):
        w = make_curve_widgets(i, FILTER_WIDTH)
        curve_widgets.append(w)
        header = pn.pane.Markdown(
            object=pn.bind(lambda nm: f'### {nm}', w['name']),
            sizing_mode='stretch_width',
        )
        controls = [
            header,
            pn.Row(w['name'], w['color'], w['x_field'], w['bw']),
        ]
        for col in ALL_FILTER_COLS:
            fw = w['filters'][col]
            controls.append(pn.Column(fw['search'], fw['mc']))
        pane = pn.Column(
            *controls,
            width=PANEL_WIDTH,
            styles={'border': '1px solid #ddd', 'padding': '10px'},
            scroll=True,
        )
        curves_row.append(pane)
    update_outputs()
    # Wire watchers for live updates on every widget we just created.
    for w in curve_widgets:
        for key in ('color', 'name', 'x_field', 'bw'):
            w[key].param.watch(lambda e: update_outputs(), 'value')
        for fw in w['filters'].values():
            fw['mc'].param.watch(lambda e: update_outputs(), 'value')


n_curves.param.watch(rebuild, 'value')
apply_btn.on_click(update_outputs)
rebuild()

# ---------------------------------------------------------------------------
# Layout
# ---------------------------------------------------------------------------
header_md = pn.pane.Markdown(
    f"""
# Protein Interaction Density Dashboard

{len(df):,} rows - {df.width} cols. Adjust the controls below; the plot,
filtered tables, and full data table all update live.
""",
    sizing_mode='stretch_width',
)

template = pn.template.FastListTemplate(
    title='Protein Interaction Density Dashboard',
    sidebar=[
        n_curves,
        apply_btn,
        pn.pane.Markdown(
            'Leave a filter empty to include all values for that column. '
            'Type in a filter\'s search box to fuzzy-match the dropdown.'
        ),
    ],
    main=[
        header_md,
        plot_pane,
        curves_row,
        pn.pane.Markdown('**Filtered data (per curve)**'),
        filter_tables_col,
        pn.pane.Markdown(f'**Full data ({len(df_pd):,} rows x {df_pd.shape[1]} cols)**'),
        full_table,
    ],
)

template.servable()


if __name__ == '__main__':
    pn.serve(template, show=True, port=5006)
