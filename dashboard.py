"""Tabular data visualization dashboard for protein interaction data.

Built with Panel + HoloViews + Polars.

Run with either:

 panel serve dashboard.py --show

or, as a plain script:

 python dashboard.py
"""

from __future__ import annotations

import holoviews as hv
import panel as pn
import polars as pl
import polars.selectors as cs

pn.extension("tabulator")
hv.extension("bokeh")

# ---------------------------------------------------------------------------
# Load data
# ---------------------------------------------------------------------------
DATA_PATH = "output/probabilities_go_name_metadata.parquet"
df = pl.read_parquet(DATA_PATH)
df_pd = df.to_pandas()

# ---------------------------------------------------------------------------
# Auto-detect fields based on dtypes (replaces hardcoded lists)
# ---------------------------------------------------------------------------
# Numeric columns for plotting
numeric_cols = df.select(cs.numeric()).columns
# Prefer Interaction_probability first if present
if "Interaction_probability" in numeric_cols:
    X_FIELD_OPTIONS = ["Interaction_probability"] + [
        c for c in numeric_cols if c != "Interaction_probability"
    ]
else:
    X_FIELD_OPTIONS = sorted(numeric_cols, key=str.lower)

if not X_FIELD_OPTIONS:
    raise ValueError("No numeric columns found for X-axis plotting")

# String-like columns for filtering
string_selector = cs.string() | cs.categorical() | cs.enum() | cs.boolean()
filter_cols = df.select(string_selector).columns

# Fallback: use any non-numeric column if no strings detected
if not filter_cols:
    filter_cols = [c for c in df.columns if c not in X_FIELD_OPTIONS]

# Split into low vs high cardinality just for UI grouping (optional)
CATEGORICAL_FILTER_COLS = []
DISCRETE_FILTER_COLS = []
for col in sorted(filter_cols, key=str.lower):
    try:
        nunique = df[col].n_unique()
    except Exception:
        nunique = 10**9
    if nunique <= 100:
        CATEGORICAL_FILTER_COLS.append(col)
    else:
        DISCRETE_FILTER_COLS.append(col)

ALL_FILTER_COLS = CATEGORICAL_FILTER_COLS + DISCRETE_FILTER_COLS

# Pre-compute sorted, de-duplicated, stringified options for each filter.
OPTIONS: dict[str, list[str]] = {}
for col in ALL_FILTER_COLS:
    vals = df[col].drop_nulls().unique().to_list()
    OPTIONS[col] = sorted({str(v) for v in vals})

# Distinct colors for each curve (cycled).
PALETTE = [
    "#1f77b4",
    "#ff7f0e",
    "#2ca02c",
    "#d62728",
    "#9467bd",
    "#8c564b",
    "#e377c2",
    "#7f7f7f",
    "#bcbd22",
    "#17becf",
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
    value=1,
    start=1,
    end=5,
    name="Curves",
    width=200,
)
apply_btn = pn.widgets.Button(
    name="Apply (force recompute)",
    button_type="primary",
    width=180,
)

# ---------------------------------------------------------------------------
# Containers (filled in by `rebuild` / `update_outputs`)
# ---------------------------------------------------------------------------
curves_row = pn.Row(sizing_mode="stretch_width", scroll=True, height=560)
filter_tables_col = pn.Column(sizing_mode="stretch_width")
plot_pane = pn.pane.HoloViews(sizing_mode="stretch_width", height=430)
full_table = pn.widgets.Tabulator(
    df_pd,
    height=420,
    pagination="local",
    page_size=25,
    disabled=True,
    header_filters=True,
    layout="fit_data_stretch",
    show_index=False,
)

# In-memory state: one dict of widgets per curve.
curve_widgets: list[dict] = []


# ---------------------------------------------------------------------------
# Per-curve widget construction
# ---------------------------------------------------------------------------
def make_filter_widget(col: str, width: int) -> dict:
    """A filter is a TextInput (fuzzy search) stacked above a MultiChoice."""
    search = pn.widgets.TextInput(
        placeholder=col,
        name="",
        width=width,
    )
    mc = pn.widgets.MultiChoice(
        name="",
        value=[],
        options=OPTIONS[col],
        width=width,
        max_items=20,
    )

    def update_options(_event=None):
        mc.options = fuzzy_filter(search.value, OPTIONS[col])

    search.param.watch(update_options, "value")
    return {"search": search, "mc": mc, "col": col}


def make_curve_widgets(i: int, width: int) -> dict:
    color = pn.widgets.ColorPicker(
        value=PALETTE[i % len(PALETTE)],
        name="Color",
        width=80,
    )
    name = pn.widgets.TextInput(
        value=f"Curve {i + 1}",
        name="Name",
        width=140,
    )
    x_field = pn.widgets.Select(
        value=X_FIELD_OPTIONS[0],
        options=X_FIELD_OPTIONS,
        name="Field",
        width=160,
    )
    bw = pn.widgets.FloatInput(
        value=0.05,
        name="Bandwidth",
        step=0.01,
        start=0.001,
        end=1.0,
        width=80,
    )
    filters: dict[str, dict] = {
        col: make_filter_widget(col, width) for col in ALL_FILTER_COLS
    }
    return {
        "color": color,
        "name": name,
        "x_field": x_field,
        "bw": bw,
        "filters": filters,
    }


# ---------------------------------------------------------------------------
# Data + plot computation for a single curve
# ---------------------------------------------------------------------------
def compute_curve(widgets: dict) -> tuple[pl.DataFrame, hv.Element | None]:
    mask = pl.lit(True)
    for col, fw in widgets["filters"].items():
        vals = fw["mc"].value
        if vals:
            mask = mask & pl.col(col).cast(pl.Utf8).is_in(vals)
    sub = df.filter(mask)
    if len(sub) < 2:
        return sub, None
    x_field = widgets["x_field"].value
    data = sub.select(x_field).drop_nulls().to_pandas()
    if data.empty or data[x_field].nunique() < 2:
        return sub, None
    label = f"{widgets['name'].value} (n={len(sub)})"
    bw = widgets["bw"].value
    try:
        kde = hv.Distribution(
            data,
            kdims=[x_field],
            label=label,
        ).opts(
            color=widgets["color"].value,
            fill_alpha=0.3,
            line_width=2,
            tools=["hover"],
            bandwidth=bw,
        )
    except Exception:
        kde = hv.Distribution(
            data,
            kdims=[x_field],
            label=label,
        ).opts(
            color=widgets["color"].value,
            fill_alpha=0.3,
            line_width=2,
            tools=["hover"],
        )
    return sub, kde


# ---------------------------------------------------------------------------
# Reactive outputs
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
            height=200,
            pagination="local",
            page_size=8,
            disabled=True,
            header_filters=True,
            layout="fit_data_stretch",
            show_index=False,
        )
        table_panes.append((title, tp))
    if overlays:
        plot = hv.Overlay(overlays).opts(
            legend_position="right",
            width=950,
            height=400,
            title="Density plot",
        )
    else:
        plot = hv.Curve([]).opts(title="No data", width=950, height=400)
    plot_pane.object = plot
    filter_tables_col.clear()
    for title, tp in table_panes:
        filter_tables_col.append(pn.pane.Markdown(title))
        filter_tables_col.append(tp)


# ---------------------------------------------------------------------------
# Rebuild the per-curve control panels
# ---------------------------------------------------------------------------
PANEL_WIDTH = 520
FILTER_WIDTH = PANEL_WIDTH - 20


def rebuild(event=None) -> None:
    n = n_curves.value
    curve_widgets.clear()
    curves_row.clear()
    for i in range(n):
        w = make_curve_widgets(i, FILTER_WIDTH)
        curve_widgets.append(w)
        header = pn.pane.Markdown(
            object=pn.bind(lambda nm: f"### {nm}", w["name"]),
            sizing_mode="stretch_width",
        )
        controls = [
            header,
            pn.Row(w["name"], w["color"], w["x_field"], w["bw"]),
        ]
        for col in ALL_FILTER_COLS:
            fw = w["filters"][col]
            controls.append(pn.Column(fw["search"], fw["mc"]))
        pane = pn.Column(
            *controls,
            width=PANEL_WIDTH,
            styles={"border": "1px solid #ddd", "padding": "10px"},
            scroll=True,
        )
        curves_row.append(pane)
    update_outputs()
    for w in curve_widgets:
        for key in ("color", "name", "x_field", "bw"):
            w[key].param.watch(lambda e: update_outputs(), "value")
        for fw in w["filters"].values():
            fw["mc"].param.watch(lambda e: update_outputs(), "value")


n_curves.param.watch(rebuild, "value")
apply_btn.on_click(update_outputs)
rebuild()

# ---------------------------------------------------------------------------
# Layout
# ---------------------------------------------------------------------------
header_md = pn.pane.Markdown(
    f"""
# Protein Interaction Density Dashboard

{len(df):,} rows – {df.width} cols.
Detected {len(X_FIELD_OPTIONS)} numeric fields for plotting, {len(ALL_FILTER_COLS)} string fields for filtering.
""",
    sizing_mode="stretch_width",
)

template = pn.template.FastListTemplate(
    title="Protein Interaction Density Dashboard",
    sidebar=[
        n_curves,
        apply_btn,
        pn.pane.Markdown(
            "Leave a filter empty to include all values. Type to fuzzy-match."
        ),
    ],
    main=[
        header_md,
        plot_pane,
        curves_row,
        pn.pane.Markdown("**Filtered data (per curve)**"),
        filter_tables_col,
        pn.pane.Markdown(
            f"**Full data ({len(df_pd):,} rows x {df_pd.shape[1]} cols)**"
        ),
        full_table,
    ],
)

template.servable()

if __name__ == "__main__":
    pn.serve(template, show=True, port=5006)
