import marimo

__generated_with = "0.23.8"
app = marimo.App(width="medium")


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The data we need to make the plots for RF2PPI are shattered across multiple dataframes. We wrangle and join them here.
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Dependencies
    """)
    return


@app.cell
def _():
    import polars as pl

    return (pl,)


@app.cell
def _():
    import polars.selectors as cs

    return (cs,)


@app.cell
def _():
    import json

    return (json,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Data Wrangling
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Go data
    """)
    return


@app.cell
def _(pl):
    go_data_raw = pl.read_csv(
        "data/ATH_GO_GOSLIM.txt",
        separator='\t',
        skip_lines=4,
        has_header=False
    )
    return (go_data_raw,)


@app.cell
def _(go_data_raw, pl):
    # This is data that is constrained to location
    go_cc_data = go_data_raw.filter(
        pl.col("column_8") == 'C'
    )
    return (go_cc_data,)


@app.cell
def _(go_cc_data):
    go_cc_relevant_data_no_name = go_cc_data.select(["column_3","column_4","column_6","column_5"])
    return (go_cc_relevant_data_no_name,)


@app.cell
def _(go_cc_relevant_data_no_name):
    go_cc_relevant_data = go_cc_relevant_data_no_name.rename(
        {
            "column_3":"Name",
            "column_4": "Category",
            "column_6": "GO",
            "column_5": "Location"
        }
    )
    return (go_cc_relevant_data,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Biogrid data
    """)
    return


@app.cell
def _(pl):
    bio_grid_data_raw = pl.read_csv(
        "Data/BIOGRID-ALL-5.0.257.tab3.txt",
        separator='\t',
        has_header=True,
        null_values=["-"]
    )
    return (bio_grid_data_raw,)


@app.cell
def _(bio_grid_data_raw):
    interactor_A_dict = dict(zip(bio_grid_data_raw["Systematic Name Interactor A"],bio_grid_data_raw["SWISS-PROT Accessions Interactor A"]))
    return (interactor_A_dict,)


@app.cell
def _(bio_grid_data_raw):
    interactor_B_dict = dict(zip(bio_grid_data_raw["Systematic Name Interactor B"],bio_grid_data_raw["SWISS-PROT Accessions Interactor B"]))
    return (interactor_B_dict,)


@app.cell
def _(interactor_A_dict, interactor_B_dict):
    gene_protein_name_dict = interactor_A_dict | interactor_B_dict
    return (gene_protein_name_dict,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Size data
    """)
    return


@app.cell
def _(json):
    # Open the JSON file and load it as a dictionary
    with open('data/protein_sizes.json', 'r', encoding='utf-8') as file:
        go_size_data = json.load(file)
    return (go_size_data,)


@app.cell
def _(go_size_data):
    go_size_data_flat = {
        outer_key: inner_dict["length"] 
        for outer_key, inner_dict in go_size_data.items() 
        if isinstance(inner_dict, dict) and "length" in inner_dict
    }
    return (go_size_data_flat,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Probabilities
    """)
    return


@app.cell
def _(pl):
    interaction_probabilites_raw_data = pl.read_csv(
        "data/run_schema_atair.txt.log",
        separator='\t',
    )
    return (interaction_probabilites_raw_data,)


@app.cell
def _(interaction_probabilites_raw_data, pl):
    interaction_probabilities_cleaned_up = interaction_probabilites_raw_data.with_columns(
            pl.col("Input_MSA").str.replace("arabidopsis_pairs/","").str.replace(".a3m","").str.split_exact("_",1).struct.rename_fields(["Interactor_A","Interactor_B"])
    ).unnest()
    return (interaction_probabilities_cleaned_up,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Add metadata to interactors
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Polars cannot easily append suffixes to column the same way pandas can. So, better make new data-frames.
    """)
    return


@app.cell
def _(cs, go_cc_relevant_data):
    go_cc_interactor_A = go_cc_relevant_data.select(
        cs.all().name.suffix("_A")
    )
    return (go_cc_interactor_A,)


@app.cell
def _(cs, go_cc_relevant_data):
    go_cc_interactor_B = go_cc_relevant_data.select(
        cs.all().name.suffix("_B")
    )
    return (go_cc_interactor_B,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Joining the protein interaction probabilities with table/s that have GO, location, category data.
    """)
    return


@app.cell
def _(
    go_cc_interactor_A,
    go_cc_interactor_B,
    interaction_probabilities_cleaned_up,
):
    probabilites_and_go_data = interaction_probabilities_cleaned_up.join(
        go_cc_interactor_A, right_on="Name_A", left_on="Interactor_A", how="left" 
    ).join(
        go_cc_interactor_B, left_on="Interactor_B",right_on="Name_B", how="left"
    ).select(
        [
            "Interactor_A",
            "Category_A",
            "Location_A",
            "GO_A",
            "Interactor_B",
            "Category_B",
            "Location_B",
            "GO_B",
            "Interaction_probability"
        ]
    ).unique()
    return (probabilites_and_go_data,)


@app.cell
def _(gene_protein_name_dict, pl, probabilites_and_go_data):
    probabilites_go_protein_name = probabilites_and_go_data.with_columns(
        pl.col("Interactor_A").replace(gene_protein_name_dict, default=None).alias("Interactor_A_uniprot"),
        pl.col("Interactor_B").replace(gene_protein_name_dict, default=None).alias("Interactor_B_uniprot")
    )
    return (probabilites_go_protein_name,)


@app.cell
def _(go_size_data_flat, pl, probabilites_go_protein_name):
    probabilites_go_protein_name_length = probabilites_go_protein_name.with_columns(
        pl.col("Interactor_A_uniprot").replace(go_size_data_flat, default=None).alias("Interactor_A_length"),
        pl.col("Interactor_B_uniprot").replace(go_size_data_flat, default=None).alias("Interactor_B_length")
    )
    return (probabilites_go_protein_name_length,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Plotting
    """)
    return


@app.cell
def _(probabilites_go_protein_name_length):
    probabilites_go_protein_name_length
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Scratch
    """)
    return


@app.cell
def _():
 
    return


if __name__ == "__main__":
    app.run()
