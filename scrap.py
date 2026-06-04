import marimo

__generated_with = "0.23.6"
app = marimo.App(width="full")


@app.cell
def _():
    import polars as pl

    return (pl,)


@app.cell
def _():
    import marimo as mo

    return (mo,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Functions
    """)
    return


@app.cell
def _(os, re):
    def list_fasta_fields(filepath, delimiters=":="):
        """
        List unique metadata fields present in FASTA headers.

        Args:
            filepath (str): Path to the FASTA file.
            delimiters (str, optional): Characters used as key/value separators.
                Default ":=" catches both "gene_symbol:TP53" and "gene=TP53".

        Returns:
            list[str]: Sorted field names found in headers.
        """
        if not os.path.exists(filepath):
            raise FileNotFoundError(f"File not found: {filepath}")

        # build a pattern like r'([A-Za-z0-9_\-\.]+)[:=]([^\s]+)'
        delim_class = "[" + re.escape(delimiters) + "]"
        field_pattern = re.compile(rf"([A-Za-z0-9_\-\.]+){delim_class}([^\s]+)")

        fields = set()

        with open(filepath, 'r') as f:
            for line in f:
                if not line.startswith(">"):
                    continue

                header = line[1:].strip()
                # skip the primary ID (first token), then scan the rest
                parts = header.split(maxsplit=1)
                if len(parts) < 2:
                    continue

                metadata = parts[1]

                for match in field_pattern.finditer(metadata):
                    fields.add(match.group(1))

        return sorted(fields)

    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Fasta dict
    """)
    return


@app.cell
def _():
    import os
    import re

    def parse_fasta(filepath, key_field=None):
        """
        Parses a FASTA file into a dictionary.

        Args:
            filepath (str): Path to the FASTA file.
            key_field (str, optional): A specific metadata field in the header to use as the key 
                                       (e.g., 'gene_symbol'). If None, uses the sequence ID.

        Returns:
            dict: Keys are the chosen identifiers; values are the sequences.
        """
        if not os.path.exists(filepath):
            raise FileNotFoundError(f"File not found: {filepath}")

        fasta_dict = {}
        version_tracker = {}
        current_id = None
        current_version = -1
        current_seq = []

        def save_current_entry():
            """Helper to save the current sequence if it is a newer version."""
            nonlocal current_id, current_seq, current_version
            if current_id:
                sequence = "".join(current_seq)
                # If the ID is new or we found a higher version number, update the dictionary
                if current_id not in fasta_dict or current_version > version_tracker.get(current_id, -1):
                    fasta_dict[current_id] = sequence
                    version_tracker[current_id] = current_version

        with open(filepath, 'r') as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue

                if line.startswith(">"):
                    # Save the previous entry before processing the new header
                    save_current_entry()

                    header_line = line[1:]
                    parts = header_line.split()

                    # 1. Handle Versioning (from the primary ID at the start)
                    primary_id = parts[0]
                    if "." in primary_id:
                        base_id, ver_str = primary_id.rsplit(".", 1)
                        try:
                            current_version = int(ver_str)
                        except ValueError:
                            current_version = 0
                    else:
                        base_id, current_version = primary_id, 0

                    target_id = None
                    if key_field:
                        # Look for the pattern 'field_name:value' in the header
                        # Using regex to handle potential formatting variations
                        match = re.search(fr"{key_field}:([^\s]+)", header_line)
                        if match:
                            target_id = match.group(1)

                    # Fallback to base_id if key_field is not found or not provided
                    current_id = target_id if target_id else base_id
                    current_seq = []
                else:
                    current_seq.append(line)

            save_current_entry()

        return fasta_dict


    return os, parse_fasta, re


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Operations
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Arabidopsis
    """)
    return


@app.cell
def _(parse_fasta):
    athaliana = parse_fasta("input/Athaliana_447_Araport11.protein.fa")
    return (athaliana,)


@app.cell
def _(pl):
    athaliana_interaction_raw_data = pl.read_csv("input/Arabidopsis_biogrid_interaction_data.tsv", separator='\t')
    return (athaliana_interaction_raw_data,)


@app.cell
def _(athaliana, athaliana_interaction_raw_data, pl):
    arabidopsis_thaliana_interacting_protiens_with_sequences_and_gene_names = athaliana_interaction_raw_data.with_columns(
        sequence_A=pl.col("Systematic Name Interactor A").replace_strict(athaliana, default=None),
        sequence_B=pl.col("Systematic Name Interactor B").replace_strict(athaliana, default=None)
    ).select(
        "Systematic Name Interactor A",
        "SWISS-PROT Accessions Interactor A",
        "sequence_A",
        "Systematic Name Interactor B",
        "SWISS-PROT Accessions Interactor B",
        "sequence_B",
        "Experimental System"
    )
    return (
        arabidopsis_thaliana_interacting_protiens_with_sequences_and_gene_names,
    )


@app.cell
def _(arabidopsis_thaliana_interacting_protiens_with_sequences_and_gene_names):
    arabidopsis_thaliana_interacting_protiens_with_sequences_and_gene_names.head()
    return


@app.cell
def _(arabidopsis_thaliana_interacting_protiens_with_sequences_and_gene_names):
    arabidopsis_thaliana_interacting_protiens_with_sequences_and_gene_names.rename({"Systematic Name Interactor A": "Interactor_A", "Systematic Name Interactor B": "Interactor_B"}).write_csv(
        "Athaliana_all_genes.csv"
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Humans
    """)
    return


@app.cell
def _(parse_fasta):
    humans = parse_fasta("input/Homo_sapiens.GRCh38.pep.all.fa", key_field="gene_symbol")
    return (humans,)


@app.cell
def _(pl):
    humans_interactions_table_raw_data  = pl.read_csv(
        "input/BIOGRID-GENE-113010-5.0.257.tab3.txt", separator='\t',null_values='-'
    )
    return (humans_interactions_table_raw_data,)


@app.cell
def _(humans, humans_interactions_table_raw_data, pl):
    human_interacting_proteins_with_sequences = humans_interactions_table_raw_data.with_columns(
        sequence_A=pl.col("Official Symbol Interactor A").replace_strict(humans, default=None),
        sequence_B=pl.col("Official Symbol Interactor B").replace_strict(humans, default=None)
    ).select(
        ["Official Symbol Interactor A",
        "sequence_A",
        "Official Symbol Interactor B",
        "sequence_B",
        "Experimental System"]
    ).rename({"Official Symbol Interactor A": "Interactor_A", "Official Symbol Interactor B": "Interactor_B"})
    return (human_interacting_proteins_with_sequences,)


@app.cell
def _(human_interacting_proteins_with_sequences):
    human_interacting_proteins_with_sequences.write_csv(
        "Homo_sapien.csv"
    )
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
