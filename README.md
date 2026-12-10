# DNA Sequence Explorer

A small Streamlit app (plus a command-line version) that pulls a few records from the
[OpenGenome2](https://huggingface.co/datasets/arcinstitute/opengenome2) dataset on Hugging Face and
runs some basic stats on them. It uses streaming mode, so you don't have to download the dataset,
which is around 5.5 TB.

For each record you get:

- length in base pairs
- %A, %T, %C, %G, and %N (N plus any other ambiguous bases)
- GC content, calculated as (G+C) / (A+C+G+T) so the Ns don't throw it off
- the organism it came from (species when it's there), plus its domain and full lineage

The results show up as a table and a few charts, and you can download them as CSV or JSON.

## Getting started

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

streamlit run app.py
```

That opens the app at http://localhost:8501. Pick your settings in the sidebar and hit
**Stream & analyze**.

If you'd rather stay in the terminal:

```bash
python cli.py -n 10
python cli.py -n 5 --subset gtdb_v220_stitched --split test --csv out.csv --json out.json
```

If Hugging Face starts rate limiting you, set `HF_TOKEN` or paste a token into the sidebar.
You don't need one otherwise. The dataset is public.

## A few things to know about the data

The dataset has three splits (train, validation, test) and one column called `text`, which holds
the DNA string.

Only some of the files say what organism a sequence is from. Those files have a tag at the start of the
sequence, like `|D__ANIMALIA;P__CHORDATA;...;S__PHASCOLARCTOS CINEREUS|` (that one's a koala).
The app reads the tag for the organism and strips it out before counting bases. The subsets with tags are:

- `gtdb_v220_stitched` for bacteria and archaea
- `imgpr` for plasmids
- `ncbi_eukaryotic_genomes` for eukaryotes

Everything else shows the organism as Unknown.

Lowercase (soft-masked) bases are counted the same as uppercase.

The "default" subset covers the whole dataset. It works, but the first run can be slow because
`datasets` has to list every file before it streams anything. Picking a specific subset is a lot faster.

## What's in here

- `dna_core.py` handles the streaming and the math. The app and the CLI both use it.
- `app.py` is the Streamlit app.
- `cli.py` is the terminal version, with CSV/JSON export.
- `test_dna_core.py` has the tests. Run them with `python -m pytest -q`.
