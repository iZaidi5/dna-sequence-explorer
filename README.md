# 🧬 DNA Sequence Explorer

Streams a handful of records from [`arcinstitute/opengenome2`](https://huggingface.co/datasets/arcinstitute/opengenome2)
with the Hugging Face `datasets` library in **streaming mode** (nothing large is downloaded) and computes:

- Sequence length (bp)
- Nucleotide distribution: %A, %T, %C, %G, plus %N/other (ambiguous bases)
- GC content: (G+C) / (A+C+G+T), so N and other ambiguous symbols don't skew it
- **Organism**: species (or the most specific rank available), domain and full lineage, read from the record's Evo 2 phylogenetic tag

Results show up as a table and charts in a Streamlit web app, with CSV/JSON download. A CLI is included too.

## Dataset notes
- Default config, splits `train`, `validation`, `test`, one column: `text` (the DNA string). No login is needed (Apache-2.0, public).
- Some JSONL files include Evo 2 phylogenetic tags like `|D__ANIMALIA;P__CHORDATA;...;S__PHASCOLARCTOS CINEREUS|`.
  The app parses them to show the organism, then removes them before counting bases.
  Only the **tagged** subsets carry them: `gtdb_v220_stitched` (bacteria/archaea), `imgpr` (plasmids) and
  `ncbi_eukaryotic_genomes` (eukaryotes). Other subsets show the organism as Unknown.
  Lowercase (soft-masked) bases are upper-cased.
- The whole dataset is about 5.5 TB. With **Subset = default**, `datasets` first lists every file, which can take a while
  on the first run. Picking a named subset (for example `organelle` or `promoters`) streams one folder and starts faster.

## Run it
```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

# Web app (opens http://localhost:8501)
streamlit run app.py

# CLI
python cli.py -n 10                                # print summary table
python cli.py -n 5 --subset gtdb_v220_stitched --split test --csv out.csv --json out.json
```
Optional: set `HF_TOKEN` (or paste it in the sidebar) if you hit Hugging Face rate limits.

## Files
- `dna_core.py`: streaming and metric logic, shared by both front ends
- `app.py`: Streamlit app
- `cli.py`: terminal dashboard plus CSV/JSON export
- `test_dna_core.py`: unit tests (`python -m pytest -q`)
