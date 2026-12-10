"""Streamlit app: streamlit run app.py"""
import inspect
import json
import os

import altair as alt
import pandas as pd
import streamlit as st

from dna_core import SPLITS, SUBSETS, run, summarize

def stretch(fn, *args, **kwargs):
    """Full-width element on both new (width="stretch") and older (use_container_width) Streamlit."""
    width = inspect.signature(fn).parameters.get("width")
    # Newer Streamlit types this parameter as `Width` and accepts "stretch".
    if width is not None and "Width" in str(width.annotation):
        kwargs["width"] = "stretch"
    else:
        kwargs["use_container_width"] = True
    return fn(*args, **kwargs)


st.set_page_config(page_title="DNA Sequence Explorer", page_icon="🧬", layout="wide")
st.title("🧬 DNA Sequence Explorer")
st.caption("Streams records from arcinstitute/opengenome2 on Hugging Face (no full download) "
           "and computes length, nucleotide distribution and GC content.")

with st.sidebar:
    st.header("Settings")
    n = st.slider("Number of records", 1, 50, 10)
    split = st.selectbox("Split", SPLITS, index=0)
    subset = st.selectbox("Subset", SUBSETS, index=1,
                          help="A named subset starts faster than the whole dataset. "
                               "Only the 'tagged' subsets say which organism a sequence is from.")
    skip = st.number_input("Skip first N records", 0, 100000, 0, step=10)
    token = st.text_input("HF token (optional)", value=os.getenv("HF_TOKEN", ""), type="password")
    go = stretch(st.button, "Stream & analyze", type="primary")


@st.cache_data(show_spinner=False, ttl=3600)
def fetch(n, subset, split, skip, token):
    stats, secs = run(n, subset, split, skip, token or None)
    return [s.as_dict() for s in stats], summarize(stats), secs


if go:
    try:
        with st.spinner("Streaming records from Hugging Face…"):
            rows, summary, secs = fetch(n, subset, split, int(skip), token)
        st.session_state["result"] = (rows, summary, secs)
    except Exception as e:  # network, auth or schema problems
        st.error(f"Could not stream the dataset: {e}")

if "result" not in st.session_state:
    st.info("Pick settings in the sidebar and press **Stream & analyze**.")
    st.stop()

rows, summary, secs = st.session_state["result"]
if not rows:
    st.warning("No records returned for this selection.")
    st.stop()
df = pd.DataFrame(rows)
for col, default in [("organism", "Unknown"), ("domain", "Unknown"), ("lineage", ""), ("organism_rank", "")]:
    if col not in df:  # results cached by an older version of the app
        df[col] = default
df["label"] = df.apply(lambda r: f"#{r['record']} {r['organism']}"[:40], axis=1)

c1, c2, c3, c4, c5 = st.columns(5)
c1.metric("Records", summary["records"])
c2.metric("Total bp", f"{summary['total_bp']:,}")
c3.metric("Mean length (bp)", f"{summary['mean_length_bp']:,.0f}")
c4.metric("Overall GC %", f"{summary['overall_gc_content']:.2f}")
known = df[df["organism"] != "Unknown"]
c5.metric("Organisms identified", f"{len(known)}/{len(df)}")
st.caption(f"Fetched in {secs:.1f}s. GC % excludes N/ambiguous bases; base % are of total length.")

if known.empty:
    st.info("These records carry no organism tag, so the organism shows as Unknown. "
            "Pick a **tagged** subset (gtdb_v220_stitched, imgpr or ncbi_eukaryotic_genomes) to see organisms.")
else:
    st.subheader("Organisms")
    o1, o2 = st.columns(2)
    with o1:
        counts = df.groupby(["organism", "domain"]).size().reset_index(name="records")
        stretch(st.altair_chart, alt.Chart(counts).mark_bar().encode(
            y=alt.Y("organism:N", sort="-x", title=None), x=alt.X("records:Q", title="Records"),
            color=alt.Color("domain:N", title="Domain"),
            tooltip=["organism", "domain", "records"]))
    with o2:
        st.dataframe(known[["record", "organism", "organism_rank", "lineage"]], hide_index=True)

st.subheader("Per-record metrics")
show = df[["record", "organism", "domain", "length_bp", "pct_a", "pct_t", "pct_c", "pct_g", "pct_n_other",
           "gc_content", "lineage", "preview"]]
stretch(st.dataframe, show, hide_index=True,
             column_config={"gc_content": st.column_config.ProgressColumn(
                 "GC %", min_value=0, max_value=100, format="%.2f")})

left, right = st.columns(2)
with left:
    st.subheader("Nucleotide composition")
    comp = df.melt(id_vars=["record", "label"], value_vars=["pct_a", "pct_t", "pct_c", "pct_g", "pct_n_other"],
                   var_name="base", value_name="percent")
    comp["base"] = comp["base"].str.replace("pct_", "").str.upper().replace({"N_OTHER": "N/other"})
    stretch(st.altair_chart, alt.Chart(comp).mark_bar().encode(
        x=alt.X("label:N", title="Record", sort=None, axis=alt.Axis(labelAngle=-40)),
        y=alt.Y("percent:Q", title="% of sequence", stack="normalize"),
        color=alt.Color("base:N", sort=["A", "T", "C", "G", "N/other"]),
        tooltip=["label", "base", alt.Tooltip("percent:Q", format=".2f")],
    ))
with right:
    st.subheader("GC content by record")
    stretch(st.altair_chart, alt.Chart(df).mark_bar().encode(
        x=alt.X("label:N", title="Record", sort=None, axis=alt.Axis(labelAngle=-40)),
        y=alt.Y("gc_content:Q", title="GC %", scale=alt.Scale(domain=[0, 100])),
        tooltip=["label", "lineage", "length_bp", alt.Tooltip("gc_content:Q", format=".2f")],
    ) + alt.Chart(pd.DataFrame({"y": [50]})).mark_rule(strokeDash=[4, 4]).encode(y="y"),
    )

st.subheader("Sequence length (bp)")
stretch(st.altair_chart, alt.Chart(df).mark_bar().encode(
    x=alt.X("label:N", title="Record", sort=None, axis=alt.Axis(labelAngle=-40)), y=alt.Y("length_bp:Q", title="Length (bp)"),
    tooltip=["label", "lineage", "length_bp"]))

d1, d2 = st.columns(2)
stretch(d1.download_button, "Download CSV", df.to_csv(index=False), "dna_stats.csv", "text/csv")
stretch(d2.download_button, "Download JSON", json.dumps({"summary": summary, "records": rows}, indent=2),
                   "dna_stats.json", "application/json")
