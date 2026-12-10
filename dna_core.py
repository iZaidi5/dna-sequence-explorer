"""Core logic: stream records from arcinstitute/opengenome2 and compute DNA metrics."""
from __future__ import annotations

import re
import time
from dataclasses import dataclass, asdict
from itertools import islice
from typing import Iterator, Optional

DATASET_ID = "arcinstitute/opengenome2"

# The default config exposes three splits with a single "text" column.
SPLITS = ["train", "validation", "test"]

# Optional smaller subsets: name -> folder in the repo. Loading one skips resolving the
# full 5.5 TB file list, so it starts faster. Only the "tagged" ones carry organism tags.
_P = "json/pretraining_or_both_phases"
_M = "json/midtraining_specific"
SUBSET_PATHS = {
    "default (whole dataset)": None,
    "gtdb_v220_stitched (tagged: bacteria/archaea)": f"{_M}/gtdb_v220_stitched",
    "imgpr (tagged: plasmids)": f"{_M}/imgpr",
    "ncbi_eukaryotic_genomes (tagged: eukaryotes)": f"{_M}/ncbi_eukaryotic_genomes",
    "organelle": f"{_P}/organelle",
    "promoters": f"{_P}/promoters",
    "ncrna": f"{_P}/ncrna",
    "mrna": f"{_P}/mrna",
    "mrna_splice_promoter": f"{_P}/mrna_splice_promoter",
    "imgvr_untagged": f"{_P}/imgvr_untagged",
    "gtdb_v220_imgpr": f"{_P}/gtdb_v220_imgpr",
    "metagenomes": f"{_P}/metagenomes",
    "eukaryotic_genic_windows": f"{_P}/eukaryotic_genic_windows",
}
SUBSETS = list(SUBSET_PATHS)
_SPLIT_FILE_KEY = {"train": "train", "validation": "valid", "test": "test"}

# Taxonomy ranks used in Evo 2 phylogenetic tags, e.g.
# |D__ANIMALIA;P__CHORDATA;C__MAMMALIA;O__...;F__...;G__PHASCOLARCTOS;S__PHASCOLARCTOS CINEREUS|
RANKS = {"D": "domain", "K": "kingdom", "P": "phylum", "C": "class", "O": "order",
         "F": "family", "G": "genus", "S": "species"}
_RANK_ORDER = ["species", "genus", "family", "order", "class", "phylum", "kingdom", "domain"]

# Evo 2 preprocessed JSONL can contain phylogenetic tags such as |d__Bacteria;p__...|
_TAG_RE = re.compile(r"\|[^|]*\|")


@dataclass
class SeqStats:
    record: int
    organism: str           # most specific taxon from the tag, or "Unknown"
    organism_rank: str      # rank of that taxon (species, genus, ...)
    domain: str
    lineage: str            # readable lineage, e.g. "Animalia > Chordata > ... "
    length_bp: int          # nucleotide characters after removing tags/whitespace
    a: int
    t: int
    c: int
    g: int
    n_other: int            # N and any other non-ACGT symbol (IUPAC codes, etc.)
    pct_a: float
    pct_t: float
    pct_c: float
    pct_g: float
    pct_n_other: float
    gc_content: float       # (G+C) / (A+C+G+T), i.e. ambiguous bases excluded
    preview: str

    def as_dict(self) -> dict:
        return asdict(self)


def _pretty(name: str) -> str:
    name = name.strip().replace("_", " ")
    return name[:1].upper() + name[1:].lower() if name else ""


def parse_taxonomy(raw: str) -> dict:
    """Read the first Evo 2 phylogenetic tag in a record. Returns organism/rank/domain/lineage."""
    unknown = {"organism": "Unknown", "organism_rank": "", "domain": "Unknown", "lineage": ""}
    for m in _TAG_RE.finditer(raw or ""):
        ranks = {}
        for part in m.group(0).strip("|").split(";"):
            if "__" not in part:
                continue
            key, _, val = part.partition("__")
            rank = RANKS.get(key.strip().upper())
            if rank and val.strip():
                ranks[rank] = _pretty(val)
        if not ranks:
            continue
        rank = next(r for r in _RANK_ORDER if r in ranks)
        lineage = " > ".join(ranks[r] for r in reversed(_RANK_ORDER) if r in ranks)
        return {"organism": ranks[rank], "organism_rank": rank,
                "domain": ranks.get("domain", ranks.get("kingdom", "Unknown")),
                "lineage": lineage}
    return unknown


def clean_sequence(raw: str) -> str:
    """Strip phylogenetic tags, whitespace and non-letters; upper-case soft-masked bases."""
    s = _TAG_RE.sub("", raw or "")
    s = re.sub(r"[^A-Za-z]", "", s)
    return s.upper()


def analyze_sequence(raw: str, record: int = 0, preview_len: int = 60) -> SeqStats:
    seq = clean_sequence(raw)
    length = len(seq)
    a, t, c, g = (seq.count(b) for b in "ATCG")
    acgt = a + t + c + g
    other = length - acgt

    def pct(x: int, d: int) -> float:
        return round(100.0 * x / d, 3) if d else 0.0

    return SeqStats(
        record=record,
        **parse_taxonomy(raw),
        length_bp=length,
        a=a, t=t, c=c, g=g,
        n_other=other,
        pct_a=pct(a, length), pct_t=pct(t, length),
        pct_c=pct(c, length), pct_g=pct(g, length),
        pct_n_other=pct(other, length),
        gc_content=pct(g + c, acgt),
        preview=seq[:preview_len] + ("…" if length > preview_len else ""),
    )


def resolve_subset(name: str) -> str:
    """Accept a full subset name or its short form (first word), e.g. "gtdb_v220_stitched"."""
    if name in SUBSET_PATHS:
        return name
    for full in SUBSET_PATHS:
        if full.split()[0] == name:
            return full
    raise ValueError(f"unknown subset {name!r}; choose from {[k.split()[0] for k in SUBSETS]}")


def load_stream(subset: str = SUBSETS[0], split: str = "train", token: Optional[str] = None):
    """Return a streaming IterableDataset. Nothing large is downloaded."""
    from datasets import load_dataset

    if split not in SPLITS:
        raise ValueError(f"split must be one of {SPLITS}")
    folder = SUBSET_PATHS[resolve_subset(subset)]
    if folder is None:
        return load_dataset(DATASET_ID, split=split, streaming=True, token=token)
    key = _SPLIT_FILE_KEY[split]
    pattern = f"hf://datasets/{DATASET_ID}/{folder}/*{key}*.jsonl.gz"
    return load_dataset("json", data_files={split: pattern}, split=split,
                        streaming=True, token=token)


def iter_texts(ds, field: str = "text") -> Iterator[str]:
    for row in ds:
        if field in row:
            yield row[field]
        else:  # fall back to the first string column
            yield next((v for v in row.values() if isinstance(v, str)), "")


def analyze_stream(texts, n: int = 10, skip: int = 0) -> list[SeqStats]:
    return [analyze_sequence(t, record=skip + i + 1)
            for i, t in enumerate(islice(texts, skip, skip + n))]


def run(n: int = 10, subset: str = SUBSETS[0], split: str = "train",
        skip: int = 0, token: Optional[str] = None) -> tuple[list[SeqStats], float]:
    t0 = time.time()
    ds = load_stream(subset, split, token)
    stats = analyze_stream(iter_texts(ds), n=n, skip=skip)
    return stats, time.time() - t0


def summarize(stats: list[SeqStats]) -> dict:
    tot = sum(s.length_bp for s in stats)
    acgt = sum(s.a + s.t + s.c + s.g for s in stats)
    gc = sum(s.g + s.c for s in stats)
    return {
        "records": len(stats),
        "total_bp": tot,
        "mean_length_bp": round(tot / len(stats), 1) if stats else 0,
        "overall_gc_content": round(100 * gc / acgt, 3) if acgt else 0.0,
        "total_n_other": sum(s.n_other for s in stats),
        "organisms_identified": sum(s.organism != "Unknown" for s in stats),
    }
