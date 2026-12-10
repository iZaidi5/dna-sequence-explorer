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

# Optional smaller subsets (folders under json/pretraining_or_both_phases/).
# Loading one of these skips resolving the full 5.5 TB file list, so it starts faster.
SUBSETS = [
    "default (whole dataset)",
    "organelle",
    "promoters",
    "ncrna",
    "mrna",
    "mrna_splice_promoter",
    "imgvr_untagged",
    "gtdb_v220_imgpr",
    "metagenomes",
    "eukaryotic_genic_windows",
]
_SPLIT_FILE_KEY = {"train": "train", "validation": "valid", "test": "test"}

# Evo 2 preprocessed JSONL can contain phylogenetic tags such as |d__Bacteria;p__...|
_TAG_RE = re.compile(r"\|[^|]*\|")


@dataclass
class SeqStats:
    record: int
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
        length_bp=length,
        a=a, t=t, c=c, g=g,
        n_other=other,
        pct_a=pct(a, length), pct_t=pct(t, length),
        pct_c=pct(c, length), pct_g=pct(g, length),
        pct_n_other=pct(other, length),
        gc_content=pct(g + c, acgt),
        preview=seq[:preview_len] + ("…" if length > preview_len else ""),
    )


def load_stream(subset: str = SUBSETS[0], split: str = "train", token: Optional[str] = None):
    """Return a streaming IterableDataset. Nothing large is downloaded."""
    from datasets import load_dataset

    if split not in SPLITS:
        raise ValueError(f"split must be one of {SPLITS}")
    if subset == SUBSETS[0]:
        return load_dataset(DATASET_ID, split=split, streaming=True, token=token)
    key = _SPLIT_FILE_KEY[split]
    pattern = (f"hf://datasets/{DATASET_ID}/json/pretraining_or_both_phases/"
               f"{subset}/*{key}*.jsonl.gz")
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
    }
