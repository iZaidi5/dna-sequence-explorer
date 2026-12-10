from dna_core import analyze_sequence, analyze_stream, clean_sequence, summarize


def test_basic_counts():
    s = analyze_sequence("AATTGGCC")
    assert s.length_bp == 8 and s.gc_content == 50.0 and s.pct_a == 25.0


def test_n_and_lowercase_and_tags():
    assert clean_sequence("|d__Bacteria;p__X|acgtN\nNN") == "ACGTNNN"
    s = analyze_sequence("GGGGNNNN")
    assert s.n_other == 4 and s.gc_content == 100.0 and s.pct_g == 50.0


def test_empty():
    s = analyze_sequence("")
    assert s.length_bp == 0 and s.gc_content == 0.0


def test_stream_and_summary():
    stats = analyze_stream(iter(["AT", "GC", "ATGC", "GG"]), n=2, skip=1)
    assert [s.record for s in stats] == [2, 3]
    assert summarize(stats)["overall_gc_content"] == round(100 * 4 / 6, 3)


def test_taxonomy_species_tag():
    from dna_core import parse_taxonomy
    tag = ("|D__ANIMALIA;P__CHORDATA;C__MAMMALIA;O__DIPROTODONTIA;F__PHASCOLARCTIDAE;"
           "G__PHASCOLARCTOS;S__PHASCOLARCTOS CINEREUS|")
    s = analyze_sequence(tag + "ACGT")
    assert s.organism == "Phascolarctos cinereus" and s.organism_rank == "species"
    assert s.domain == "Animalia" and s.lineage.startswith("Animalia > Chordata > Mammalia")
    assert s.length_bp == 4  # tag is not counted as sequence
    t = parse_taxonomy("|d__Bacteria;p__Pseudomonadota;g__Escherichia|ACGT")
    assert t["organism"] == "Escherichia" and t["organism_rank"] == "genus"


def test_taxonomy_missing():
    s = analyze_sequence("ACGTACGT")
    assert s.organism == "Unknown" and s.domain == "Unknown" and s.lineage == ""


def test_resolve_subset():
    from dna_core import resolve_subset, SUBSETS
    assert resolve_subset("gtdb_v220_stitched").startswith("gtdb_v220_stitched")
    assert resolve_subset("default") == SUBSETS[0]
