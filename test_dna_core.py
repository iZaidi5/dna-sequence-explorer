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
