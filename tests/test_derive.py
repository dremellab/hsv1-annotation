import csv
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from check_gtf import check
from gtflib import parse_attrs, read_fasta, read_gtf

P = "KT899744delRR_"
ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "sources" / "BK012101.1"
SCRIPT = ROOT / "scripts" / "derive_gtfs.py"
NAME = "KT899744delRR"


def row(feat, s, e, attrs, strand="+", frame="."):
    return ["KT899744", "Genbank", feat, str(s), str(e), ".", strand, frame, attrs]


def coding(name, s, e, strand="+", cds_check="ok"):
    g = P + name
    ga = f'gene_id "{g}"; gene_name "{name}";'
    ta = f'gene_id "{g}"; transcript_id "{g}_t"; gene_name "{name}"; cds_check "{cds_check}";'
    return [row("gene", s, e, ga, strand), row("transcript", s, e, ta, strand),
            row("exon", s, e, ta, strand), row("CDS", s, e, ta, strand, "0")]


def write_master(path):
    rows = []
    rows += coding("A", 100, 300)
    rows += coding("B", 400, 600)
    rows += coding("C", 150, 250, cds_check="stop_missing")  # embedded in A
    rows += coding("D", 200, 350, strand="-")                # opposite strand over A
    rows += [row("gene", 700, 800, f'gene_id "{P}N"; gene_name "N"; gene_biotype "noncoding";'),
             row("transcript", 700, 800, f'gene_id "{P}N"; transcript_id "{P}N_t";'),
             row("exon", 700, 800, f'gene_id "{P}N"; transcript_id "{P}N_t";')]
    mg = 'gene_id "hsv1-mir-M"; gene_name "hsv1-mir-M"; gene_biotype "miRNA";'
    rows.append(row("gene", 900, 970, mg))
    for tid, s, e, bt in (("hsv1-mir-M", 900, 970, "pre_miRNA"), ("hsv1-miR-M-5p", 905, 926, "miRNA"),
                          ("hsv1-miR-M-3p", 945, 966, "miRNA")):
        ta = f'gene_id "hsv1-mir-M"; transcript_id "{tid}"; transcript_biotype "{bt}";'
        rows += [row("transcript", s, e, ta), row("exon", s, e, ta)]
    rows += [row("TSS", 100, 100, f'gene_id "{P}A"; transcript_id "{P}A_t";'),
             row("TES", 300, 300, f'gene_id "{P}A"; transcript_id "{P}A_t";')]
    with open(path, "w") as fh:
        fh.write("#!annotation-version v9\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    return rows


@pytest.fixture
def out(tmp_path):
    m = tmp_path / "master.gtf"
    write_master(m)
    o = tmp_path / "out"
    subprocess.run([sys.executable, str(SCRIPT), "--master", str(m), "--outdir", str(o),
                    "--name", NAME], check=True, capture_output=True)
    return o


def tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_quant_excludes_embedded_noncoding_tss(out):
    text = (out / f"{NAME}.quantification.gtf").read_text()
    assert text.splitlines()[0] == "#!annotation-version v9"
    rows = read_gtf(str(out / f"{NAME}.quantification.gtf"))
    genes = {r[8].split('"')[1] for r in rows}
    assert genes == {P + "A", P + "B", P + "D"}
    assert not {r[2] for r in rows} & {"TSS", "TES"}
    assert "noncoding" not in text and "miRNA" not in text


def test_vis_equals_master(out, tmp_path):
    assert (out / f"{NAME}.visualization.gtf").read_text() == (tmp_path / "master.gtf").read_text()


def test_excluded_columns_and_values(out):
    path = out / f"{NAME}.excluded_CDSs.tsv"
    assert path.read_text().splitlines()[0].split("\t") == [
        "cds_id", "gene_name", "chrom", "start", "end", "strand", "cds_length",
        "containing_cds_id", "overlapping_bases", "unique_bases", "reason", "cds_check"]
    rows = tsv(path)
    assert rows == [{
        "cds_id": P + "C", "gene_name": "C", "chrom": "KT899744", "start": "150",
        "end": "250", "strand": "+", "cds_length": "101", "containing_cds_id": P + "A",
        "overlapping_bases": "101", "unique_bases": "0",
        "reason": "embedded_in_single_orf", "cds_check": "stop_missing"}]


def test_summary_arithmetic(out):
    s = {r["metric"]: int(r["value"]) for r in tsv(out / f"{NAME}.annotation_summary.tsv")}
    assert list(s) == ["total_cds", "non_overlapping", "partially_overlapping", "embedded",
                       "curated_excluded", "excluded", "retained", "retained_zero_unique",
                       "truncated", "mirna", "mirna_precursors", "mirna_unplaced", "tss", "tes"]
    assert s["total_cds"] == 4 and s["embedded"] == 1 and s["tss"] == 1 and s["tes"] == 1
    assert s["total_cds"] == (s["non_overlapping"] + s["partially_overlapping"]
                              + s["embedded"] + s["retained_zero_unique"] + s["curated_excluded"])
    assert s["excluded"] == s["embedded"] + s["curated_excluded"]
    assert s["retained"] == s["total_cds"] - s["excluded"]
    assert s["mirna"] == 2 and s["mirna_precursors"] == 1 and s["mirna_unplaced"] == 0


def test_overlaps_includes_opposite_strand(out):
    rows = tsv(out / f"{NAME}.CDS_overlaps.tsv")
    pairs = [(r["gene_a"], r["gene_b"]) for r in rows]
    assert pairs == sorted(pairs)
    d = [r for r in rows if r["gene_a"] == P + "A" and r["gene_b"] == P + "D"][0]
    assert d["same_strand"] == "no" and d["strand_a"] == "+" and d["strand_b"] == "-"
    assert d["overlap_bases"] == "101" and d["length_a"] == "201"
    ac = [r for r in rows if r["gene_a"] == P + "A" and r["gene_b"] == P + "C"][0]
    assert ac["same_strand"] == "yes" and ac["class_b"] == "embedded"
    assert not [r for r in rows if P + "B" in (r["gene_a"], r["gene_b"])]


@pytest.mark.skipif(not SRC.exists() or shutil.which("minimap2") is None,
                    reason="needs sources/BK012101.1 and minimap2 on PATH")
def test_real_derive(paf, tmp_path):
    tgt = ROOT / "sources" / "KT899744delRR" / "KT899744delRR.fa"
    lifted, master = tmp_path / "lift.gtf", tmp_path / "master.gtf"
    subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "lift_bk012101.py"),
         "--gff", str(SRC / "BK012101.1.gff3"), "--src-fa", str(SRC / "BK012101.1.fa"),
         "--tgt-fa", str(tgt), "--paf", str(paf), "--out-gtf", str(lifted),
         "--report", str(tmp_path / "rep.tsv"), "--date", "2026.11.10",
         "--keep-noncoding"], check=True, capture_output=True)
    subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "build_master.py"), "--in-gtf", str(lifted),
         "--out-gtf", str(master), "--version", "v0", "--fasta", str(tgt)], check=True, capture_output=True)
    names = {parse_attrs(r[8])["gene_id"] for r in read_gtf(str(master)) if r[2] in ("TSS", "TES")}
    assert not names & {P + "TSS_1p", P + "TSS_135161m", P + "TES_135161p"}
    o = tmp_path / "out"
    subprocess.run([sys.executable, str(SCRIPT), "--master", str(master), "--outdir", str(o),
                    "--name", NAME], check=True, capture_output=True)
    s = {r["metric"]: int(r["value"]) for r in tsv(o / f"{NAME}.annotation_summary.tsv")}
    assert (s["total_cds"], s["embedded"], s["excluded"], s["retained"],
            s["retained_zero_unique"]) == (258, 40, 40, 218, 0)
    assert s["curated_excluded"] == 0 and s["truncated"] == 0
    assert s["tss"] > 0 and s["tes"] > 0
    genome = read_fasta(str(tgt))
    for kind in ("quantification", "visualization"):
        assert check(read_gtf(str(o / f"{NAME}.{kind}.gtf")), genome) == []


def test_mirna_unplaced_from_report(tmp_path):
    m = tmp_path / "master.gtf"
    write_master(m)
    rep = tmp_path / "rep.tsv"
    rep.write_text("name\tmirbase_id\ttype\tchrom\tstart\tend\tstrand\tplacement\t"
                   "identity_pct\taln_length\tflags\n"
                   "a\tMI1\tprecursor\tNA\tNA\tNA\tNA\tunplaced\tNA\tNA\tin_deleted_region\n"
                   "b\tMI2\tprecursor\tK\t1\t5\t+\texact_target\t100.0\t5\tnone\n")
    o = tmp_path / "out"
    subprocess.run([sys.executable, str(SCRIPT), "--master", str(m), "--outdir", str(o),
                    "--name", NAME, "--mirna-report", str(rep)], check=True, capture_output=True)
    s = {r["metric"]: int(r["value"]) for r in tsv(o / f"{NAME}.annotation_summary.tsv")}
    assert s["mirna_unplaced"] == 1


def curated_master(path):
    """A has C embedded; E (+ strand) has an internal stop at codon 4; X hosts Y."""
    rows = write_master(path)
    rows += coding("X", 1000, 1100)
    rows += coding("Y", 1010, 1040)  # embedded in X
    ea = f'gene_id "{P}E"; transcript_id "{P}E_t"; gene_name "E";'
    rows += [row("gene", 2000, 2100, f'gene_id "{P}E"; gene_name "E";'),
             row("transcript", 2000, 2100, ea), row("exon", 2000, 2100, ea),
             row("CDS", 2000, 2096, ea, "+", "0"), row("start_codon", 2000, 2002, ea, "+", "0"),
             row("stop_codon", 2097, 2099, ea, "+", "0")]
    with open(path, "w") as fh:
        fh.write("#!annotation-version v9\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")


def test_curation_exclude_and_truncate(tmp_path):
    m, cur, o = tmp_path / "master.gtf", tmp_path / "cur.tsv", tmp_path / "out"
    curated_master(m)
    cur.write_text("gene\taction\taa\treason\tevidence\n"
                   "X\texclude\t\tartifact\tnote\n"
                   "E\ttruncate\t4\tkos_stop\tnote\n")
    subprocess.run([sys.executable, str(SCRIPT), "--master", str(m), "--outdir", str(o),
                    "--name", NAME, "--curation", str(cur)], check=True, capture_output=True)
    q = read_gtf(str(o / f"{NAME}.quantification.gtf"))
    genes = {parse_attrs(r[8])["gene_id"] for r in q}
    assert P + "X" not in genes and P + "Y" in genes  # Y no longer hidden by its dropped host
    e = {r[2]: r for r in q if parse_attrs(r[8]).get("gene_id") == P + "E" and r[2] != "exon"}
    assert (e["CDS"][3], e["CDS"][4]) == ("2000", "2008")
    assert (e["stop_codon"][3], e["stop_codon"][4]) == ("2009", "2011")
    assert (e["start_codon"][3], e["start_codon"][4]) == ("2000", "2002")
    assert parse_attrs(e["CDS"][8])["cds_status"] == "truncated"
    # the visualization GTF keeps both
    vis = (o / f"{NAME}.visualization.gtf").read_text()
    assert P + "X" in vis and "truncated" not in vis
    ex = {r["cds_id"]: r for r in tsv(o / f"{NAME}.excluded_CDSs.tsv")}
    assert ex[P + "X"]["reason"] == "artifact" and ex[P + "X"]["containing_cds_id"] == ""
    assert ex[P + "X"]["unique_bases"] == "70"  # 101 minus the 31 bases shared with Y
    assert P + "Y" not in ex
    s = {r["metric"]: int(r["value"]) for r in tsv(o / f"{NAME}.annotation_summary.tsv")}
    assert s["curated_excluded"] == 1 and s["truncated"] == 1 and s["total_cds"] == 7
    assert s["total_cds"] == (s["non_overlapping"] + s["partially_overlapping"] + s["embedded"]
                              + s["retained_zero_unique"] + s["curated_excluded"])
    assert s["excluded"] == s["embedded"] + s["curated_excluded"]


def test_curation_unknown_gene_fails(tmp_path):
    m, cur = tmp_path / "master.gtf", tmp_path / "cur.tsv"
    write_master(m)
    cur.write_text("gene\taction\taa\treason\tevidence\nNOPE\texclude\t\tx\ty\n")
    r = subprocess.run([sys.executable, str(SCRIPT), "--master", str(m), "--outdir", str(tmp_path / "o"),
                        "--name", NAME, "--curation", str(cur)], capture_output=True, text=True)
    assert r.returncode != 0 and "NOPE" in r.stderr
