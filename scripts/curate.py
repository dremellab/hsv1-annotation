#!/usr/bin/env python3
"""Curation of the quantification annotation: drop artifact ORFs, truncate real truncated ORFs."""
from __future__ import annotations

import csv

from gtflib import format_attrs, parse_attrs

PREFIX = "KT899744delRR_"
ACTIONS = ("exclude", "truncate")


def read_curation(path: str) -> list[dict[str, str]]:
    """Rows of the curation TSV: gene, action, aa, reason, evidence. Gene may omit the prefix."""
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    for r in rows:
        if r["action"] not in ACTIONS:
            raise ValueError(f"unknown curation action {r['action']!r} for {r['gene']}")
        if r["action"] == "truncate" and not r["aa"].isdigit():
            raise ValueError(f"truncate needs the stop codon number in 'aa' for {r['gene']}")
        if not r["gene"].startswith(PREFIX):
            r["gene"] = PREFIX + r["gene"]
    return rows


def _gene(row: list[str]) -> str:
    return parse_attrs(row[8]).get("gene_id", "")


def _tag(row: list[str], extra: dict[str, str]) -> list[str]:
    a = parse_attrs(row[8])
    a.update(extra)
    return row[:8] + [format_attrs(a)]


def truncate_gene(rows: list[list[str]], gene: str, stop_aa: int, note: str) -> list[list[str]]:
    """End the CDS of `gene` at the premature stop codon number `stop_aa` (1-based).

    CDS keeps codons 1..stop_aa-1; the stop_codon rows are replaced by the premature stop
    (codon stop_aa); start codon, exons and transcripts are unchanged. The gene's rows get
    cds_status "truncated" and the note. Nothing is repaired.
    """
    out: list[list[str]] = []
    by_tx: dict[str, list[list[str]]] = {}
    for r in rows:
        if _gene(r) == gene and r[2] == "CDS":
            by_tx.setdefault(parse_attrs(r[8])["transcript_id"], []).append(r)
    if not by_tx:
        raise ValueError(f"no CDS rows for {gene}")
    new: dict[str, tuple[list[list[str]], list[list[str]]]] = {}
    for tid, cds in by_tx.items():
        strand = cds[0][6]
        segs = sorted(cds, key=lambda r: int(r[3]), reverse=(strand == "-"))
        pos: list[int] = []
        for s in segs:
            span = range(int(s[3]), int(s[4]) + 1)
            pos += list(reversed(span)) if strand == "-" else list(span)
        # the lifted CDS excludes its own stop codon, so codons run on into the stop rows
        stops = [r for r in rows if _gene(r) == gene and r[2] == "stop_codon"
                 and parse_attrs(r[8]).get("transcript_id") == tid]
        for s in stops:
            span = range(int(s[3]), int(s[4]) + 1)
            pos += list(reversed(span)) if strand == "-" else list(span)
        need = 3 * stop_aa
        if len(pos) < need:
            raise ValueError(f"{gene}/{tid}: CDS shorter than {stop_aa} codons")
        cds_pos, stop_pos = pos[:need - 3], pos[need - 3:need]

        def segments(p: list[int]) -> list[tuple[int, int]]:
            q = sorted(p)
            res, a = [], q[0]
            for x, y in zip(q, q[1:] + [None]):
                if y != x + 1:
                    res.append((a, x))
                    a = y
            return res

        tmpl, stmpl = cds[0], (stops[0] if stops else None)
        cds_rows, stop_rows, done = [], [], 0
        for s, e in sorted(segments(cds_pos), reverse=(strand == "-")):
            r = tmpl[:3] + [str(s), str(e)] + tmpl[5:7] + [str((3 - done % 3) % 3), tmpl[8]]
            cds_rows.append(r)
            done += e - s + 1
        for s, e in sorted(segments(stop_pos), reverse=(strand == "-")):
            base = stmpl or tmpl
            stop_rows.append(base[:2] + ["stop_codon", str(s), str(e)] + base[5:7]
                             + ["0", base[8]])
        new[tid] = (cds_rows, stop_rows)

    emitted: set[str] = set()
    tag = {"cds_status": "truncated", "truncation_note": note}
    for r in rows:
        if _gene(r) != gene:
            out.append(r)
            continue
        if r[2] == "CDS":
            tid = parse_attrs(r[8])["transcript_id"]
            if tid not in emitted:
                out.extend(_tag(x, tag) for x in new[tid][0])
                out.extend(_tag(x, tag) for x in new[tid][1])
                emitted.add(tid)
        elif r[2] == "stop_codon":
            continue
        elif r[2] == "gene":
            out.append(r)
        else:
            out.append(_tag(r, tag))
    return out
