#!/usr/bin/env python2.7
# -*- coding: utf-8 -*-
"""
Convert an ACEseq result table (<id>_most_important_info<ploidy>_<tcc>[.roundPloidy<n>].txt) to VCF 4.3.

Written for nf-aceseq following nf-sophia's sophia2vcf.py (same contig handling, column -> INFO
encoding and row check). Runs with Python 2.7 and 3; only the standard library is used.

Input
  '#key:value' lines before the table (tcc, ploidy, roundPloidy, fullPloidy, quality, assumed sex)
  are written to the VCF header as ##ACESEQ_<key>=<value>. The table header starts with
  '#chromosome'; columns used: chromosome, start, end, TCN, CNA.type (the others are kept in INFO).
Representation (one record per segment, every input row is kept)
  CNA.type contains          ALT     SVTYPE  GT    FILTER
  HomoDel                    <DEL>   DEL     1/1   PASS
  DEL                        <DEL>   DEL     0/1   PASS
  DUP or AMP                 <DUP>   DUP     0/1   PASS
  TCNneutral                 .       -       0/0   PASS
  nothing, TCN known         .       -       ./.   SUB     (TCN between copy number states)
  nothing, TCN NA            .       -       ./.   NOCALL  (no copy number estimate)
  'LOH' in CNA.type sets the INFO flag LOH (e.g. DEL;LOH, copy-neutral TCNneutral;LOH).
  FORMAT/CN is the rounded TCN ('.' if NA).
Coordinates
  ACEseq segments are 1-based and inclusive: POS = start (first base of the segment, as GATK gCNV
  writes it, not the padding base before it), END = end, SVLEN = +/-(end - start + 1) for DEL/DUP.
  REF is the reference base at POS (from an indexed FASTA if given, otherwise 'N').
Assemblies
  ACEseq writes chromosomes as 1..22, X, Y (also for hg38). Contig names and order are taken from the
  genome file; if it uses the other naming style ('1' vs 'chr1', '23' vs 'X'), the name from the
  genome file is written. Contig lengths come from the FASTA index if given, since chrom_sizes may hold
  shorter (ACGT-only) lengths and tools such as truvari drop a record ending at the contig's end.
  A chromosome missing from the genome file is added to the header (named and sized as in the FASTA
  index if it is there) and reported on stderr.
Every column of the input is kept: each row's values are written to INFO under the column name
(e.g. TCN, CNA.type, genotype, dhEst), percent-encoded as in VCF 4.3 where needed
(%3B ;  %3D =  %2C ,  %25 %  %20 space ...); 'NA', '.' or empty become '.'.
A segment with end < start (ACEseq rounds start up and end down) is written as 1 bp (END = POS)
with a warning; its original values stay in INFO. A row with a column count different from the
header, or without a numeric start/end, stops the script with its line number (a malformed table is not guessed at). The number of VCF records is
checked against the number of input rows at the end.
"""
from __future__ import print_function, unicode_literals

import argparse
import io
import math
import re
import sys

REQUIRED = ["chromosome", "start", "end", "TCN", "CNA.type"]
MISSING = ("", ".", "NA", "NaN", "nan")


class Fasta(object):
    """Minimal random access to an indexed (samtools faidx) FASTA, standard library only."""
    def __init__(self, fasta, fai):
        self.handle = open(fasta, "rb")
        self.index = {}
        with io.open(fai, encoding="utf-8") as f:
            for line in f:
                name, length, offset, line_bases, line_bytes = line.rstrip("\n").split("\t")[:5]
                self.index[name] = (int(length), int(offset), int(line_bases), int(line_bytes))

    def base(self, chrom, pos1):
        """Base at 1-based position pos1, or 'N' if unknown."""
        chrom = resolve(chrom, self.index)
        if chrom is None:
            return "N"
        length, offset, line_bases, line_bytes = self.index[chrom]
        if not 1 <= pos1 <= length:
            return "N"
        i = pos1 - 1
        self.handle.seek(offset + (i // line_bases) * line_bytes + i % line_bases)
        b = self.handle.read(1).decode("ascii", "replace").upper()
        return b if b in "ACGTN" else "N"


def read_contigs(genome_file):
    contigs = []
    with io.open(genome_file, encoding="utf-8") as f:
        for line in f:
            if line.strip():
                name, length = line.rstrip("\n").split("\t")[:2]
                contigs.append((name, int(length)))
    return contigs


def aliases(chrom):
    """Names the same contig may have in the other naming style ('1'/'chr1', 'MT'/'chrM', '23'/'X', '24'/'Y')."""
    bare = chrom[3:] if chrom.startswith("chr") else chrom
    bare = {"23": "X", "24": "Y"}.get(bare, bare)
    if bare in ("MT", "M"):
        names = ["MT", "chrM", "chrMT", "M"]
    else:
        names = [bare, "chr" + bare]
    return [chrom] + [n for n in names if n != chrom]


def resolve(chrom, known):
    """First name of chrom (as given, or in the other naming style) present in known, else None."""
    for name in aliases(chrom):
        if name in known:
            return name
    return None


INFO_KEY = re.compile(r"^[A-Za-z_][0-9A-Za-z_.]*$")
RESERVED = {"SVTYPE", "END", "SVLEN", "LOH"}


def encode(value):
    """VCF 4.3 percent-encoding of characters that are not allowed in an INFO value."""
    if value in MISSING:
        return "."
    out = []
    for ch in value:
        if ch in "%;=," or not 32 < ord(ch) < 127:
            out.extend("%{:02X}".format(b) for b in bytearray(ch.encode("utf-8")))
        else:
            out.append(ch)
    return "".join(out)


def info_keys(columns):
    """INFO key for every input column: the column name, made valid and unique."""
    keys, seen = [], set()
    for col in columns:
        key = re.sub(r"[^0-9A-Za-z_.]", "_", col)
        if not INFO_KEY.match(key):
            key = "_" + key
        if key.upper() in RESERVED:
            key = "ACESEQ_" + key
        base, n = key, 2
        while key in seen:
            key, n = "{}_{}".format(base, n), n + 1
        seen.add(key)
        keys.append(key)
    return keys


def to_float(value):
    try:
        x = float(value)
    except ValueError:
        return None
    return None if x != x else x                       # NaN -> None


def round_half_even(x):
    """Round to the nearest integer, ties to even (as R's round() and Python 3; Python 2 rounds ties up)."""
    f = math.floor(x)
    d = x - f
    return int(f + 1 if d > 0.5 or (d == 0.5 and f % 2 == 1) else f)


def classify(cna_type, tcn):
    """(ALT, SVTYPE, GT, FILTER, LOH) of a segment from ACEseq's CNA.type and TCN."""
    types = set() if cna_type in MISSING else set(cna_type.split(";"))
    loh = "LOH" in types
    if "HomoDel" in types:
        return "<DEL>", "DEL", "1/1", "PASS", loh
    if "DEL" in types:
        return "<DEL>", "DEL", "0/1", "PASS", loh
    if "DUP" in types or "AMP" in types:
        return "<DUP>", "DUP", "0/1", "PASS", loh
    if "TCNneutral" in types:
        return ".", None, "0/0", "PASS", loh
    return ".", None, "./.", "SUB" if tcn is not None else "NOCALL", loh


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-i", "--input", required=True, help="ACEseq *_most_important_info*.txt table")
    ap.add_argument("-o", "--output", required=True, help="output VCF")
    ap.add_argument("-g", "--genome", required=True, help="chromosome sizes (name<TAB>length); defines contig order")
    ap.add_argument("-s", "--sample", required=True, help="sample name for the genotype column")
    ap.add_argument("-f", "--fasta", help="reference FASTA for REF bases (needs FASTA.fai)")
    ap.add_argument("--fai", help="FASTA index (default: FASTA.fai)")
    args = ap.parse_args()

    contigs = read_contigs(args.genome)
    fasta = Fasta(args.fasta, args.fai or args.fasta + ".fai") if args.fasta else None
    if fasta:                                          # header lengths from the reference (chrom_sizes may be shorter)
        contigs = [(name, fasta.index[name][0] if name in fasta.index else length) for name, length in contigs]
    rank = dict((name, i) for i, (name, _) in enumerate(contigs))

    records, meta, header, keys, n_rows, n_short, added = [], [], None, [], 0, 0, []

    def contig(chrom):
        name = resolve(chrom, rank)
        if name is None:                               # keep it: add the contig to the header
            fai_name = resolve(chrom, fasta.index) if fasta else None
            name = fai_name or chrom                   # named as in the FASTA if it has the contig
            rank[name] = len(contigs)
            contigs.append((name, fasta.index[fai_name][0] if fai_name else None))
            added.append(name)
        return name

    with io.open(args.input, encoding="utf-8") as f:
        for line_no, line in enumerate(f, 1):
            line = line.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("#"):
                text = line.lstrip("#")
                if text.startswith("chromosome\t"):
                    header = text.split("\t")
                    keys = info_keys(header)
                    missing = [c for c in REQUIRED if c not in header]
                    if missing:
                        sys.exit("ERROR: input is missing columns: " + ", ".join(missing))
                elif ":" in text and header is None:
                    key, value = text.split(":", 1)
                    meta.append((re.sub(r"[^0-9A-Za-z_]", "_", key.strip()), value.strip()))
                continue
            if header is None:
                sys.exit("ERROR: no '#chromosome ...' header line before the first record")
            fields = line.split("\t")
            if len(fields) != len(header):
                sys.exit("ERROR: line {} has {} columns, header has {}; the input table is malformed".format(
                    line_no, len(fields), len(header)))
            row = dict(zip(header, fields))
            n_rows += 1

            try:
                start, end = int(row["start"]), int(row["end"])
            except ValueError:
                sys.exit("ERROR: line {}: start/end are not integers ({} / {})".format(line_no, row["start"], row["end"]))
            if start < 1:
                sys.exit("ERROR: line {}: invalid segment start {}:{}".format(line_no, row["chromosome"], start))
            if end < start:                            # degenerate segment (ACEseq rounds start up, end down)
                print("WARNING: line {}: segment {}:{}-{} ends before it starts, written as 1 bp (END={})".format(
                    line_no, row["chromosome"], start, end, start), file=sys.stderr)
                end = start
                n_short += 1

            c = contig(row["chromosome"])
            tcn = to_float(row["TCN"])
            alt, svtype, gt, filt, loh = classify(row["CNA.type"], tcn)
            cn = str(round_half_even(tcn)) if tcn is not None else "."
            ref = fasta.base(c, start) if fasta else "N"
            seg_id = "ACESEQ_{}_{}".format(args.sample, n_rows)

            info = []
            if svtype:
                svlen = end - start + 1
                info += ["SVTYPE=" + svtype, "SVLEN={}".format(-svlen if svtype == "DEL" else svlen)]
            info.append("END={}".format(end))
            if loh:
                info.append("LOH")
            info += ["{}={}".format(k, encode(v)) for k, v in zip(keys, fields)]   # every input column
            records.append((rank[c], start, [c, str(start), seg_id, ref, alt, ".", filt, ";".join(info), "GT:CN", gt + ":" + cn]))

    if header is None:
        sys.exit("ERROR: no '#chromosome ...' header line in the input")
    records.sort(key=lambda r: (r[0], r[1], r[2][2]))

    with io.open(args.output, "w", encoding="utf-8") as out:
        out.write("##fileformat=VCFv4.3\n")
        out.write("##source=nf-aceseq aceseq2vcf.py (input: {})\n".format(args.input.split("/")[-1]))
        if args.fasta:
            out.write("##reference=file://{}\n".format(args.fasta))
        for key, value in meta:
            out.write("##ACESEQ_{}={}\n".format(key, value))
        for name, length in contigs:
            out.write("##contig=<ID={},length={}>\n".format(name, length) if length is not None else "##contig=<ID={}>\n".format(name))
        out.write('##ALT=<ID=DEL,Description="Deletion (ACEseq CNA.type DEL or HomoDel)">\n'
                  '##ALT=<ID=DUP,Description="Duplication (ACEseq CNA.type DUP or AMP)">\n'
                  '##FILTER=<ID=PASS,Description="All filters passed">\n'
                  '##FILTER=<ID=SUB,Description="No CNA.type: total copy number between copy number states (subclonal or ambiguous)">\n'
                  '##FILTER=<ID=NOCALL,Description="No CNA.type: no total copy number estimate (TCN is NA)">\n'
                  '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">\n'
                  '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the segment">\n'
                  '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length of the segment (negative for deletions)">\n'
                  '##INFO=<ID=LOH,Number=0,Type=Flag,Description="Loss of heterozygosity (LOH in ACEseq CNA.type)">\n')
        for col, key in zip(header, keys):
            out.write('##INFO=<ID={},Number=1,Type=String,Description="ACEseq column {}">\n'.format(key, col))
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype: 0/0 copy number neutral, 0/1 DEL or DUP, 1/1 homozygous deletion, ./. no CNA.type">\n'
                  '##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Total copy number (ACEseq TCN, rounded)">\n')
        out.write("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", args.sample]) + "\n")
        for _, _, fields in records:
            out.write("\t".join(fields) + "\n")

    msg = "{}: {} rows -> {} VCF records".format(args.input.split("/")[-1], n_rows, len(records))
    if n_short:
        msg += "; {} segments with end < start written as 1 bp".format(n_short)
    if added:
        msg += "; contigs not in genome file, added to header: " + ",".join(added)
    print(msg, file=sys.stderr)
    if len(records) != n_rows:
        sys.exit("ERROR: {} input rows but {} VCF records".format(n_rows, len(records)))


if __name__ == "__main__":
    main()
