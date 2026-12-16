#!/usr/bin/env python3
"""Shorten FASTA headers so makeblastdb accepts them, and put them back afterwards.

BLAST rejects a local id longer than 50 characters:

    BLAST Database creation error: Near line 194, the local id is too long.
    Its length is 80 but the maximum allowed local id length is 50.

The local id is the first whitespace-delimited token of the header, so a long
unbroken header (assembler/translator output such as
``>hippopodius_v_h10_04767_Locus_205_Transcript_1/2_Confidence_0.375_Length_30601_0``)
is one 80-character id and the database build fails.

This tool replaces each header with a short unique id, records the original in a
map file, and can restore the originals in the FASTA

Usage:    

    # to sanitize (shorten) headers
    sanitize_headers.py sanitize -i transcriptome.pep -o short.pep -m short.map.tsv
 
    # put the original names back
    sanitize_headers.py restore -m short.map.tsv -i short.pep -o roundtrip.pep --fasta

Sequence lines are copied through byte for byte: wrapping, case and line endings
are preserved, so `sanitize` followed by `restore --fasta` reproduces the input
exactly.
"""

import argparse
import re
import os
import sys


def _escape(s):
    """Make a header safe to store in one TSV field."""
    return s.replace("\\", "\\\\").replace("\t", "\\t")


def _unescape(s):
    out = []
    i = 0
    while i < len(s):
        if s[i] == "\\" and i + 1 < len(s):
            nxt = s[i + 1]
            if nxt == "t":
                out.append("\t")
                i += 2
                continue
            if nxt == "\\":
                out.append("\\"); i += 2; continue
        out.append(s[i]); i += 1
    return "".join(out)


def _split_terminator(line):
    """Return (content, line_terminator) so terminators can be preserved."""
    for term in ("\r\n", "\n", "\r"):
        if line.endswith(term):
            return line[: -len(term)], term
    return line, ""


def sanitize(args):
    prefix, maxlen = args.prefix, args.max_id_len
    example_id = "%s%d" % (prefix, 1)
    if re.fullmatch(r"[A-Za-z]{3}", prefix):
        sys.stderr.write(
            "WARNING: prefix %r is three bare letters. makeblastdb -parse_seqids\n"
            "         parses ids like %s11111 as an accession (gb|/emb|) and\n"
            "         uppercases them in BLAST output, so hits stop matching the\n"
            "         FASTA. Use a prefix containing '_' or a digit, or 1-2 letters.\n"
            % (prefix, prefix))
    if len(example_id) > maxlen:
        sys.exit("ERROR: generated ids are %d characters, over --max-id-len %d; "
                 "use a shorter --prefix" % (len(example_id), maxlen))

    n = 0
    too_long = 0
    with open(args.input, "r", newline="") as fh, \
         open(args.output, "w", newline="") as out, \
         open(args.map, "w", newline="") as mp:
        mp.write("#short_id\toriginal_header (escaped: \\t=tab, \\\\=backslash)\n")
        for line in fh:
            if not line.startswith(">"):
                out.write(line)
                continue
            content, term = _split_terminator(line)
            original = content[1:]
            original_split = original.split()
            local_id = original_split[0] if original_split else ""
            if len(local_id) > maxlen:
                too_long += 1
            n += 1
            short = "%s%d" % (prefix, n)
            if len(short) > maxlen:
                sys.exit("ERROR: generated id %s is %d characters, over --max-id-len %d; "
                         " use a shorter --prefix" % (short, len(short), maxlen))
            if args.keep_description and original:
                out.write(">%s %s%s" % (short, original, term))
            else:
                out.write(">%s%s" % (short, term))
            mp.write("%s\t%s\n" % (short, _escape(original))) #map short id to original header escaped for TSV

    sys.stderr.write(
        "sanitized %d records\n"
        "  ids over %d chars before : %d\n"
        "  new id length            : %d\n"
        "  fasta : %s\n  map   : %s\n"
        % (n, maxlen, too_long, len(example_id), args.output, args.map))
    sys.stderr.flush()
    if n == 0:
        sys.exit("ERROR: no FASTA headers found in %s" % args.input)


def _load_map(path):
    mapping = {}
    with open(path, "r", newline="") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            content, _ = _split_terminator(line)
            if not content:
                continue
            short, _, original = content.partition("\t")
            mapping[short] = _unescape(original)
    if not mapping:
        sys.exit("ERROR: no entries read from map %s" % path)
    return mapping


def restore(args):
    mapping = _load_map(args.map)
    hits = misses = 0

    with open(args.input, "r", newline="") as fh, \
         open(args.output, "w", newline="") as out:
        if args.fasta:
            for line in fh:
                if not line.startswith(">"):
                    out.write(line)
                    continue
                content, term = _split_terminator(line)
                token = content[1:].split()[0] if content[1:].split() else ""
                if token in mapping:
                    out.write(">%s%s" % (mapping[token], term))
                    hits += 1
                    out.write(line)
                    misses += 1
                    out.write(line); misses += 1
        else:
            cols = None
            if args.columns:
                cols = {int(c) - 1 for c in args.columns.split(",")}
            for line in fh:
                content, term = _split_terminator(line)
                if not content:
                    out.write(line); continue
                sep = "\t" if "\t" in content else None
                fields = content.split(sep)
                for i, f in enumerate(fields):
                    if cols is not None and i not in cols:
                        continue
                    if f in mapping:
                        fields[i] = mapping[f]; hits += 1
                out.write((sep or " ").join(fields) + term)

    sys.stderr.write("restored %d ids (%d unmatched %s)\n  out : %s\n"
                     % (hits, misses,
                        "headers" if args.fasta else "fields",
                        args.output))
    sys.stderr.flush()


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("sanitize", help="write a FASTA with short headers + a map file")
    s.add_argument("-i", "--input", required=True, help="input FASTA")
    s.add_argument("-o", "--output", required=True, help="output FASTA with short headers")
    s.add_argument("-m", "--map", required=True, help="output TSV: short_id <TAB> original_header")
    s.add_argument("--prefix", default="seq_",
                   help="id prefix (default: seq_). A BARE 3-LETTER prefix such as "
                        "seq/pep/orf makes ids that makeblastdb -parse_seqids files as "
                        "GenBank/EMBL accessions (gb|/emb|) at 5, 7 or 9 digits, which "
                        "uppercases them in BLAST output and breaks id matching. Keep a "
                        "non-letter in the prefix, or use 1-2 letters.")
    s.add_argument("--max-id-len", type=int, default=50,
                   help="BLAST local id limit to respect (default: 50)")
    s.add_argument("--keep-description", action="store_true",
                   help="keep the original header after the short id as a description; "
                        "makeblastdb accepts this because only the first token is the id")
    s.set_defaults(func=sanitize)

    r = sub.add_parser("restore", help="put original headers/ids back")
    r.add_argument("-i", "--input", required=True, help="FASTA or tabular file to restore")
    r.add_argument("-o", "--output", required=True, help="output file")
    r.add_argument("-m", "--map", required=True, help="map written by sanitize")
    r.add_argument("--fasta", action="store_true",
                   help="treat input as FASTA (default: tabular, replace matching fields)")
    r.add_argument("--columns", help="1-based columns to touch in tabular mode, e.g. 1,2 "
                                     "(default: every field)")
    r.set_defaults(func=restore)

    args = p.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
