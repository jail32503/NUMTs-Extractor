"""
Utility functions for the NUMT extraction pipeline.
Handles format detection, conversion, BLAST output parsing, and FASTA extraction.
"""

import gzip
import os
import re
from io import StringIO


def detect_file_format(filepath):
    """
    Detect the format of a sequencing data file.
    
    Returns one of: 'fasta', 'fastq', 'fastq_gz', 'fasta_gz', 'unknown'
    """
    basename = os.path.basename(filepath).lower()

    # Check for gzip compression first
    is_gzipped = basename.endswith('.gz')

    if is_gzipped:
        # Read first bytes to determine inner format
        try:
            with gzip.open(filepath, 'rt') as f:
                first_char = f.read(1)
        except (gzip.BadGzipFile, OSError):
            return 'unknown'

        if first_char == '>':
            return 'fasta_gz'
        elif first_char == '@':
            return 'fastq_gz'
        else:
            return 'unknown'
    else:
        # Read first character of plain text file
        try:
            with open(filepath, 'r') as f:
                first_char = f.read(1)
        except (UnicodeDecodeError, OSError):
            return 'unknown'

        if first_char == '>':
            return 'fasta'
        elif first_char == '@':
            return 'fastq'
        else:
            return 'unknown'


def fastq_to_fasta(input_path, output_path):
    """
    Convert a FASTQ file (plain or gzipped) to FASTA format.
    
    Handles both .fastq and .fastq.gz files.
    Returns the number of sequences converted.
    """
    fmt = detect_file_format(input_path)

    if fmt in ('fasta', 'fasta_gz'):
        # Already FASTA — just decompress if needed
        if fmt == 'fasta_gz':
            with gzip.open(input_path, 'rt') as fin, open(output_path, 'w') as fout:
                for line in fin:
                    fout.write(line)
        else:
            # Plain FASTA, just copy or symlink
            if os.path.abspath(input_path) != os.path.abspath(output_path):
                with open(input_path, 'r') as fin, open(output_path, 'w') as fout:
                    for line in fin:
                        fout.write(line)
        return _count_fasta_records(output_path)

    # FASTQ conversion
    open_func = gzip.open if fmt == 'fastq_gz' else open
    count = 0

    with open_func(input_path, 'rt') as fin, open(output_path, 'w') as fout:
        line_num = 0
        header = None
        for line in fin:
            line = line.strip()
            mod = line_num % 4
            if mod == 0:
                # Header line: @read_id -> >read_id
                header = '>' + line[1:] if line.startswith('@') else '>' + line
            elif mod == 1:
                # Sequence line
                fout.write(header + '\n')
                fout.write(line + '\n')
                count += 1
            # Skip quality header (mod=2) and quality scores (mod=3)
            line_num += 1

    return count


def _count_fasta_records(filepath):
    """Count the number of records in a FASTA file."""
    count = 0
    with open(filepath, 'r') as f:
        for line in f:
            if line.startswith('>'):
                count += 1
    return count


def parse_blast_outfmt6(blast_output_path):
    """
    Parse BLAST output in -outfmt 6 (tabular) format.
    
    Standard columns:
    qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore
    
    Returns a list of dicts with parsed values.
    """
    results = []
    if not os.path.exists(blast_output_path):
        return results

    with open(blast_output_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            fields = line.split('\t')
            if len(fields) < 12:
                continue
            try:
                result = {
                    'qseqid': fields[0],
                    'sseqid': fields[1],
                    'pident': float(fields[2]),
                    'length': int(fields[3]),
                    'mismatch': int(fields[4]),
                    'gapopen': int(fields[5]),
                    'qstart': int(fields[6]),
                    'qend': int(fields[7]),
                    'sstart': int(fields[8]),
                    'send': int(fields[9]),
                    'evalue': float(fields[10]),
                    'bitscore': float(fields[11]),
                }
                results.append(result)
            except (ValueError, IndexError):
                continue

    return results


def extract_unique_read_ids(blast_output_path):
    """
    Extract unique query read IDs from a BLAST outfmt 6 output file.
    Equivalent to: cut -f1 blast.out | sort | uniq
    """
    ids = set()
    if not os.path.exists(blast_output_path):
        return ids

    with open(blast_output_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            fields = line.split('\t')
            if fields:
                ids.add(fields[0])

    return ids


def extract_fasta_by_ids(fasta_path, read_ids, output_path):
    """
    Extract FASTA records whose IDs match the given set of read IDs.
    Equivalent to: grep -A1 -Ff ids.txt reads.fasta
    
    Returns the number of extracted sequences.
    """
    count = 0
    write_seq = False

    with open(fasta_path, 'r') as fin, open(output_path, 'w') as fout:
        for line in fin:
            if line.startswith('>'):
                # Extract the ID (first whitespace-delimited token, without '>')
                seq_id = line[1:].strip().split()[0]
                if seq_id in read_ids:
                    fout.write(line)
                    write_seq = True
                    count += 1
                else:
                    write_seq = False
            else:
                if write_seq:
                    fout.write(line)

    return count


def filter_blast_results(blast_output_path, output_path, min_identity=80.0, min_length=100):
    """
    Filter BLAST results by percent identity and alignment length.
    Equivalent to: awk '$3 >= 80 && $4 >= 100' blast.out > filtered.out
    
    Returns tuple: (total_hits, filtered_hits, filtered_results_list)
    """
    total = 0
    kept = 0
    filtered_results = []

    if not os.path.exists(blast_output_path):
        return 0, 0, []

    with open(blast_output_path, 'r') as fin, open(output_path, 'w') as fout:
        for line in fin:
            stripped = line.strip()
            if not stripped or stripped.startswith('#'):
                continue
            total += 1
            fields = stripped.split('\t')
            if len(fields) < 12:
                continue
            try:
                pident = float(fields[2])
                length = int(fields[3])
                if pident >= min_identity and length >= min_length:
                    fout.write(line)
                    kept += 1
                    filtered_results.append({
                        'qseqid': fields[0],
                        'sseqid': fields[1],
                        'pident': pident,
                        'length': length,
                        'mismatch': int(fields[4]),
                        'gapopen': int(fields[5]),
                        'qstart': int(fields[6]),
                        'qend': int(fields[7]),
                        'sstart': int(fields[8]),
                        'send': int(fields[9]),
                        'evalue': float(fields[10]),
                        'bitscore': float(fields[11]),
                    })
            except (ValueError, IndexError):
                continue

    return total, kept, filtered_results


def format_number(n):
    """Format a number with comma separators."""
    return f"{n:,}"


def format_file_size(size_bytes):
    """Format file size in human-readable form."""
    for unit in ['B', 'KB', 'MB', 'GB']:
        if size_bytes < 1024:
            return f"{size_bytes:.1f} {unit}"
        size_bytes /= 1024
    return f"{size_bytes:.1f} TB"
