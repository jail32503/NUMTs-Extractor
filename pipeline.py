"""
NUMT Extraction Pipeline.

Orchestrates the multi-step process of identifying Nuclear Mitochondrial Insertions
from WGS/WXS sequencing data using BLAST.

Pipeline Steps:
1. Convert input to FASTA (if FASTQ)
2. BLAST reads against human mitochondrial genome
3. Extract mitochondrial-matching reads
4. BLAST MT reads against human nuclear genome (hg38)
5. Filter NUMT candidates by identity and length
6. Generate summary report
"""

import json
import os
import shutil
import subprocess
import time
import traceback
from datetime import datetime

from utils import (
    detect_file_format,
    fastq_to_fasta,
    extract_unique_read_ids,
    extract_fasta_by_ids,
    filter_blast_results,
    format_number,
    format_file_size,
    parse_blast_outfmt6,
)


# Default BLAST parameters (matching user's original pipeline)
DEFAULT_BLAST_PARAMS = {
    'reward': 2,
    'penalty': -3,
    'gapopen': 5,
    'gapextend': 2,
    'evalue': 0.001,
}

DEFAULT_FILTER_PARAMS = {
    'min_identity': 80.0,
    'min_length': 100,
}

PIPELINE_STEPS = [
    {'id': 'convert', 'name': 'Format Conversion', 'desc': 'Converting input to FASTA format'},
    {'id': 'blast_mt', 'name': 'Mitochondrial BLAST', 'desc': 'BLASTing reads against human MT genome'},
    {'id': 'extract_mt', 'name': 'Extract MT Reads', 'desc': 'Extracting mitochondrial-matching reads'},
    {'id': 'blast_nuclear', 'name': 'Nuclear BLAST', 'desc': 'BLASTing MT reads against human nuclear genome (hg38)'},
    {'id': 'filter', 'name': 'Filter NUMTs', 'desc': 'Filtering NUMT candidates by identity and length'},
    {'id': 'report', 'name': 'Generate Report', 'desc': 'Generating summary report'},
]


class NUMTPipeline:
    """
    Manages the full NUMT extraction pipeline for a single job.
    """

    def __init__(self, job_id, input_filepath, job_dir, references_dir,
                 blast_params=None, filter_params=None):
        self.job_id = job_id
        self.input_filepath = input_filepath
        self.job_dir = job_dir
        self.references_dir = references_dir

        # Merge user params with defaults
        self.blast_params = {**DEFAULT_BLAST_PARAMS, **(blast_params or {})}
        self.filter_params = {**DEFAULT_FILTER_PARAMS, **(filter_params or {})}

        # Reference database paths
        self.mt_db = os.path.join(references_dir, 'human_mt_db')
        self.nuclear_db = os.path.join(references_dir, 'human_nuclear_db')

        # Working file paths within the job directory
        self.fasta_path = os.path.join(job_dir, 'reads.fasta')
        self.mt_blast_out = os.path.join(job_dir, 'mt_matches.out')
        self.mt_read_ids_path = os.path.join(job_dir, 'mt_read_ids.txt')
        self.mt_reads_fasta = os.path.join(job_dir, 'mt_reads.fasta')
        self.numt_blast_out = os.path.join(job_dir, 'numt_candidates.out')
        self.numt_filtered_out = os.path.join(job_dir, 'numt_filtered.out')
        self.report_path = os.path.join(job_dir, 'report.json')

        # Job status tracking
        self.status = {
            'job_id': job_id,
            'state': 'queued',  # queued, running, completed, failed
            'current_step': 0,
            'total_steps': len(PIPELINE_STEPS),
            'steps': [
                {**step, 'status': 'pending', 'start_time': None, 'end_time': None, 'message': ''}
                for step in PIPELINE_STEPS
            ],
            'error': None,
            'start_time': None,
            'end_time': None,
            'stats': {},
        }

    def get_status(self):
        """Return the current job status."""
        return self.status

    def _update_step(self, step_index, status, message=''):
        """Update the status of a pipeline step."""
        step = self.status['steps'][step_index]
        step['status'] = status
        step['message'] = message
        if status == 'running':
            step['start_time'] = datetime.now().isoformat()
            self.status['current_step'] = step_index
        elif status in ('completed', 'failed'):
            step['end_time'] = datetime.now().isoformat()

        # Save status to disk for persistence
        self._save_status()

    def _save_status(self):
        """Persist job status to disk."""
        status_path = os.path.join(self.job_dir, 'status.json')
        with open(status_path, 'w') as f:
            json.dump(self.status, f, indent=2)

    def _run_blast(self, query, db, output, extra_args=None):
        """Run a BLAST command and handle errors."""
        cmd = [
            'blastn',
            '-query', query,
            '-db', db,
            '-evalue', str(self.blast_params['evalue']),
            '-outfmt', '6',
            '-out', output,
            '-num_threads', str(os.cpu_count() or 4),
        ]

        if extra_args:
            cmd.extend(extra_args)

        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=86400,  # 24 hour timeout for large genomes
        )

        if result.returncode != 0:
            raise RuntimeError(f"BLAST failed: {result.stderr}")

        return result

    def run(self):
        """Execute the full NUMT extraction pipeline."""
        self.status['state'] = 'running'
        self.status['start_time'] = datetime.now().isoformat()
        self._save_status()

        try:
            self._step_convert(0)
            self._step_blast_mt(1)
            self._step_extract_mt(2)
            self._step_blast_nuclear(3)
            self._step_filter(4)
            self._step_report(5)

            self.status['state'] = 'completed'
            self.status['end_time'] = datetime.now().isoformat()
            self._save_status()

        except Exception as e:
            self.status['state'] = 'failed'
            self.status['error'] = str(e)
            self.status['end_time'] = datetime.now().isoformat()
            # Mark current step as failed
            for step in self.status['steps']:
                if step['status'] == 'running':
                    step['status'] = 'failed'
                    step['message'] = str(e)
                    step['end_time'] = datetime.now().isoformat()
            self._save_status()
            traceback.print_exc()

    def _step_convert(self, idx):
        """Step 1: Convert input to FASTA format."""
        self._update_step(idx, 'running', 'Detecting file format...')

        fmt = detect_file_format(self.input_filepath)
        if fmt == 'unknown':
            raise ValueError(
                f"Unrecognized file format. Please upload a FASTA (.fasta, .fa) "
                f"or FASTQ (.fastq, .fq) file, optionally gzipped (.gz)."
            )

        self._update_step(idx, 'running', f'Detected format: {fmt}. Converting to FASTA...')

        num_seqs = fastq_to_fasta(self.input_filepath, self.fasta_path)
        file_size = os.path.getsize(self.fasta_path)

        self.status['stats']['input_format'] = fmt
        self.status['stats']['num_sequences'] = num_seqs
        self.status['stats']['fasta_size'] = format_file_size(file_size)

        self._update_step(
            idx, 'completed',
            f'Converted {format_number(num_seqs)} sequences ({format_file_size(file_size)})'
        )

    def _step_blast_mt(self, idx):
        """Step 2: BLAST reads against human mitochondrial genome."""
        self._update_step(idx, 'running', 'Running BLAST against mitochondrial genome...')

        # Check that MT database exists
        if not os.path.exists(self.mt_db + '.ndb') and not os.path.exists(self.mt_db + '.nsq'):
            raise FileNotFoundError(
                f"Mitochondrial BLAST database not found at {self.mt_db}. "
                f"Run setup_references.py first."
            )

        extra_args = [
            '-reward', str(self.blast_params['reward']),
            '-penalty', str(self.blast_params['penalty']),
            '-gapopen', str(self.blast_params['gapopen']),
            '-gapextend', str(self.blast_params['gapextend']),
        ]

        self._run_blast(self.fasta_path, self.mt_db, self.mt_blast_out, extra_args)

        # Count hits
        results = parse_blast_outfmt6(self.mt_blast_out)
        unique_reads = extract_unique_read_ids(self.mt_blast_out)

        self.status['stats']['mt_blast_hits'] = len(results)
        self.status['stats']['mt_unique_reads'] = len(unique_reads)

        self._update_step(
            idx, 'completed',
            f'Found {format_number(len(results))} hits from {format_number(len(unique_reads))} unique reads'
        )

    def _step_extract_mt(self, idx):
        """Step 3: Extract mitochondrial-matching reads."""
        self._update_step(idx, 'running', 'Extracting matching read IDs...')

        read_ids = extract_unique_read_ids(self.mt_blast_out)

        if not read_ids:
            self._update_step(idx, 'completed', 'No mitochondrial matches found. Pipeline will produce empty results.')
            # Create empty output files so subsequent steps don't crash
            open(self.mt_reads_fasta, 'w').close()
            self.status['stats']['extracted_mt_reads'] = 0
            return

        # Save read IDs to file
        with open(self.mt_read_ids_path, 'w') as f:
            for rid in sorted(read_ids):
                f.write(rid + '\n')

        self._update_step(idx, 'running', f'Retrieving {format_number(len(read_ids))} FASTA entries...')

        extracted = extract_fasta_by_ids(self.fasta_path, read_ids, self.mt_reads_fasta)
        self.status['stats']['extracted_mt_reads'] = extracted

        self._update_step(
            idx, 'completed',
            f'Extracted {format_number(extracted)} mitochondrial-matching reads'
        )

    def _step_blast_nuclear(self, idx):
        """Step 4: BLAST MT reads against human nuclear genome."""
        self._update_step(idx, 'running', 'Running BLAST against nuclear genome (hg38)...')

        # Check if there are reads to BLAST
        if os.path.getsize(self.mt_reads_fasta) == 0:
            self._update_step(idx, 'completed', 'No reads to BLAST (empty input).')
            open(self.numt_blast_out, 'w').close()
            self.status['stats']['nuclear_blast_hits'] = 0
            return

        # Check that nuclear database exists
        if not os.path.exists(self.nuclear_db + '.ndb') and not os.path.exists(self.nuclear_db + '.nsq'):
            raise FileNotFoundError(
                f"Nuclear genome BLAST database not found at {self.nuclear_db}. "
                f"Run setup_references.py first."
            )

        self._update_step(
            idx, 'running',
            'Running BLAST against hg38 — this may take a while for large datasets...'
        )

        self._run_blast(self.mt_reads_fasta, self.nuclear_db, self.numt_blast_out)

        results = parse_blast_outfmt6(self.numt_blast_out)
        self.status['stats']['nuclear_blast_hits'] = len(results)

        self._update_step(
            idx, 'completed',
            f'Found {format_number(len(results))} nuclear genome hits'
        )

    def _step_filter(self, idx):
        """Step 5: Filter NUMT candidates and export to BED."""
        min_id = self.filter_params['min_identity']
        min_len = self.filter_params['min_length']

        self._update_step(
            idx, 'running',
            f'Filtering: identity ≥ {min_id}%, length ≥ {min_len}bp...'
        )

        total, kept, filtered = filter_blast_results(
            self.numt_blast_out,
            self.numt_filtered_out,
            min_identity=min_id,
            min_length=min_len,
        )

        # Generate BED file for genome browser tracks
        bed_path = os.path.join(self.job_dir, 'numt_filtered.bed')
        with open(bed_path, 'w') as f:
            for r in filtered:
                # BLAST 1-based start/end to BED 0-based half-open start/end
                # Handle reverse strand alignments where start > end
                start = min(r['sstart'], r['send']) - 1
                end = max(r['sstart'], r['send'])
                score = int(min(1000, max(0, r['bitscore'])))
                strand = '+' if r['sstart'] < r['send'] else '-'
                name = r['qseqid']
                
                f.write(f"{r['sseqid']}\t{start}\t{end}\t{name}\t{score}\t{strand}\n")

        self.status['stats']['total_candidates'] = total
        self.status['stats']['filtered_numts'] = kept

        self._update_step(
            idx, 'completed',
            f'Kept {format_number(kept)} of {format_number(total)} candidates. Exported to TSV and BED.'
        )

    def _step_report(self, idx):
        """Step 6: Generate summary report."""
        self._update_step(idx, 'running', 'Generating report...')

        # Parse filtered results for the report
        filtered_results = parse_blast_outfmt6(self.numt_filtered_out)

        # Build chromosome summary
        chrom_summary = {}
        for r in filtered_results:
            chrom = r['sseqid']
            if chrom not in chrom_summary:
                chrom_summary[chrom] = {'count': 0, 'total_length': 0}
            chrom_summary[chrom]['count'] += 1
            chrom_summary[chrom]['total_length'] += r['length']

        report = {
            'job_id': self.job_id,
            'timestamp': datetime.now().isoformat(),
            'parameters': {
                'blast': self.blast_params,
                'filter': self.filter_params,
            },
            'statistics': self.status['stats'],
            'chromosome_summary': chrom_summary,
            'results': filtered_results[:1000],  # Limit to first 1000 for JSON
            'total_results': len(filtered_results),
        }

        with open(self.report_path, 'w') as f:
            json.dump(report, f, indent=2)

        self._update_step(
            idx, 'completed',
            f'Report generated with {format_number(len(filtered_results))} NUMT entries'
        )
