"""
Flask web application for the NUMT Extraction Pipeline.

Provides endpoints for:
- File upload
- Job status polling
- Results retrieval
- File downloads
"""

import os
import uuid
import threading
import json
from datetime import datetime

from flask import (
    Flask, request, jsonify, render_template, send_file, abort
)
from werkzeug.utils import secure_filename

from pipeline import NUMTPipeline

# ─── Configuration ────────────────────────────────────────────────────────────

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
UPLOAD_DIR = os.path.join(BASE_DIR, 'uploads')
JOBS_DIR = os.path.join(BASE_DIR, 'jobs')
REFERENCES_DIR = os.path.join(BASE_DIR, 'references')

ALLOWED_EXTENSIONS = {
    'fasta', 'fa', 'fna',
    'fastq', 'fq',
    'gz',
}

MAX_CONTENT_LENGTH = 10 * 1024 * 1024 * 1024  # 10 GB

# ─── App Setup ────────────────────────────────────────────────────────────────

app = Flask(__name__)
app.config['MAX_CONTENT_LENGTH'] = MAX_CONTENT_LENGTH

# Ensure directories exist
os.makedirs(UPLOAD_DIR, exist_ok=True)
os.makedirs(JOBS_DIR, exist_ok=True)
os.makedirs(REFERENCES_DIR, exist_ok=True)

# In-memory job registry (maps job_id -> NUMTPipeline)
jobs = {}


def _allowed_file(filename):
    """Check if the file extension is allowed."""
    # Support double extensions like .fastq.gz
    parts = filename.lower().rsplit('.', 2)
    if len(parts) >= 2:
        # Check last extension
        if parts[-1] in ALLOWED_EXTENSIONS:
            return True
        # Check second-to-last for cases like .fastq.gz
        if len(parts) >= 3 and parts[-2] in ALLOWED_EXTENSIONS:
            return True
    return False


# ─── Routes ───────────────────────────────────────────────────────────────────

@app.route('/')
def index():
    """Serve the main application page."""
    return render_template('index.html')


@app.route('/upload', methods=['POST'])
def upload():
    """
    Handle file upload and start the NUMT extraction pipeline.
    
    Accepts multipart form data with:
    - file: The sequencing data file
    - reward, penalty, gapopen, gapextend, evalue: Optional BLAST params
    - min_identity, min_length: Optional filter params
    """
    # Validate file
    if 'file' not in request.files:
        return jsonify({'error': 'No file provided'}), 400

    file = request.files['file']
    if file.filename == '':
        return jsonify({'error': 'No file selected'}), 400

    if not _allowed_file(file.filename):
        return jsonify({
            'error': f'Unsupported file type. Allowed: {", ".join(sorted(ALLOWED_EXTENSIONS))}'
        }), 400

    # Create job
    job_id = str(uuid.uuid4())[:12]
    job_dir = os.path.join(JOBS_DIR, job_id)
    os.makedirs(job_dir, exist_ok=True)

    # Save uploaded file
    filename = secure_filename(file.filename)
    input_path = os.path.join(job_dir, filename)
    file.save(input_path)

    # Parse optional parameters from form
    blast_params = {}
    for key in ['reward', 'penalty', 'gapopen', 'gapextend']:
        val = request.form.get(key)
        if val is not None and val != '':
            try:
                blast_params[key] = int(val)
            except ValueError:
                return jsonify({'error': f'Invalid value for {key}: {val}'}), 400

    evalue = request.form.get('evalue')
    if evalue is not None and evalue != '':
        try:
            blast_params['evalue'] = float(evalue)
        except ValueError:
            return jsonify({'error': f'Invalid e-value: {evalue}'}), 400

    filter_params = {}
    min_id = request.form.get('min_identity')
    if min_id is not None and min_id != '':
        try:
            filter_params['min_identity'] = float(min_id)
        except ValueError:
            return jsonify({'error': f'Invalid min_identity: {min_id}'}), 400

    min_len = request.form.get('min_length')
    if min_len is not None and min_len != '':
        try:
            filter_params['min_length'] = int(min_len)
        except ValueError:
            return jsonify({'error': f'Invalid min_length: {min_len}'}), 400

    # Create pipeline
    pipeline = NUMTPipeline(
        job_id=job_id,
        input_filepath=input_path,
        job_dir=job_dir,
        references_dir=REFERENCES_DIR,
        blast_params=blast_params if blast_params else None,
        filter_params=filter_params if filter_params else None,
    )
    jobs[job_id] = pipeline

    # Run pipeline in background thread
    thread = threading.Thread(target=pipeline.run, daemon=True)
    thread.start()

    return jsonify({
        'job_id': job_id,
        'message': 'Pipeline started successfully',
    }), 202


@app.route('/status/<job_id>')
def job_status(job_id):
    """Return the current status of a pipeline job."""
    # Try in-memory first
    if job_id in jobs:
        return jsonify(jobs[job_id].get_status())

    # Try loading from disk
    status_path = os.path.join(JOBS_DIR, job_id, 'status.json')
    if os.path.exists(status_path):
        with open(status_path, 'r') as f:
            return jsonify(json.load(f))

    return jsonify({'error': 'Job not found'}), 404


@app.route('/results/<job_id>')
def job_results(job_id):
    """Return the results report for a completed job."""
    report_path = os.path.join(JOBS_DIR, job_id, 'report.json')
    if not os.path.exists(report_path):
        return jsonify({'error': 'Results not yet available'}), 404

    with open(report_path, 'r') as f:
        return jsonify(json.load(f))


@app.route('/download/<job_id>/<filename>')
def download_file(job_id, filename):
    """Download a result file from a completed job."""
    # Whitelist of downloadable files
    allowed_files = {
        'numt_filtered.out': 'NUMT filtered results (TSV)',
        'numt_filtered.bed': 'NUMT genome browser track (BED)',
        'numt_candidates.out': 'NUMT all candidates (TSV)',
        'mt_reads.fasta': 'Mitochondrial matching reads (FASTA)',
        'mt_matches.out': 'Mitochondrial BLAST hits (TSV)',
        'report.json': 'Full report (JSON)',
    }

    if filename not in allowed_files:
        abort(404)

    filepath = os.path.join(JOBS_DIR, job_id, filename)
    if not os.path.exists(filepath):
        abort(404)

    return send_file(
        filepath,
        as_attachment=True,
        download_name=f'{job_id}_{filename}',
    )


@app.route('/references/status')
def references_status():
    """Check if reference databases are set up."""
    mt_exists = (
        os.path.exists(os.path.join(REFERENCES_DIR, 'human_mt_db.ndb')) or
        os.path.exists(os.path.join(REFERENCES_DIR, 'human_mt_db.nsq'))
    )
    nuclear_exists = (
        os.path.exists(os.path.join(REFERENCES_DIR, 'human_nuclear_db.ndb')) or
        os.path.exists(os.path.join(REFERENCES_DIR, 'human_nuclear_db.nsq'))
    )

    return jsonify({
        'mitochondrial_db': mt_exists,
        'nuclear_db': nuclear_exists,
        'ready': mt_exists and nuclear_exists,
    })


# ─── Main ─────────────────────────────────────────────────────────────────────

if __name__ == '__main__':
    print("=" * 58)
    print("  NUMT Extractor -- Web Application")
    print("  Serving at: http://127.0.0.1:5000")
    print("=" * 58)
    app.run(debug=True, host='0.0.0.0', port=5000)
