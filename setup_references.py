"""
Reference Genome Setup Script for NUMT Extractor.

Downloads and formats the required BLAST databases:
1. Human mitochondrial genome (NC_012920.1)
2. Human nuclear genome (GRCh38/hg38)

Usage:
    python setup_references.py [--mt-only] [--nuclear-only] [--skip-download]
"""

import argparse
import os
import gzip
import shutil
import subprocess
import sys
import urllib.request

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
REFERENCES_DIR = os.path.join(BASE_DIR, 'references')

# URLs for reference genomes
MT_URL = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCF_000001405.40/download?include_annotation_type=GENOME_FASTA&hydrated=FULLY_HYDRATED"
MT_FASTA_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nucleotide&id=NC_012920.1&rettype=fasta&retmode=text"
NUCLEAR_URL = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.28_GRCh38.p13/GCA_000001405.28_GRCh38.p13_genomic.fna.gz"


def download_file(url, dest, desc="file"):
    """Download a file with progress reporting."""
    print(f"  Downloading {desc}...")
    print(f"  URL: {url}")
    print(f"  Destination: {dest}")

    try:
        def _progress(block_num, block_size, total_size):
            downloaded = block_num * block_size
            if total_size > 0:
                pct = min(100, downloaded * 100 / total_size)
                mb = downloaded / (1024 * 1024)
                total_mb = total_size / (1024 * 1024)
                print(f"\r  Progress: {pct:.1f}% ({mb:.1f} / {total_mb:.1f} MB)", end='', flush=True)
            else:
                mb = downloaded / (1024 * 1024)
                print(f"\r  Downloaded: {mb:.1f} MB", end='', flush=True)

        urllib.request.urlretrieve(url, dest, _progress)
        print()  # newline after progress
        print(f"  [OK] Download complete: {dest}")
        return True
    except Exception as e:
        print(f"\n  [FAIL] Download failed: {e}")
        return False


def run_makeblastdb(input_fasta, db_name, title=""):
    """Run makeblastdb to create a BLAST database."""
    print(f"  Building BLAST database: {db_name}")
    cmd = [
        'makeblastdb',
        '-in', input_fasta,
        '-dbtype', 'nucl',
        '-out', db_name,
    ]
    if title:
        cmd.extend(['-title', title])

    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"  [FAIL] makeblastdb failed: {result.stderr}")
        return False

    print(f"  [OK] BLAST database created: {db_name}")
    return True


def setup_mitochondrial():
    """Download and set up the human mitochondrial genome database."""
    print("\n" + "=" * 55)
    print("  Step 1: Human Mitochondrial Genome (NC_012920.1)")
    print("=" * 55 + "\n")

    mt_fasta = os.path.join(REFERENCES_DIR, 'human_mt.fasta')
    mt_db = os.path.join(REFERENCES_DIR, 'human_mt_db')

    # Check if already exists
    if os.path.exists(mt_db + '.ndb') or os.path.exists(mt_db + '.nsq'):
        print("  [OK] Mitochondrial BLAST database already exists. Skipping.")
        return True

    # Download
    if not os.path.exists(mt_fasta):
        success = download_file(MT_FASTA_URL, mt_fasta, "Human MT genome (NC_012920.1)")
        if not success:
            return False
    else:
        print(f"  [OK] MT genome FASTA already downloaded: {mt_fasta}")

    # Build BLAST database
    return run_makeblastdb(mt_fasta, mt_db, "Human Mitochondrial Genome")


def setup_nuclear():
    """Download and set up the human nuclear genome (hg38) database."""
    print("\n" + "=" * 55)
    print("  Step 2: Human Nuclear Genome (GRCh38.p13 / hg38)")
    print("=" * 55 + "\n")

    nuclear_gz = os.path.join(REFERENCES_DIR, 'human_nuclear.fna.gz')
    nuclear_fasta = os.path.join(REFERENCES_DIR, 'human_nuclear.fa')
    nuclear_db = os.path.join(REFERENCES_DIR, 'human_nuclear_db')

    # Check if already exists
    if os.path.exists(nuclear_db + '.ndb') or os.path.exists(nuclear_db + '.nsq'):
        print("  [OK] Nuclear BLAST database already exists. Skipping.")
        return True

    # Download
    if not os.path.exists(nuclear_fasta):
        if not os.path.exists(nuclear_gz):
            success = download_file(NUCLEAR_URL, nuclear_gz, "Human nuclear genome (hg38, ~900 MB compressed)")
            if not success:
                return False
        else:
            print(f"  [OK] Nuclear genome archive already downloaded: {nuclear_gz}")

        # Decompress
        print("  Decompressing (this may take several minutes)...")
        with gzip.open(nuclear_gz, 'rb') as f_in:
            with open(nuclear_fasta, 'wb') as f_out:
                shutil.copyfileobj(f_in, f_out)
        print(f"  [OK] Decompressed to: {nuclear_fasta}")

        # Clean up compressed file
        os.remove(nuclear_gz)
        print(f"  [OK] Removed compressed file: {nuclear_gz}")
    else:
        print(f"  [OK] Nuclear genome FASTA already exists: {nuclear_fasta}")

    # Build BLAST database
    print("  Building BLAST database (this may take 10-30 minutes)...")
    return run_makeblastdb(nuclear_fasta, nuclear_db, "Human Nuclear Genome GRCh38")


def check_dependencies():
    """Check that BLAST+ is installed."""
    print("Checking dependencies...")
    try:
        result = subprocess.run(['blastn', '-version'], capture_output=True, text=True)
        print(f"  [OK] BLAST+: {result.stdout.strip().splitlines()[0]}")
        return True
    except FileNotFoundError:
        print("  [FAIL] BLAST+ not found!")
        print("    Please install BLAST+ from: https://blast.ncbi.nlm.nih.gov/doc/blast-help/downloadblastdata.html")
        return False


def main():
    parser = argparse.ArgumentParser(description="Set up reference genomes for NUMT Extractor")
    parser.add_argument('--mt-only', action='store_true', help='Only set up mitochondrial genome')
    parser.add_argument('--nuclear-only', action='store_true', help='Only set up nuclear genome')
    args = parser.parse_args()

    print("=" * 55)
    print("  NUMT Extractor -- Reference Genome Setup")
    print("=" * 55)

    # Check BLAST+ installation
    if not check_dependencies():
        sys.exit(1)

    # Create references directory
    os.makedirs(REFERENCES_DIR, exist_ok=True)

    success = True

    if not args.nuclear_only:
        if not setup_mitochondrial():
            success = False

    if not args.mt_only:
        if not setup_nuclear():
            success = False

    print("\n" + "=" * 55)
    if success:
        print("  [OK] All reference databases are ready!")
        print("  You can now start the web app: python app.py")
    else:
        print("  [FAIL] Some steps failed. Please check the errors above.")
    print("=" * 55)

    return 0 if success else 1


if __name__ == '__main__':
    sys.exit(main())
