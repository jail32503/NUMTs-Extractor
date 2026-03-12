# NUMT Extractor

A web-based bioinformatics pipeline for identifying Nuclear Mitochondrial Insertions (NUMTs) from Whole Genome Sequencing (WGS) or Whole Exome Sequencing (WXS) data. 

The application provides a user-friendly browser interface for uploading sequence data, configuring BLAST parameters, running the extraction pipeline, and visualizing results.

## Features

- **Automated Pipeline**: Converts FASTQ to FASTA, BLASTs against the human mitochondrial genome, extracts matching reads, and BLASTs against the human nuclear genome (hg38).
- **Interactive UI**: Upload data via drag-and-drop. Monitor pipeline progress in real-time.
- **Configurable Parameters**: Adjust BLAST scoring (match, mismatch, gap costs, e-value) and filtering thresholds (identity %, alignment length).
- **Result Output**: Sortable results table, chromosome distribution charts, and export formats including TSV and BED (for genome browsers like UCSC).

## Prerequisites
- **Python** 3.8+
- **NCBI BLAST+** (`blastn` and `makeblastdb` must be installed and available in the system PATH)

## Installation & Setup

1. **Clone the repository:**
   ```bash
   git clone https://github.com/your-username/numt-extractor.git
   cd numt-extractor
   ```

2. **Install Python dependencies:**
   ```bash
   pip install -r requirements.txt
   ```

3. **Install NCBI BLAST+:**
   - **Linux**: `sudo apt install ncbi-blast+` or `conda install -c bioconda blast`
   - **Mac/Windows**: Download from the [NCBI FTP site](https://blast.ncbi.nlm.nih.gov/doc/blast-help/downloadblastdata.html)

4. **Download Reference Genomes:**
   The pipeline requires the Human Mitochondrial Genome (NC_012920.1) and the Human Nuclear Genome (GRCh38/hg38). Run the setup script to download and index them (~1GB download, takes 15-30 minutes):
   ```bash
   python setup_references.py
   ```

## Running the Application Locally

Start the Flask development server:
```bash
python app.py
```
Open a web browser and navigate to `http://127.0.0.1:5000`.

## Analysis Outputs
After a successful run, the application provides several downloadable files:
- `numt_filtered.out` - Final filtered NUMT candidates (TSV)
- `numt_filtered.bed` - Final filtered NUMT candidates ready for UCSC Genome Browser (BED format)
- `mt_reads.fasta` - All reads that initially matched the mitochondrial genome
- `report.json` - Complete pipeline execution metadata and statistics

## Cloud Deployment (For Public Sharing)

If you wish to host this application for others on the internet:

1. **Provision a Cloud Server (VPS)**
   - Minimum specs: 4GB RAM, 20GB Storage, 2+ CPU Cores (due to BLAST overhead and large reference genomes).
   - Providers: AWS EC2, Google Cloud Compute Engine, or DigitalOcean Droplet (Ubuntu 22.04 LTS is recommended).

2. **Server Configuration**
   - SSH into your server, install Python 3, `git`, and `ncbi-blast+`.
   - Clone this repository and run `python setup_references.py`.

3. **Production Web Server Setup**
   - Do **not** use `python app.py` for production. 
   - Install a WSGI server like **Gunicorn**: `pip install gunicorn`
   - Set up **Nginx** as a reverse proxy to forward web traffic (Port 80/443) to Gunicorn (which runs the Flask app).
   - Example Gunicorn command: `gunicorn --bind 127.0.0.1:5000 app:app -w 4 --timeout 86400` (Note: timeout must be long since BLAST jobs can take hours).

4. **Security & Background Jobs**
   - Use `systemd` or `supervisor` to keep Gunicorn running in the background.
   - Set up HTTPS using Let's Encrypt (Certbot).
   - *Note on Scalability:* The current application uses basic threading for jobs. If deployed for concurrent public use, consider migrating the job queue to **Celery + Redis** to prevent server overloads.

## License
contact: +977 9810163080
