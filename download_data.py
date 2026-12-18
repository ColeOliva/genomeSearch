"""
Download NCBI Gene data files (kept compressed as .gz to save ~19 GB of disk space).

build_database.py reads gene_info.gz and gene2go.gz directly via streaming.
"""

import os
import urllib.request

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')

FILES = {
    'gene_info.gz': {
        'url': 'https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_info.gz',
        'description': 'Gene information (names, descriptions, locations)'
    },
    'gene2go.gz': {
        'url': 'https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz',
        'description': 'Gene Ontology annotations (biological keywords)'
    },
}


def download_file(filename, url, dest_dir):
    """Download a compressed file with progress indication."""
    dest_path = os.path.join(dest_dir, filename)
    print(f"Downloading {filename}...")
    print(f"  URL: {url}")

    def report_progress(block_num, block_size, total_size):
        downloaded = block_num * block_size
        if total_size > 0:
            percent = min(100, downloaded * 100 / total_size)
            mb_downloaded = downloaded / (1024 * 1024)
            mb_total = total_size / (1024 * 1024)
            print(f"\r  Progress: {percent:.1f}% ({mb_downloaded:.1f}/{mb_total:.1f} MB)", end='', flush=True)

    urllib.request.urlretrieve(url, dest_path, reporthook=report_progress)
    print()
    file_size = os.path.getsize(dest_path) / (1024 * 1024)
    print(f"  Done! File size: {file_size:.1f} MB (kept compressed)")
    return dest_path


def main():
    os.makedirs(DATA_DIR, exist_ok=True)
    print("=" * 60)
    print("NCBI Gene Data Downloader (Compressed Storage)")
    print("=" * 60)
    for filename, info in FILES.items():
        print(f"\n[{filename}] {info['description']}")
        download_file(filename, info['url'], DATA_DIR)
    print("\nDownload complete! Run 'python build_database.py' next.")


if __name__ == '__main__':
    main()
