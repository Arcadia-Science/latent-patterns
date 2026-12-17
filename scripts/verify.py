"""Verify shipped references, or the optional historical archive."""
import argparse
import csv
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

def verify(root=ROOT, archive=False):
    manifests = [root / 'reference/checksums.csv']
    if archive:
        manifests.append(root / 'docs/archive_checksums.csv')
    count = 0
    for manifest in manifests:
        with manifest.open() as handle:
            for row in csv.DictReader(handle):
                path = root / row['path']
                with path.open('rb') as data:
                    if hashlib.file_digest(data, 'sha256').hexdigest() != row['sha256']:
                        raise ValueError(f'Checksum mismatch: {path}')
                count += 1
    return count

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', action='store_true')
    print(f'Verified {verify(archive=parser.parse_args().archive)} files.')
