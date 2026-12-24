"""Resolve and download the versioned assemblies selected for a collection."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import json
from pathlib import Path
import re
import subprocess
from urllib.parse import urlsplit
import zlib

from make_genome_url_list import FILETYPE_TO_SUFFIX, load_summary_map, make_file_url


FIELDS = ('accession', 'url', 'filename', 'status')
ASSEMBLY = re.compile(r'(RS_GCF|GB_GCA)_[0-9]+\.[0-9]+')
DOMAINS = {'d__Bacteria': 'bacteria', 'd__Archaea': 'archaea'}
SOURCES = {'RS': 'refseq', 'GB': 'genbank'}


def read_selection(metadata):
    selection = {}
    with metadata.open(encoding='utf-8', newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            accession = row.get('accession', '')
            domain = row.get('gtdb_taxonomy', '').partition(';')[0]
            if not ASSEMBLY.fullmatch(accession) or domain not in DOMAINS:
                raise ValueError(f'Invalid accession or GTDB domain in {metadata}: {accession!r}, {domain!r}')
            prefix, accession = accession.split('_', 1)
            if accession in selection:
                raise ValueError(f'Duplicate selected assembly: {accession}')
            selection[accession] = (DOMAINS[domain], SOURCES[prefix])
    if not selection:
        raise ValueError(f'No selected genomes in {metadata}')
    return selection


def resolve_downloads(selection, info_dir, suffix):
    summaries = {}
    rows = []
    for accession, source in selection.items():
        if source not in summaries:
            domain, database = source
            summaries[source] = load_summary_map(info_dir / f'{domain}_{database}_assembly_summary.txt')
        ftp_path = summaries[source].get(accession, '')
        address = urlsplit(ftp_path)
        basename = address.path.rstrip('/').rsplit('/', 1)[-1]
        url = ''
        filename = ''
        if address.scheme in ('ftp', 'https') and address.netloc and (basename == accession or basename.startswith(accession + '_')):
            url = make_file_url(ftp_path, suffix)
            filename = url.rsplit('/', 1)[-1]
        rows.append(dict(accession=accession, url=url, filename=filename, status='pending' if url else 'unresolved'))
    return rows


def write_downloads(path, rows):
    temporary = path.with_suffix('.tmp')
    with temporary.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, FIELDS, delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def validate_archive(path):
    with gzip.open(path, 'rb') as handle:
        if not handle.read(1):
            raise ValueError('empty genome archive')
        while handle.read(1024 * 1024):
            pass


def download(row, genomes):
    outfile = genomes / row['filename']
    if outfile.is_file() and outfile.stat().st_size > 0:
        if row['status'] == 'downloaded':
            return 'downloaded'
        try:
            validate_archive(outfile)
            return 'downloaded'
        except (EOFError, OSError, ValueError, zlib.error):
            pass

    partial = outfile.with_suffix(outfile.suffix + '.part')
    try:
        subprocess.run(['wget', '-nv', '--tries=3', '--timeout=60', '-c', '-O', str(partial), row['url']], check=True)
    except (OSError, subprocess.CalledProcessError) as error:
        print(f'{row["accession"]}: {error}', flush=True)
        return 'failed'

    try:
        validate_archive(partial)
        partial.replace(outfile)
    except (EOFError, OSError, ValueError, zlib.error) as error:
        print(f'{row["accession"]}: {error}', flush=True)
        partial.unlink(missing_ok=True)
        return 'failed'
    return 'downloaded'


def download_collection(collection, info_dir, filetype, parallel_jobs):
    provenance = json.loads((collection / 'collection.json').read_text(encoding='utf-8'))
    info_dir = info_dir or Path(provenance['genome_info_dir'])
    selection = read_selection(collection / 'metadata.tsv')
    suffix = FILETYPE_TO_SUFFIX[filetype]
    manifest = collection / 'downloads.tsv'
    lock = collection / '.download-lock'
    lock.mkdir()
    try:
        rows = []
        if manifest.exists():
            with manifest.open(encoding='utf-8', newline='') as handle:
                rows = list(csv.DictReader(handle, delimiter='\t'))
            if len(rows) != len(selection) or {row['accession'] for row in rows} != selection.keys():
                raise ValueError('downloads.tsv does not match the selected accessions in metadata.tsv')
            for row in rows:
                url, name = row['url'], row['filename']
                if url and (
                    not name.startswith(row['accession'] + '_') or not name.endswith('_' + suffix)
                    or Path(name).name != name or urlsplit(url).path.rsplit('/', 1)[-1] != name
                ):
                    raise ValueError(f'{manifest} already contains a different file type or invalid path for {row["accession"]}')

        if not rows or any(row['status'] == 'unresolved' for row in rows):
            rows = resolve_downloads(selection, info_dir, suffix)
            write_downloads(manifest, rows)

        missing = [row['accession'] for row in rows if not row['url']]
        if missing:
            raise ValueError(f'{len(missing)} selected assemblies have no download URL. See {manifest} for unresolved accessions.')

        filenames = {row['filename'] for row in rows}
        if len(filenames) != len(rows):
            raise ValueError(f'Multiple selected assemblies resolve to the same filename in {manifest}')

        genomes = collection / 'genomes'
        genomes.mkdir(exist_ok=True)
        with ThreadPoolExecutor(max_workers=parallel_jobs) as executor:
            statuses = executor.map(lambda row: download(row, genomes), rows)
            for row, status in zip(rows, statuses):
                row['status'] = status
        write_downloads(manifest, rows)
        if any(row['status'] != 'downloaded' for row in rows):
            raise ValueError(f'Some downloads failed. See {manifest} and rerun the same command to retry.')
        print(f'Downloaded {len(rows)} genomes in {genomes}')
    finally:
        lock.rmdir()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--collection-dir', required=True, type=Path)
    parser.add_argument('--genome-info-dir', type=Path, help='Override the NCBI summary cache recorded in the collection')
    parser.add_argument('--filetype', choices=FILETYPE_TO_SUFFIX, default='genomic_gbff')
    parser.add_argument('--parallel-jobs', type=int, default=8)
    args = parser.parse_args()
    if args.parallel_jobs < 1:
        parser.error('--parallel-jobs must be positive')
    try:
        download_collection(args.collection_dir, args.genome_info_dir, args.filetype, args.parallel_jobs)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f'{error}\n')


if __name__ == '__main__':
    main()
