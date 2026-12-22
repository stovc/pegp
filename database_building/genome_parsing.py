from Bio import SeqIO
import numpy as np
import pandas as pd

import csv
import logging
from pathlib import Path
import gzip

from utils import circular_slice, get_first, distance_between_sequences
import constants as c

logger = logging.getLogger('__main__')


class GenomeParserConfig:
    def __init__(self, database_path, genome_metadata_df, id_iterator, enable_genome_context):
        self.enable_genome_context = enable_genome_context
        self.database_path = database_path
        self.genome_metadata_df = genome_metadata_df
        self.id_iterator = id_iterator
        self.enable_genome_context = enable_genome_context


def add_genome_context(seq_record, seq_record_data):
    if seq_record.annotations.get('topology') == 'circular':
        circular_length = len(seq_record.seq)
    else:
        circular_length = None

    context = ''

    short_data = seq_record_data[['lcs', 'start', 'end']]
    short_data = short_data.assign(context='')

    length = len(short_data.index)

    # i is the number of the iterated element the context is being inferred for
    for i in range(length):
        # iterate j elements to the right from the i-th element
        short = False
        within_window = True
        j = i + 1
        while within_window:
            # jump to start if reached the end
            if j >= length:
                if circular_length is not None:
                    j = 0
                else:
                    break

            # starts and ends of the i-th and j-th features
            start_i = short_data.iat[i, 1]
            end_i = short_data.iat[i, 2]
            start_j = short_data.iat[j, 1]
            end_j = short_data.iat[j, 2]

            if j == i:
                within_window = False
                short = True
            else:
                if distance_between_sequences(start_i, end_i, start_j, end_j, circular_length) <= c.CONTEXT_WINDOW_SIZE:
                    context += short_data.iat[j, 0] + ';'
                else:
                    within_window = False
            j += 1

        # iterate j elements to the left from the i-th element IF IT THE REPLICON ISN'T TOO SHORT
        if not short:
            j = i - 1
            while j >= 0 or circular_length is not None:
                if j < 0:
                    j = length - 1
                if j == i:
                    break

                start1 = short_data.iat[i, 1]
                end1 = short_data.iat[i, 2]
                start2 = short_data.iat[j, 1]
                end2 = short_data.iat[j, 2]

                if distance_between_sequences(start1, end1, start2, end2, circular_length) <= c.CONTEXT_WINDOW_SIZE:
                    context += short_data.iat[j, 0] + ';'
                else:
                    break
                j -= 1

        context = context[:-1]  # remove trailing semicolon
        short_data.iat[i, 3] = context
        context = ''

    seq_record_data_with_context = pd.merge(seq_record_data, short_data[['lcs', 'context']], on='lcs')

    return seq_record_data_with_context


def get_feature_type(feature):
    if feature.type == 'repeat_region':
        feature_type = get_first(feature.qualifiers, 'rpt_family')
    elif feature.type == 'regulatory':
        feature_type = get_first(feature.qualifiers, 'regulatory_class')
    elif feature.type == 'ncRNA':
        feature_type = get_first(feature.qualifiers, 'ncRNA_class')
    else:
        feature_type = feature.type

    return feature_type


def get_replicon_metadata(seq_record, n_seq_records):
    source_features = [
        feature for feature in seq_record.features
        if feature.type == 'source'
    ]

    if not source_features:
        logger.debug("no source!")
        if n_seq_records == 1:
            return ['single_replicon', 'main']
        else:
            return ['seq_record', seq_record.id]

    source_feature = source_features[0]

    plasmid = source_feature.qualifiers.get('plasmid')
    segment = source_feature.qualifiers.get('segment')
    chromosome = source_feature.qualifiers.get('chromosome')

    if plasmid is not None:
        replicon_type = 'plasmid'
        replicon = plasmid[0]
    elif segment is not None:
        replicon_type = 'segment'
        replicon = segment[0]
    elif chromosome is not None:
        replicon_type = 'chromosome'
        replicon = chromosome[0]
    else:
        if n_seq_records == 1:
            replicon_type = 'single_replicon'
            replicon = 'main'
        else:
            replicon_type = "seq_record"
            replicon = seq_record.id

    logger.debug(f'replicon_type: {replicon_type}, replicon: {replicon}')
    return [replicon_type, replicon]


def export_list_to_csv(list_to_export, path):
    with open(path, 'w', newline='') as file:
        writer = csv.writer(file)
        writer.writerows(list_to_export)


def get_assembly_accession(genome_path: Path) -> str:
    """Extract the versioned accession from a genome filename."""
    genome_stem = genome_path.stem
    if genome_path.suffix.lower() == '.gz':
        genome_stem = Path(genome_stem).stem
    return '_'.join(genome_stem.split('_', 2)[:2])


def parse_genome(genome_path: Path, config: GenomeParserConfig) -> None:
    """Save protein sequences and feature metadata from every GenBank record in an assembly."""
    accession = get_assembly_accession(genome_path)

    open_genome = gzip.open if genome_path.suffix.lower() == '.gz' else open
    with open_genome(genome_path, 'rt') as handle:
        seq_records = list(SeqIO.parse(handle, 'genbank'))
    if not seq_records:
        raise ValueError(f'No GenBank records found in {genome_path}')

    n_seq_records = len(seq_records)
    logger.info('Parsing genome: %s', genome_path)
    logger.debug('Assembly: %s, n_seq_records: %d', accession, n_seq_records)

    columns_genome = config.genome_metadata_df.columns.to_list()
    annotation_columns = c.COLUMNS_ID + columns_genome + c.COLUMNS_REPLICON + c.COLUMNS_FEATURE
    genome_metadata = [accession] + config.genome_metadata_df.loc[[accession]].values.flatten().tolist()
    annotation_frames = []
    metadata_sequence = [['lcs', 'upstream', 'sequence', 'downstream']]
    metadata_translation = [['lcs', 'translation']]

    protein_path = config.database_path / 'protein' / accession
    with protein_path.open('w') as protein_fasta_file:
        for seq_record in seq_records:
            features = [feature for feature in seq_record.features if feature.type not in ('source', 'gene')]
            if not features:
                continue

            replicon_metadata = get_replicon_metadata(seq_record, n_seq_records)
            seq_record_seq = str(seq_record.seq)
            replicon_rows = []

            for feature in features:
                lcs = next(config.id_iterator)
                feature_type = get_feature_type(feature)
                gene = get_first(feature.qualifiers, 'gene')
                product = get_first(feature.qualifiers, 'product')

                start = int(feature.location.start)
                end = int(feature.location.end)
                strand = feature.location.strand

                upstream = circular_slice(seq_record_seq, start - c.UTR_WINDOW_SIZE, start)
                sequence = seq_record_seq[start:end]
                downstream = circular_slice(seq_record_seq, end, end + c.UTR_WINDOW_SIZE)
                translation = get_first(feature.qualifiers, 'translation')

                if len(sequence) > 100000:  # Keep the sequence within the CSV reader's field limit.
                    sequence = sequence[:100000]

                if translation is not None:
                    protein_fasta_file.write(f'>{lcs}\n{translation}\n')
                    metadata_translation.append([lcs, translation])
                    protein_length = len(translation)
                else:
                    protein_length = np.nan

                feature_metadata = [feature_type, gene, product, start, end, strand, protein_length]
                replicon_rows.append([lcs] + genome_metadata + replicon_metadata + feature_metadata)
                metadata_sequence.append([lcs, upstream, sequence, downstream])

            replicon_frame = pd.DataFrame(replicon_rows, columns=annotation_columns)
            if config.enable_genome_context:
                replicon_frame = add_genome_context(seq_record, replicon_frame)
            annotation_frames.append(replicon_frame)

            logger.debug('Processed record %s with %d annotated features', seq_record.id, len(replicon_rows))

    if annotation_frames:
        annotations = pd.concat(annotation_frames, ignore_index=True)
    else:
        if config.enable_genome_context:
            annotation_columns.append('context')
        annotations = pd.DataFrame(columns=annotation_columns)

    annotations.to_csv(config.database_path / 'annotation' / accession, index=False)
    export_list_to_csv(metadata_sequence, config.database_path / 'sequence' / accession)
    export_list_to_csv(metadata_translation, config.database_path / 'translation' / accession)
