#!/usr/bin/env python3

from aastk.util import *
from aastk.db.schema import ANNOTATION_COLUMNS

import pandas as pd
import logging
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
import matplotlib.patches as mpatches
from typing import Optional
from pathlib import Path
import sqlite3
import hashlib
from tqdm import tqdm
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import yaml

logger = logging.getLogger(__name__)

# ======================================
# CUGO context functions and CLI tool
# ======================================
def process_target_context(target_id, parent_id, target_cugo, strand, cugo_range,
                           context_data, headers, seq_idx):
    """Build context window for a single target protein."""
    if parent_id not in context_data:
        return []

    parent_rows = sorted(context_data[parent_id], key=lambda x: int(x[headers.index('CUGO_number')]))

    context_window = []
    for row in parent_rows:
        cugo_num = int(row[headers.index('CUGO_number')])
        if target_cugo - cugo_range <= cugo_num <= target_cugo + cugo_range:
            context_window.append(row)

    if not context_window:
        return []

    if strand == '-':
        context_window = context_window[::-1]

    target_index = None
    for i, row in enumerate(context_window):
        if row[seq_idx] == target_id:
            target_index = i
            break

    if target_index is None:
        return []

    # build rows with target_id and position
    results = []
    for i, row in enumerate(context_window):
        position = i - target_index
        row_dict = {'target_id': target_id, 'position': position}
        for col_idx, header in enumerate(headers):
            row_dict[header] = row[col_idx]
        results.append(row_dict)

    return results


def write_context_output(all_results, annotation_source, output_file):
    """Write all results to one TSV."""
    if not all_results:
        return

    headers = ['target_id', 'position', 'seqID', 'parent_ID', 'aa_length',
               'strand', f'{annotation_source}_ID', 'CUGO_number', 'no_TMH']

    with open(output_file, 'w') as f:
        f.write('\t'.join(headers) + '\n')
        for row in all_results:
            line = [str(row.get(h, '')) for h in headers]
            f.write('\t'.join(line) + '\n')


def fetch_seqid_batch(batch, annotation_source, db_path):
    conn = sqlite3.connect(db_path)
    cursor = conn.cursor()
    placeholders = ",".join("?" * len(batch))
    query = f"""
        SELECT seqID, parent_ID, aa_length, strand, {annotation_source}_ID, CUGO_number, no_TMH
        FROM protein_data
        WHERE seqID IN ({placeholders})
    """
    cursor.execute(query, batch)
    rows = cursor.fetchall()
    conn.close()
    return rows

def fetch_parent_context(parent_ID, needed_numbers, annotation_source, db_path, batch_size=500):
    conn = sqlite3.connect(db_path)
    cursor = conn.cursor()
    rows_out = []
    needed_list = list(needed_numbers)
    for j in range(0, len(needed_list), batch_size):
        batch = needed_list[j:j + batch_size]
        placeholders = ",".join("?" * len(batch))
        query = f"""
            SELECT seqID, parent_ID, aa_length, strand, {annotation_source}_ID, CUGO_number, no_TMH
            FROM protein_data
            WHERE parent_ID = ? AND CUGO_number IN ({placeholders})
            ORDER BY CUGO_number
        """
        cursor.execute(query, (parent_ID, *batch))
        rows_out.extend(cursor.fetchall())
    conn.close()
    return parent_ID, rows_out

def context(fasta: str,
            id_list: str,
            db_path: str,
            output_dir: str,
            cugo_range: int = 0,
            annotation_source: str = 'COG',
            threads: int = 1,
            force: bool = False,
            ):
    if f'{annotation_source}_ID' not in ANNOTATION_COLUMNS:
        raise ValueError('Invalid annotation source. Please select one of the following: COG, KEGG, Pfam')

    range_suffix = f'_r{cugo_range}' if cugo_range != 0 else ''

    if fasta:
        protein_name = determine_dataset_name(fasta, '.', 0)
        output_file = ensure_path(output_dir, f'{protein_name}_{annotation_source}{range_suffix}_context.tsv', force=force)
        sequences = read_fasta_to_dict(fasta)
        protein_identifiers = set(sequences.keys())
    elif id_list:
        protein_name = determine_dataset_name(id_list, '.', 0)
        output_file = ensure_path(output_dir, f'{protein_name}_{annotation_source}{range_suffix}_context.tsv', force=force)
        with open(id_list, 'r') as f:
            protein_identifiers = [line.strip() for line in f]
    else:
        raise ValueError('No valid input file found. Please specify path to protein FASTA file or sequence ID list.')

    BATCH_SIZE = 500
    target_rows = []
    protein_list = list(protein_identifiers)
    batches = [protein_list[i:i + BATCH_SIZE] for i in range(0, len(protein_list), BATCH_SIZE)]

    with ThreadPoolExecutor(max_workers=threads) as executor:
        futures = {executor.submit(fetch_seqid_batch, batch, annotation_source, db_path): batch for batch in batches}
        for future in tqdm(as_completed(futures), total=len(futures), desc="Fetching seqIDs"):
            target_rows.extend(future.result())

    if not target_rows:
        logging.warning("No target proteins found in the database.")
        return None

    target_contexts = {}
    context_ranges = defaultdict(set)

    for seqID, parent_ID, aa_length, strand, annotation_id, CUGO_number, no_TMH in target_rows:
        if CUGO_number is None:
            continue
        else:
            target_contexts[seqID] = (parent_ID, CUGO_number, strand)
        for i in range(CUGO_number - cugo_range, CUGO_number + cugo_range + 1):
            context_ranges[parent_ID].add(i)

    headers = ["seqID", "parent_ID", "aa_length", "strand", f"{annotation_source}_ID", "CUGO_number", "no_TMH"]
    context_data = defaultdict(list)

    with ThreadPoolExecutor(max_workers=threads) as executor:
        futures = {
            executor.submit(fetch_parent_context, pid, numbers, annotation_source, db_path, BATCH_SIZE): pid
            for pid, numbers in context_ranges.items()
        }
        for future in tqdm(as_completed(futures), total=len(futures), desc="Fetching parent contexts"):
            parent_ID, rows = future.result()
            if rows:
                context_data[parent_ID].extend(rows)

    all_results = []
    for seqID, (parent_ID, target_cugo, strand) in target_contexts.items():
        results = process_target_context(
            target_id=seqID,
            parent_id=parent_ID,
            target_cugo=target_cugo,
            strand=strand,
            cugo_range=cugo_range,
            context_data=context_data,
            headers=headers,
            seq_idx=0,
        )
        all_results.extend(results)

    if all_results:
        write_context_output(all_results, annotation_source, output_file)
        logging.info(f"Context written to {output_file}")
        return output_file
    else:
        logging.info("No context data found.")
        return None



# ======================================
# FUNCTION DEFINITIONS FOR CUGO PLOTTING
# ======================================
def load_cugo_context(path: str):
    if not is_cugo_context_tsv(path):
        raise ValueError(f"Not a valid CUGO context TSV file: {path}")
    return pd.read_csv(path, sep='\t', na_values='', keep_default_na=False)

def extract_flanking_window(df: pd.DataFrame, upstream: int, downstream: int):
    flank_list = list(range(-upstream, downstream + 1))
    flank_str = [str(i) for i in flank_list]
    return df[flank_str]

def top_context(df: pd.DataFrame, annotation_columns: int):
    """
    Extracts top N most frequent values and their counts from each column.

    Args:
        df (pd.DataFrame): input dataframe to analyze
        annotation_columns (int): number of top values to extract per column

    Returns:
        tuple: (id_df, count_df) where:
            - id_df (pd.DataFrame): top N values for each column
            - count_df (pd.DataFrame): corresponding counts for each value
    """
    top_ids = [[] for _ in range(annotation_columns)]
    top_counts = [[] for _ in range(annotation_columns)]

    for col in df.columns:
        # get value counts for current column
        counts = df[col].value_counts()
        for i in range(annotation_columns):
            if i < len(counts):
                top_ids[i].append(counts.index[i])
                top_counts[i].append(counts.iloc[i])
            else:
                # fill with nan if fewer than annotation_columns values exist
                top_ids[i].append(np.nan)
                top_counts[i].append(np.nan)

    id_df = pd.DataFrame(top_ids, columns=df.columns)
    count_df = pd.DataFrame(top_counts, columns=df.columns)
    return id_df, count_df


def bin_by_size(cont: pd.DataFrame, length_bin_width: int):
    # Convert aa_length to numeric
    cont['aa_length'] = pd.to_numeric(cont['aa_length'], errors='coerce')

    positions = sorted(cont['position'].unique())

    # Determine bin edges for length histograms
    all_lengths = cont['aa_length'].dropna()
    max_len = all_lengths.max()
    bin_edges = np.arange(0, max_len + length_bin_width, length_bin_width)
    n_bins = len(bin_edges) - 1

    # Create histogram data for each position
    heat_data = np.zeros((n_bins, len(positions)))
    position_counts = []

    for col_idx, pos in enumerate(positions):
        values = cont[cont['position'] == pos]['aa_length'].dropna()
        hist, _ = np.histogram(values, bins=bin_edges)
        heat_data[:, col_idx] = hist
        position_counts.append(len(values))

    return heat_data, bin_edges, positions, position_counts


def compute_homogeneity_index(context_path: str,
                               upstream: int,
                               downstream: int,
                               length_bin_width: int,
                               window: int = 1) -> pd.DataFrame:
    """
    Computes per-position homogeneity index from binned length data.
    """
    cont = load_context_data(context_path, upstream, downstream)
    heat_data, bin_edges, positions, position_counts = bin_by_size(cont, length_bin_width)

    dist_df = pd.DataFrame(heat_data, index=bin_edges[:-1], columns=positions)
    mode_idx = dist_df.apply(lambda c: c.argmax())

    summary_df = pd.DataFrame({
        'sum': {col: dist_df[col].iloc[max(mode_idx[col] - window, 0):
                                        mode_idx[col] + window + 1].sum()
                for col in dist_df.columns},
        'total': {col: dist_df[col].sum() for col in dist_df.columns},
    })

    # for each position, compute sequence number at position divided by sequence number in position 0
    summary_df['relative sequence frequency'] = summary_df['total'] / summary_df.loc[0, 'total']

    # compute homogeneity index for each position
    summary_df['homogeneity'] = summary_df['sum'] / summary_df['total']

    return summary_df

def load_context_data(context_path: str,
                      upstream: int,
                      downstream: int):
    cont = pd.read_csv(context_path, sep='\t', dtype=str)
    cont['position'] = pd.to_numeric(cont['position'], errors='coerce')
    cont = cont[(cont['position'] >= -upstream) & (cont['position'] <= downstream)]

    return cont

def retrieve_top_annotations_per_position(cont: pd.DataFrame, annotation_columns: int, positions: list, annotation_source: str):
    top_ids = [[] for _ in range(annotation_columns)]
    top_counts = [[] for _ in range(annotation_columns)]

    for pos in positions:
        pos_data = cont[cont['position'] == pos]
        counts = pos_data[f'{annotation_source}_ID'].value_counts(dropna=False)  # include NA
        for i in range(annotation_columns):
            if i < len(counts):
                annotation_id = counts.index[i]
                top_ids[i].append(annotation_id)
                top_counts[i].append(counts.iloc[i])
            else:
                # Only append nothing if no real data in this rank
                top_ids[i].append(None)
                top_counts[i].append(None)

    return top_ids, top_counts

def plot_top_annotations_per_position(
        context_path: str,
        upstream: int,
        downstream: int,
        annotation_columns: int,
        annotation_source: str,
        save: bool = False,
        ax: plt.Axes = None,
        plot_path: str = None
):
    """
    Creates scatter plot showing top annotation categories at each genomic position.
    """
    title = f'Top {annotation_source}_IDs per position'

    if not is_cugo_context_tsv(context_path):
        raise ValueError(f"Not a valid CUGO context TSV file: {context_path}")

    # Load context data
    cont = load_context_data(context_path, upstream, downstream)

    positions = sorted(cont['position'].unique())

    # dynamically color by first 6 digits of md5 hash
    unique_annotations = cont[f'{annotation_source}_ID'].dropna().unique()
    annotation_color_map = {
        ann_id: '#' + hashlib.md5(str(ann_id).encode()).hexdigest()[:6]
        for i, ann_id in enumerate(unique_annotations)
    }

    # Extract top N annotations per position
    top_ids, top_counts = retrieve_top_annotations_per_position(cont, annotation_columns, positions, annotation_source)

    # X-position offsets for multiple ranks
    subtick_width = 0.8 / annotation_columns
    subtick_offset = (annotation_columns - 1) * subtick_width / 2

    x_pos, y_values, annotation_labels, point_colors = [], [], [], []
    all_xticks, all_xlabels = [], []

    if ax is None:
        width = max(8, int((upstream + downstream + 1) * annotation_columns * 0.6))
        fig, ax = plt.subplots(figsize=(width, 16/3))

    for pos_idx, pos in enumerate(positions):
        for rank in range(annotation_columns):
            annotation_id = top_ids[rank][pos_idx]
            count = top_counts[rank][pos_idx]

            if annotation_id is None or count is None:
                continue  # skip completely empty ranks

            x = pos + (rank * subtick_width) - subtick_offset
            x_pos.append(x)
            y_values.append(count)
            all_xticks.append(x)

            if pd.isna(annotation_id):
                annotation_labels.append('NA')
                point_colors.append('#cccccc')  # gray for NA
                all_xlabels.append('NA')
            else:
                annotation_labels.append(annotation_id)
                point_colors.append(annotation_color_map.get(annotation_id, '#aaaaaa'))
                all_xlabels.append(annotation_id)

    # Scatter plot
    ax.scatter(
        x_pos,
        y_values,
        color=point_colors,
        s=300,
        zorder=3,
        edgecolors='black',
        linewidths=0.7
    )

    # X-axis labels
    ax.set_xticks(all_xticks)
    ax.set_xticklabels(all_xlabels, rotation=90, fontsize=14, ha='center')

    # Vertical lines between positions
    for pos in positions[:-1]:
        ax.axvline(pos + 0.5, color='gray', linestyle='--', linewidth=0.7, zorder=1)

    # Position labels at top
    max_y = max([y for y in y_values if y is not None], default=0)
    label_offset = max_y * 0.05
    for pos in positions:
        ax.text(pos, max_y + label_offset, str(pos), ha='center', va='bottom',
                fontsize=16, fontweight='bold')

    # Axis limits and labels
    ax.set_ylim(-max_y * 0.05, max_y * 1.15)
    ax.set_xlim(positions[0] - 0.5, positions[-1] + 0.5)
    ax.set_xlabel('position', fontsize=18)
    ax.set_ylabel('Count', fontsize=18)
    ax.tick_params(axis='y', labelsize=16)
    ax.set_title(title, fontsize=20)

    # Save if requested
    if save and plot_path is not None:
        plt.savefig(plot_path, dpi=300, bbox_inches='tight')

    return positions, [pos + 0.5 for pos in positions[:-1]]


def plot_size_per_position(context_path: str,
                           upstream: int,
                           downstream: int,
                           title: str = 'Density of amino acid length per position',
                           annotation_columns: int = 3,
                           save: bool = False,
                           ax: Optional[plt.Axes] = None,
                           pos_boundaries: Optional[list] = None,
                           length_bin_width: int = 50,
                           length_ymax: int = None,
                           plot_path: str = None
                           ):
    """
    Creates 1D-density plot showing sequence length distribution across genomic positions.
    """
    if not is_cugo_context_tsv(context_path):
        raise ValueError(f"Not a valid CUGO context TSV file: {context_path}")

    cont = load_context_data(context_path, upstream, downstream)
    heat_data, bin_edges, positions, position_counts = bin_by_size(cont, length_bin_width)
    n_bins = len(bin_edges) - 1

    # Create figure if no axes provided
    if ax is None:
        width = max(8, int((upstream + downstream + 1) * annotation_columns * 0.6))
        fig, ax = plt.subplots(figsize=(width, 16/3))

    # Set up colormap and normalization
    cmap = matplotlib.colormaps['Blues']
    norm = Normalize(vmin=0, vmax=heat_data.max())

    # Draw heatmap rectangles
    rect_width = 0.8
    for col_idx, pos in enumerate(positions):
        for y in range(heat_data.shape[0]):
            val = heat_data[y, col_idx]
            color = cmap(norm(val))
            ax.add_patch(plt.Rectangle(
                (pos - rect_width / 2, y), rect_width, 1, color=color, linewidth=0
            ))

    # Add position boundaries if provided
    if pos_boundaries is not None:
        for boundary in pos_boundaries:
            ax.axvline(boundary, color='gray', linestyle='--', linewidth=0.7, zorder=1)

    # Set x-axis labels with position and count information
    ax.set_xlim(positions[0] - 0.5, positions[-1] + 0.5)
    xtick_labels = [f'{pos}\n(n={count})' for pos, count in zip(positions, position_counts)]
    ax.set_xticks(positions)
    ax.set_xticklabels(xtick_labels, fontsize=14)

    # Set y-axis range
    if length_ymax:
        n_bins = int(length_ymax / length_bin_width)

    ax.set_ylim(0, n_bins)

    # Set y-ticks at 0, middle, and maximum
    max_length = n_bins * length_bin_width
    ax.set_yticks([0, n_bins/2, n_bins])
    ax.set_yticklabels(['0', f'{int(max_length/2)}', f'{int(max_length)}'], fontsize=16)

    # Set axis labels and title
    ax.set_xlabel('position', fontsize=18)
    ax.set_ylabel(f'Length (bin size: {length_bin_width})', fontsize=18)
    ax.set_title(title, fontsize=20)

    if save:
        plt.savefig(plot_path, dpi=300, bbox_inches='tight')
    return norm, cmap


def plot_tmh_per_position(context_path: str,
                          upstream: int,
                          downstream: int,
                          title: str = 'Density of transmembrane helix count per position',
                          annotation_columns: int = 3,
                          save: bool = False,
                          ax: Optional[plt.Axes] = None,
                          pos_boundaries: Optional[list] = None,
                          tmh_max: int = None,
                          plot_path: str = None
                          ):
    """
    Creates 1D-density plot showing transmembrane helix count distribution across genomic positions.
    """
    if not is_cugo_context_tsv(context_path):
        raise ValueError(f"Not a valid CUGO context TSV file: {context_path}")

    cont = load_context_data(context_path, upstream, downstream)

    # Convert no_TMH to numeric
    cont['no_TMH'] = pd.to_numeric(cont['no_TMH'], errors='coerce')

    positions = sorted(cont['position'].unique())

    # Determine bin edges for TMH counts (integers)
    all_tmh = cont['no_TMH'].dropna()
    max_tmh = int(all_tmh.max())
    bin_edges = np.arange(0, max_tmh + 2, 1)  # bins for 0, 1, 2, ..., max_tmh
    n_bins = len(bin_edges) - 1

    # Create histogram data for each position
    heat_data = np.zeros((n_bins, len(positions)))
    position_counts = []

    for col_idx, pos in enumerate(positions):
        values = cont[cont['position'] == pos]['no_TMH'].dropna()
        hist, _ = np.histogram(values, bins=bin_edges)
        heat_data[:, col_idx] = hist
        position_counts.append(len(values))

    # Create figure if no axes provided
    if ax is None:
        width = max(8, int((upstream + downstream + 1) * annotation_columns * 0.6))
        fig, ax = plt.subplots(figsize=(width, 16/3))

    # Set up colormap and normalization
    cmap = matplotlib.colormaps['Reds']
    norm = Normalize(vmin=0, vmax=heat_data.max())

    # Draw heatmap rectangles
    rect_width = 0.8
    for col_idx, pos in enumerate(positions):
        for y in range(heat_data.shape[0]):
            val = heat_data[y, col_idx]
            color = cmap(norm(val))
            ax.add_patch(plt.Rectangle(
                (pos - rect_width / 2, y), rect_width, 1, color=color, linewidth=0
            ))

    # Add position boundaries if provided
    if pos_boundaries is not None:
        for boundary in pos_boundaries:
            ax.axvline(boundary, color='gray', linestyle='--', linewidth=0.7, zorder=1)

    # Set x-axis labels with position and count information
    ax.set_xlim(positions[0] - 0.5, positions[-1] + 0.5)
    xtick_labels = [f'{pos}\n(n={count})' for pos, count in zip(positions, position_counts)]
    ax.set_xticks(positions)
    ax.set_xticklabels(xtick_labels, fontsize=14)

    # Set y-axis range
    if tmh_max:
        n_bins = min(tmh_max, n_bins)

    ax.set_ylim(0, n_bins)

    # Set y-ticks at 0, middle, and maximum (showing actual TMH values)
    ax.set_yticks([0, n_bins/2, n_bins])
    ax.set_yticklabels(['0', f'{int(n_bins/2)}', f'{int(n_bins)}'], fontsize=16)

    # Set axis labels and title
    ax.set_xlabel('position', fontsize=18)
    ax.set_ylabel('Transmembrane helix count', fontsize=18)
    ax.set_title(title, fontsize=20)

    if save:
        plt.savefig(plot_path, dpi=300, bbox_inches='tight')

    return norm, cmap

def cugo_plot(context_path: str,
              upstream: int,
              downstream: int,
              output: str,
              annotation_source: str = 'COG',
              annotation_columns: int = 3,
              cugo: bool = False,
              size: bool = False,
              tmh: bool = False,
              all_plots: bool = False,
              length_bin_width: int = 50,
              length_ymax: int = None,
              tmh_max: int = None,
              svg: bool = False,
              force: bool = False,
              db_path: str = None
              ):
    """
    Generate plots for genomic context analysis: annotation distribution, protein size, and TMH counts.

    Args:
        context_path: Path to context TSV file
        upstream: Number of positions upstream of the target protein
        downstream: Number of positions downstream of the target protein
        output: Output directory for plots
        annotation_source: Annotation source: COG, KEGG, Pfam (default: COG)
        annotation_columns: Number of most prevalent annotations to display per position (default: 3)
        cugo: Whether to generate annotation-only plot
        size: Whether to generate size-only plot
        tmh: Whether to generate TMH-only plot
        all_plots: Whether to generate combined plot
        length_bin_width: Bin width for size plots (default: 50)
        length_ymax: Y-axis upper limit for size plots
        tmh_max: Y-axis upper limit for TMH plots
        svg: Generate plot in SVG format
        force: Whether to overwrite existing files
        db_path: Path to SQLite database; if it exists, the top annotations YAML is written for the same window
    """
    if f'{annotation_source}_ID' not in ANNOTATION_COLUMNS:
        raise ValueError('Invalid annotation source. Please select one of the following: COG, KEGG, Pfam')

    if upstream < 0 or downstream < 0:
        raise ValueError('upstream and downstream must not be negative')

    if not (all_plots or cugo or size or tmh):
        raise ValueError(f'No output plot format chosen please select: --all, --cugo, --size, --tmh')

    dataset_name = determine_dataset_name(context_path, '.', 0, '_context')

    # generate annotation-only plot
    if cugo:
        logger.info(f'Plotting top {annotation_columns} annotations per position.')
        if svg:
            cugo_plot_path = ensure_path(output, f'{dataset_name}_cugo_only.svg', force=force)
        else:
            cugo_plot_path = ensure_path(output, f'{dataset_name}_cugo_only.png', force=force)

        plot_top_annotations_per_position(context_path=context_path, upstream=upstream,
                                   downstream=downstream, annotation_source=annotation_source, annotation_columns=annotation_columns, save=True,
                                   plot_path=cugo_plot_path)
        (logger.info
         (f"Plot saved to {cugo_plot_path}"))


    # generate size-only plot
    if size:
        if svg:
            size_plot_path = ensure_path(output, f'{dataset_name}_size_only.svg', force=force)
        else:
            size_plot_path = ensure_path(output, f'{dataset_name}_size_only.png', force=force)

        norm_size, cmap_size = plot_size_per_position(context_path=context_path, upstream=upstream,
                                                      downstream=downstream, annotation_columns=annotation_columns, save=True, length_bin_width=length_bin_width,
                                                      plot_path=size_plot_path, length_ymax=length_ymax)
        logger.info(f"Plot saved to {size_plot_path}")


    # generate tmh-only plot
    if tmh:
        if svg:
            tmh_plot_path = ensure_path(output, f'{dataset_name}_tmh_only.svg', force=force)
        else:
            tmh_plot_path = ensure_path(output, f'{dataset_name}_tmh_only.png', force=force)

        norm_tmh, cmap_tmh = plot_tmh_per_position(context_path=context_path, upstream=upstream,
                                                   downstream=downstream, annotation_columns=annotation_columns, save=True, tmh_max=tmh_max,
                                                   plot_path=tmh_plot_path)
        logger.info(f"Plot saved to {tmh_plot_path}")


    # generate combined plot
    if all_plots:
        logger.info(f'Plotting top {annotation_columns} annotations per position.')
        if svg:
            all_plot_path = ensure_path(output, f'{dataset_name}_cugo.svg', force=force)
        else:
            all_plot_path = ensure_path(output, f'{dataset_name}_cugo.png', force=force)

        # calculate dynamic figure width
        width = max(8, int((upstream + downstream + 1) * annotation_columns * 0.6))
        figsize = (width, 16)

        # Create figure with gridspec for colorbar columns
        fig = plt.figure(figsize=figsize)
        gs = fig.add_gridspec(3, 2,
                              width_ratios=[20, 1],
                              height_ratios=[1, 1, 1],
                              hspace=0.7,
                              wspace=0.05)

        ax1 = fig.add_subplot(gs[0, 0])  # annotation plot
        ax2 = fig.add_subplot(gs[1, 0])  # Size plot
        cbar_ax1 = fig.add_subplot(gs[1, 1])  # Colorbar for size
        ax3 = fig.add_subplot(gs[2, 0])  # TMH plot
        cbar_ax2 = fig.add_subplot(gs[2, 1])  # Colorbar for TMH

        # plot top annotation per position
        pos_centers, pos_boundaries = plot_top_annotations_per_position(
            context_path=context_path,
            upstream=upstream,
            downstream=downstream,
            annotation_source=annotation_source,
            annotation_columns=annotation_columns,
            ax=ax1,
        )

        # plot protein size distribution
        norm_size, cmap_size = plot_size_per_position(
            context_path=context_path,
            upstream=upstream,
            downstream=downstream,
            title='Density of amino acid length per position',
            ax=ax2,
            pos_boundaries=pos_boundaries,
            length_bin_width=length_bin_width,
            length_ymax=length_ymax
        )

        # plot TMH distribution
        norm_tmh, cmap_tmh = plot_tmh_per_position(
            context_path=context_path,
            upstream=upstream,
            downstream=downstream,
            title='Density of transmembrane helix count per position',  # Fixed typo
            ax=ax3,
            pos_boundaries=pos_boundaries,
            tmh_max=tmh_max
        )

        ax1.tick_params(labelbottom=True)

        for ax in [ax1, ax2, ax3]:
            ax.set_aspect('auto')

        norm_fraction = Normalize(vmin=0, vmax=1)

        sm_size = ScalarMappable(norm=norm_fraction, cmap=cmap_size)
        sm_size.set_array([])
        cbar1 = plt.colorbar(sm_size, cax=cbar_ax1)
        cbar1.set_label('Relative density', fontsize=14)
        cbar1.ax.tick_params(labelsize=12)

        sm_tmh = ScalarMappable(norm=norm_fraction, cmap=cmap_tmh)
        sm_tmh.set_array([])
        cbar2 = plt.colorbar(sm_tmh, cax=cbar_ax2)
        cbar2.set_label('Relative density', fontsize=14)
        cbar2.ax.tick_params(labelsize=12)

        plt.savefig(all_plot_path, dpi=300, bbox_inches='tight')
        logger.info(f"Plot saved to {all_plot_path}")

def fetch_annotation_definitions(db_path: str, annotation_source: str, annotation_ids: set):
    table_name = f"{annotation_source.lower()}_data"
    definition_column = f"{annotation_source}_definition"

    with sqlite3.connect(db_path) as conn:
        placeholders = ', '.join('?' for _ in annotation_ids)
        rows = conn.execute(f"""
            SELECT {annotation_source}_ID, {definition_column}
            FROM {table_name}
            WHERE {annotation_source}_ID IN ({placeholders})
        """, list(annotation_ids)).fetchall()

    return {annotation_id: definition for annotation_id, definition in rows}

def annotation_definitions_available(db_path: str, annotation_source: str) -> bool:
    table_name = f"{annotation_source.lower()}_data"
    definition_column = f"{annotation_source}_definition"

    with sqlite3.connect(db_path) as conn:
        table_exists = conn.execute(
            "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = ?", (table_name,)
        ).fetchone()
        if not table_exists:
            return False
        has_definitions = conn.execute(
            f"SELECT 1 FROM {table_name} WHERE {definition_column} IS NOT NULL LIMIT 1"
        ).fetchone()

    return has_definitions is not None

def cugo_yaml(context_path: str,
             upstream: int,
             downstream: int,
             db_path: str,
             output: str,
             annotation_source: str,
             annotation_columns: int = 3,
             force: bool = False
             ):
    if not annotation_definitions_available(db_path, annotation_source):
        logger.warning(f"No {annotation_source} definitions in database, skipping top annotations YAML")
        return None

    dataset_name = determine_dataset_name(context_path, '.', 0, '_context')
    top_annotations_path = ensure_path(output, f'{dataset_name}_top{annotation_columns}.yaml', force=force)

    cont = load_context_data(context_path, upstream, downstream)

    positions = sorted(cont['position'].unique())

    top_ids, top_counts = retrieve_top_annotations_per_position(cont, annotation_columns, positions, annotation_source)

    unique_ids = {annotation_id for rank in top_ids for annotation_id in rank
                  if annotation_id is not None and not pd.isna(annotation_id)}

    definitions = fetch_annotation_definitions(db_path, annotation_source, unique_ids)

    top_annotations = {}
    for pos_idx, pos in enumerate(positions):
        position_annotations = {}
        for rank in range(annotation_columns):
            annotation_id = top_ids[rank][pos_idx]
            if annotation_id is None:
                continue
            if pd.isna(annotation_id):
                annotation_id = 'NA'
            count = int(top_counts[rank][pos_idx])
            definition = definitions.get(annotation_id)
            position_annotations[annotation_id] = f"{definition} | n={count}" if definition else f"n={count}"
        top_annotations[int(pos)] = position_annotations

    with open(top_annotations_path, 'w') as f:
        yaml.dump(top_annotations, f, sort_keys=False, default_flow_style=False, width=float('inf'))
    logger.info(f"Top {annotation_columns} annotations saved to {top_annotations_path}")

    return top_annotations_path


# ======================================
# CUGO COMMAND LINE WORKFLOW
# ======================================

def cugo(db_path: str,
         fasta: str,
         id_list: str,
         output_dir: str,
         upstream: int,
         downstream: int,
         cugo_range: int = 0,
         annotation_source: str = 'COG',
         annotation_columns: int = 3,
         threads: int = 1,
         svg: bool = False,
         force: bool = False,
         length_bin_width: int = 50,
         length_ymax: int = None,
         tmh_max: int = None,
         export: bool = False,
         export_dir: str = None,
         export_annotation: bool = True,
         homogeneity_threshold: float = 0.75,
         homogeneity_window: int = 1,
         sequence_frequency_threshold: float = 0.75,
         keep: bool = False):
    """
    Complete CUGO workflow: generate context data and create comprehensive plots.

    Args:
        db_path: Path to CUGO file
        output_dir: Directory for output files
        upstream: Number of positions upstream of the target protein
        downstream: Number of positions downstream of the target protein
        cugo_range: Number of adjacent CUGO units to include on each side of the target's CUGO unit (default: 0)
        annotation_source: Annotation source: COG, KEGG, Pfam (default: COG)
        annotation_columns: Number of most prevalent annotations to display per position (default: 3)
        threads: Number of threads (default: 1).
        svg: Generate plot in SVG format.
        force: Whether to overwrite existing files
        fasta: Optional path to FASTA file
        length_bin_width: Bin width for size plots (default: 50)
        length_ymax: Y-axis upper limit for size plots
        tmh_max: Y-axis upper limit for TMH plots
        export: Whether to automatically export a FASTA file for each position whose
            homogeneity and relative sequence frequency pass their thresholds
        export_dir: Directory for automatically exported FASTA files (default: output_dir)
        export_annotation: Whether to export each position into its own subdirectory named
            {dataset}_{position}_{most prevalent annotation} within export_dir
        homogeneity_threshold: Minimum homogeneity index required for automatic export
            (required when export=True; suggested value: 0.75)
        homogeneity_window: Number of size bins on either side of the modal bin counted as
            "homogeneous" when computing the homogeneity index (default: 1)
        sequence_frequency_threshold: Minimum sequence frequency, relative to position 0,
            required for automatic export (required when export=True; suggested value: 0.75)
        keep: Keep intermediate files produced by filtering exported positions if True

    Returns:
        tuple: (context_file_path, plot_file_path)
    """
    if f'{annotation_source}_ID' not in ANNOTATION_COLUMNS:
        raise ValueError('Invalid annotation source. Please select one of the following: COG, KEGG, Pfam')

    if upstream < 0 or downstream < 0:
        raise ValueError('upstream and downstream must not be negative')

    if cugo_range < 0:
        raise ValueError('cugo_range must not be negative')

    if export and (homogeneity_threshold is None or sequence_frequency_threshold is None):
        raise ValueError(
            "homogeneity_threshold and sequence_frequency_threshold are required when export=True "
            "(suggested value for both: 0.75)"
        )

    # generate context data
    context_file = context(
        fasta=fasta,
        id_list=id_list,
        db_path=db_path,
        annotation_source=annotation_source,
        cugo_range=cugo_range,
        output_dir=output_dir,
        threads=threads,
        force=force
    )

    if context_file is None:
        logger.error("Context generation failed - no plots will be created")
        return None, None

    homogeneity_df = compute_homogeneity_index(
        context_file, upstream, downstream, length_bin_width, window=homogeneity_window
    )
    if export and export_annotation:
        dataset_name = determine_dataset_name(context_file, '.', 0, '_context')
        cont = load_context_data(context_file, upstream, downstream)
        positions = list(homogeneity_df.index)
        top_ids, _ = retrieve_top_annotations_per_position(cont, 1, positions, annotation_source)
        top_annotations = {
            position: 'NA' if top_id is None or pd.isna(top_id) else top_id
            for position, top_id in zip(positions, top_ids[0])
        }

    homogeneous_positions = set()
    for position, data in homogeneity_df.iterrows():
        if (data['relative sequence frequency'] >= sequence_frequency_threshold
                and data['homogeneity'] > homogeneity_threshold):
            homogeneous_positions.add(position)
            if export:
                position_dir = export_dir or output_dir
                if export_annotation:
                    position_dir = str(Path(position_dir) / f'{dataset_name}_{position}_{top_annotations[position]}')
                cugo_select(context_file, position, db_path, position_dir, threads, filter_seqs=True, force=force, keep=keep)

    # create gene arrow plot for homogeneous positions
    if homogeneous_positions:
        cugo_arrow_plot(
            context_path=context_file,
            upstream=max(0, -min(homogeneous_positions)),
            downstream=max(0, max(homogeneous_positions)),
            output=output_dir,
            annotation_source=annotation_source,
            length_bin_width=length_bin_width,
            force=force
        )
    else:
        logger.warning("No homogeneous positions found - no arrow plot will be created")

    # create comprehensive plots
    cugo_plot(
        context_path=context_file,
        upstream=upstream,
        downstream=downstream,
        annotation_columns=annotation_columns,
        output=output_dir,
        annotation_source=annotation_source,
        all_plots=True,
        length_bin_width=length_bin_width,
        length_ymax=length_ymax,
        tmh_max=tmh_max,
        svg=svg,
        force=force
    )

    cugo_yaml(
        context_path=context_file,
        upstream=upstream,
        downstream=downstream,
        db_path=db_path,
        output=output_dir,
        annotation_source=annotation_source,
        annotation_columns=annotation_columns,
        force=force
    )

    # determine plot file path
    dataset_name = determine_dataset_name(context_file, '.', 0, '_context')
    if svg:
        plot_file = f"{dataset_name}_cugo.svg"
    else:
        plot_file = f"{dataset_name}_cugo.png"

    return context_file, plot_file

def cugo_arrow_plot(context_path: str,
                    upstream: int,
                    downstream: int,
                    output: str,
                    annotation_source: str,
                    length_bin_width: int = 50,
                    force: bool = False):
    # arrow style without broad head
    # color by annotation
    # label at 45° sloping downward to accommodate shorter genes
    dataset_name = determine_dataset_name(context_path, '.', 0, '_context')
    arrow_plot_path = ensure_path(output, f'{dataset_name}_cugo_arrow.svg', force=force)

    # Load context data
    cont = load_context_data(context_path, upstream, downstream)

    # get bin with highest number of sequences for each position
    heat_data, bin_edges, positions, position_counts = bin_by_size(cont, length_bin_width)
    size_mode_idx = heat_data.argmax(axis=0)
    size_mode_lower = bin_edges[size_mode_idx]
    size_mode_upper = bin_edges[size_mode_idx + 1]
    arrow_lengths = [int((size_mode_lower[i] + size_mode_upper[i]) / 2) for i in range(len(size_mode_idx))]

    positions = sorted(cont['position'].unique())

    if f'{annotation_source}_ID' not in cont.columns:
        raise ValueError(f"No {annotation_source} annotation found in {context_path}")

    # get top annotation per position
    top_ids, top_counts = retrieve_top_annotations_per_position(cont, 1, positions, annotation_source)

    gene_context_length = 0

    fig, ax = plt.subplots(figsize=(10, 3))
    arrow_height = 0.4
    head_w = 0.4
    head_l = 100

    for i, position in enumerate(positions):
        start = gene_context_length
        arrow_length = arrow_lengths[i]
        arrow_annotation = top_ids[0][i]
        if pd.isna(arrow_annotation):
            facecolor = '#cccccc'
        else:
            facecolor = '#' + hashlib.md5(str(arrow_annotation).encode()).hexdigest()[:6]

        arrow = mpatches.FancyArrow(
            x=start,
            y=1,
            dx=arrow_length,
            dy=0,
            width=arrow_height,
            head_width=head_w,
            head_length=head_l,
            length_includes_head=True,
            facecolor=facecolor,
            edgecolor='black',
            linewidth=1.2
        )

        annotation_centre = start + max(arrow_length - head_l, 0) / 2
        position_centre = start + max(arrow_length - head_l, 0) / 2
        ax.text(annotation_centre, 1.025 + arrow_height / 2, arrow_annotation, rotation=-45, ha='right', rotation_mode='anchor')
        ax.text(position_centre, 0.9 - arrow_height / 2 - 0.1, str(position), ha='center')

        ax.add_patch(arrow)
        gene_context_length += arrow_length

    ax.set_xlim(-head_l, gene_context_length + head_l)
    ax.set_ylim(0, 2)
    ax.axis('off')

    plt.tight_layout()
    plt.savefig(arrow_plot_path, dpi=300, bbox_inches='tight')
    plt.close(fig)
    logger.info(f"Plot saved to {arrow_plot_path}")

def cugo_select(context_path: str,
             position: int,
             db_path: str,
             output: str,
             threads: int,
             filter_seqs: bool = False,
             force: bool = False,
             keep: bool = False):
    if not is_cugo_context_tsv(context_path):
        raise ValueError(f"Not a valid CUGO context TSV file: {context_path}")

    dataset_name = determine_dataset_name(context_path, '.', 0, '_context')
    output_path = ensure_path(output, f'{dataset_name}_{position}.faa', force=force)

    # load context data
    df = pd.read_csv(context_path, sep='\t')

    # filter to specified position
    pos_data = df[df['position'] == position]

    # get unique seqIDs
    seq_ids = pos_data['seqID'].dropna().unique().tolist()

    select_fasta = retrieve_sequences_from_db(seq_ids, output_path, db_path)

    if filter_seqs:
        logger.info(f"Filtering {select_fasta}")
        filtered_output, intermediate_results = filter(select_fasta, db_path, output, threads, force=force)

        if not keep and intermediate_results:
            logger.info("Cleaning up intermediate files")
            for key, filepath in intermediate_results.items():
                try:
                    file_path = Path(filepath)
                    if file_path.exists():
                        file_path.unlink()
                        logger.debug(f"Deleted {filepath}")
                except Exception as e:
                    logger.warning(f"Failed to delete {filepath}: {e}")

        return filtered_output
    else:
        return select_fasta




