import logging
from pathlib import Path
from collections import Counter

import pandas as pd

from aastk.util import (
    count_fasta_sequences,
    read_fasta_to_dict,
    run_diamond_alignment,
    ensure_path,
    determine_dataset_name,
    map_reference_positions
)

logger = logging.getLogger(__name__)


def motif_positions(positions_file: str, reference_seq: str) -> list:
    """
    Read and validate motif positions.

    Args:
        positions_file (str): motif positions file
        reference_seq (str): reference sequence

    Returns:
        position_list (list): validated reference positions
    """
    position_list = []

    with open(positions_file) as file:
        for line in file:
            position = line.strip().upper()

            if not position:
                continue

            if len(position) < 2 or not position[1:].isdigit():
                raise ValueError(f"Invalid motif position: {position}")

            aa = position[0]
            number = int(position[1:])

            if number < 1 or number > len(reference_seq):
                raise ValueError(
                    f"Position {number} is outside the reference sequence."
                )

            if reference_seq[number - 1] != aa:
                raise ValueError(
                    f"Amino acid at position {number} does not match "
                    "the reference sequence."
                )

            if number in position_list:
                raise ValueError(f"Duplicate motif position: {number}")

            position_list.append(number)

    if not position_list:
        raise ValueError("No motif positions provided.")

    return position_list


def extract_motif_variants(mapping: dict, positions: list) -> dict:
    """
    Extract amino acids at motif positions.

    Args:
        mapping (dict): mapped reference positions
        positions (list): motif positions

    Returns:
        variants (dict): amino acids at motif positions
    """
    variants = {}

    for position in positions:
        variants[position] = mapping.get(position, "not_covered")

    return variants


def count_motif_variants(all_variants, positions: list) -> dict:
    """
    Count amino acid variants at motif positions.

    Args:
        all_variants: motif variants of all proteins
        positions (list): motif positions

    Returns:
        counts (dict): variant counts per position
    """
    counts = {}

    for position in positions:
        counts[position] = Counter(
            variants[position] for variants in all_variants
        )

    return counts


def motif_table(counts: dict,
                reference_seq: str,
                total_sequences: int) -> pd.DataFrame:
    """
    Calculate variant frequencies and coverage.

    Args:
        counts (dict): variant counts per position
        reference_seq (str): reference sequence
        total_sequences (int): number of input sequences

    Returns:
        pd.DataFrame: variant frequencies and coverage
    """
    rows = []

    for position, variants in counts.items():
        covered = total_sequences - variants.get("not_covered", 0)
        residues = covered - variants.get("-", 0)

        for aa, count in sorted(variants.items()):
            frequency = (
                count / residues * 100
                if residues and aa not in ("-", "not_covered")
                else None
            )

            rows.append({
                "position": position,
                "reference_aa": reference_seq[position - 1],
                "variant": aa,
                "count": count,
                "frequency_percent": frequency,
                "dataset_percent": count / total_sequences * 100,
                "coverage_percent": covered / total_sequences * 100
            })

    return pd.DataFrame(rows)


def motif_search(fasta: str,
                 reference_fasta: str,
                 positions: str,
                 output: str = None,
                 threads: int = 1,
                 force: bool = False,
                 keep: bool = False) -> pd.DataFrame:
    """
    Identify amino acid variants at functional positions.

    Args:
        fasta (str): input FASTA file
        reference_fasta (str): reference FASTA file
        positions (str): motif positions file
        output (str): output directory
        threads (int): number of threads
        force (bool): overwrite existing files
        keep (bool): keep intermediate files

    Returns:
        table (pd.DataFrame): variant frequencies and coverage
    """

    # =====================================
    # Reference and motif position validation
    # =====================================
    if count_fasta_sequences(reference_fasta) != 1:
        raise ValueError(
            "Reference FASTA must contain exactly one sequence."
        )

    reference_seq = next(
        iter(read_fasta_to_dict(reference_fasta).values())
    ).upper()

    if not reference_seq:
        raise ValueError("Reference sequence is empty.")

    positions = motif_positions(positions, reference_seq)

    # ===============================
    # Read dataset protein IDs
    # ===============================
    total_sequences = count_fasta_sequences(fasta)

    if total_sequences == 0:
        raise ValueError("Input FASTA contains no sequences.")

    protein_ids = [
        header.split()[0]
        for header in read_fasta_to_dict(fasta)
    ]

    if len(set(protein_ids)) != total_sequences:
        raise ValueError("Protein IDs must be unique.")

    prefix = determine_dataset_name(fasta, ".", 0)

    logger.info(f"Input sequences: {total_sequences}")
    logger.info(f"Motif positions: {positions}")

    # ===============================
    # Output file path setup
    # ===============================
    variants_path = ensure_path(
        output, f"{prefix}_motif_variants.tsv", force=force
    )

    frequencies_path = ensure_path(
        output, f"{prefix}_motif_frequencies.tsv", force=force
    )

    combinations_path = ensure_path(
        output, f"{prefix}_motif_combinations.tsv", force=force
    )

    # ===============================
    # DIAMOND alignment
    # ===============================
    alignment_file = run_diamond_alignment(
        fasta=fasta,
        align_subset=reference_fasta,
        subset_size=1,
        threads=threads,
        blast_columns=[
            "qseqid",
            "sstart",
            "qseq_gapped",
            "sseq_gapped",
            "bitscore"
        ],
        output=output,
        force=force
    )

    # ===============================
    # Initialize motif variants
    # ===============================
    protein_variants = {
        protein_id: extract_motif_variants({}, positions)
        for protein_id in protein_ids
    }

    best_scores = {}

    # =====================================
    # Reference mapping and variant extraction
    # =====================================
    with open(alignment_file) as file:
        for line in file:
            query_id, sstart, query_aligned, reference_aligned, score = (
                line.strip().split("\t")
            )

            if query_id not in protein_variants:
                raise ValueError(f"Unknown protein ID: {query_id}")

            score = float(score)

            # Keep the highest-scoring alignment per protein
            if query_id in best_scores:
                if score <= best_scores[query_id]:
                    continue

            mapping = map_reference_positions(
                query_aligned,
                reference_aligned,
                int(sstart)
            )

            protein_variants[query_id] = extract_motif_variants(
                mapping, positions
            )

            best_scores[query_id] = score

    logger.info(f"Aligned sequences: {len(best_scores)}")
    logger.info(
        f"Unaligned sequences: {total_sequences - len(best_scores)}"
    )

    # ===============================
    # Count amino acid variants
    # ===============================
    counts = count_motif_variants(
        protein_variants.values(), positions
    )

    # ===============================
    # Create per-protein motif table
    # ===============================
    variants_df = pd.DataFrame.from_dict(
        protein_variants,
        orient="index"
    ).reindex(columns=positions)

    variants_df.columns = [
        f"{reference_seq[position - 1]}{position}"
        for position in positions
    ]

    variants_df.index.name = "protein_id"

    variants_df["motif"] = [
        "".join(
            "?" if variants[position] == "not_covered"
            else variants[position]
            for position in positions
        )
        for variants in protein_variants.values()
    ]

    variants_df.to_csv(variants_path, sep="\t")

    # ===============================
    # Variant frequencies and coverage
    # ===============================
    table = motif_table(counts, reference_seq, total_sequences)

    table.to_csv(
        frequencies_path,
        sep="\t",
        index=False,
        float_format="%.4f"
    )

    # ===============================
    # Motif combination frequencies
    # ===============================
    motif_counts = Counter(variants_df["motif"])

    combinations_df = pd.DataFrame(
        motif_counts.most_common(),
        columns=["motif", "count"]
    )

    combinations_df["frequency_percent"] = (
        combinations_df["count"] / total_sequences * 100
    )

    combinations_df.to_csv(
        combinations_path,
        sep="\t",
        index=False,
        float_format="%.4f"
    )

    # ===============================
    # Remove intermediate files
    # ===============================
    if not keep:
        Path(alignment_file).unlink(missing_ok=True)
        Path(f"{alignment_file}_dmnd.dmnd").unlink(missing_ok=True)

    logger.info(f"Motif variants saved to: {variants_path}")
    logger.info(f"Motif frequencies saved to: {frequencies_path}")
    logger.info(f"Motif combinations saved to: {combinations_path}")

    return table
