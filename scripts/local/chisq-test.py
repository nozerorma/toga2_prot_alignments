#!/usr/bin/env python3

import argparse
import pandas as pd
from Bio import AlignIO
from Bio.Align import MultipleSeqAlignment
from scipy.stats import chi2_contingency
import numpy as np
import os

def load_protein_alignments(input_file):
    """
    Load the protein alignment data from a file.
    Assumes the file is in a format readable by Biopython (e.g., FASTA).

    Args:
        input_file (str): Path to the alignment file.

    Returns:
        MultipleSeqAlignment: An alignment object containing the sequences.
    """
    alignments = AlignIO.read(input_file, "fasta")  # Adjust the format if necessary
    return alignments

def count_codon_types(aln):
    """
    Count the number of well-aligned and ambiguous codons for each sequence.

    Args:
        aln (MultipleSeqAlignment): The sequence alignment object.

    Returns:
        pd.DataFrame: A DataFrame with counts of well-aligned and ambiguous codons for each sequence.
    """
    # Define what constitutes ambiguous codons (e.g., N, -, X)
    ambiguous_chars = {"N", "-", "X"}

    counts = {
        "well_aligned": [],
        "ambiguous": [],
    }

    # Iterate over each sequence in the alignment
    for record in aln:
        seq = str(record.seq)
        well_aligned_count = 0
        ambiguous_count = 0

        # Iterate through the sequence in codons (3-base pairs at a time)
        for i in range(0, len(seq) - 2, 3):
            codon = seq[i:i+3]
            if any(char in ambiguous_chars for char in codon):
                ambiguous_count += 1
            else:
                well_aligned_count += 1

        counts["well_aligned"].append(well_aligned_count)
        counts["ambiguous"].append(ambiguous_count)

    # Return a DataFrame with the counts, indexed by sequence ID
    return pd.DataFrame(counts, index=[record.id for record in aln])

def chi2test(df):
    """
    Perform a one-sided chi-square test to detect species with excess ambiguous codons.

    Each species is tested against the rest of the alignment (leave-one-out 2x2 contingency).
    Species already below the background proportion are assigned p=1.0 without testing.

    Args:
        df (pd.DataFrame): DataFrame with counts of well-aligned and ambiguous codons.

    Returns:
        pd.DataFrame: A DataFrame containing the proportion of ambiguous codons and p-values.
    """
    df = df.copy()
    df['total'] = df['well_aligned'] + df['ambiguous']
    df['ambiguous_proportion'] = df['ambiguous'] / df['total']

    total_well = df['well_aligned'].sum()
    total_amb = df['ambiguous'].sum()

    p_values = []

    for idx, row in df.iterrows():
        w_i = row['well_aligned']
        a_i = row['ambiguous']
        n_i = w_i + a_i

        w_rest = total_well - w_i
        a_rest = total_amb - a_i
        n_rest = w_rest + a_rest

        p_i = a_i / n_i
        p_rest = a_rest / n_rest if n_rest > 0 else np.nan

        # One-sided: species with fewer ambiguous codons than background are not flagged
        if np.isnan(p_rest) or p_i <= p_rest:
            p_values.append(1.0)
            continue

        table = np.array([[w_i, a_i],
                          [w_rest, a_rest]])
        _, p, _, _ = chi2_contingency(table, correction=False)
        p_values.append(p)

    return pd.DataFrame({
        "Ambiguous_Proportion": df['ambiguous_proportion'],
        "p-value": p_values
    }, index=df.index)

def filter_alignments(aln, p_values, threshold=0.05):
    """
    Remove sequences with significantly MORE ambiguous codons than the rest of the alignment.

    Directionality is enforced upstream in chi2test: sequences already below the leave-one-out
    background proportion are assigned p=1.0 and are never removed here. Only sequences with
    p < threshold (i.e., excess ambiguity relative to the rest) are discarded.

    Args:
        aln (MultipleSeqAlignment): The original alignment.
        p_values (pd.DataFrame): Output of chi2test, with columns Ambiguous_Proportion and p-value.
        threshold (float): Significance threshold (default 0.05). Sequences with p < threshold
                           are removed.

    Returns:
        MultipleSeqAlignment: Filtered alignment retaining only sequences that pass.
        pd.DataFrame: Removed sequences with their ambiguous proportion and p-value.
    """
    filtered_records = []
    removed_species = []

    # Iterate over each sequence in the alignment
    for record in aln:
        p_value = p_values.at[record.id, 'p-value']

        # Ensure p_value is a scalar, not a Series
        if isinstance(p_value, pd.Series):
            p_value = p_value.iloc[0]

        # Directionality is already enforced in chi2test (p=1.0 for below-background species).
        # Remove only sequences with significantly MORE ambiguous codons than the rest.
        if p_value < threshold:
            removed_species.append({
                "species": record.id,
                "Ambiguous_Proportion": p_values.at[record.id, 'Ambiguous_Proportion'],
                "p-value": p_value
            })
        else:
            filtered_records.append(record)

    # Return the filtered alignment and the DataFrame of removed species
    removed_df = pd.DataFrame(removed_species)
    return MultipleSeqAlignment(filtered_records), removed_df

def save_alignment(alignment, output_file):
    """
    Save the filtered alignment to a file.

    Args:
        alignment (MultipleSeqAlignment): The alignment to save.
        output_file (str): Path to the output file.
    """
    AlignIO.write(alignment, output_file, "fasta")

def main(input_file, output_alignment_file, output_test_file, output_removed_file):
    """
    Main function to load data, analyze, and save results.

    Args:
        input_file (str): Path to the input alignment file.
        output_alignment_file (str): Path to save the filtered alignment.
        output_test_file (str): Path to save the chi-square test results.
        output_removed_file (str): Path to save the report of removed species.
    """
    # Load protein alignment data
    alignments = load_protein_alignments(input_file)

    # Count codon types (well-aligned and ambiguous)
    codon_counts_df = count_codon_types(alignments)

    # Perform chi-square test on the codon counts
    chi2_results = chi2test(codon_counts_df)

    # Save the chi-square test results to a CSV file
    chi2_results.to_csv(output_test_file, index=True)

    # Filter alignments based on p-value threshold
    filtered_alignment, removed_species_df = filter_alignments(alignments, chi2_results)

    # Save the filtered alignment to a file
    save_alignment(filtered_alignment, output_alignment_file)

    # Save the report of removed species, if any were removed
    if not removed_species_df.empty:
        removed_species_df.to_csv(output_removed_file, index=False)
        print(f"Removed species report saved to {output_removed_file}")

    print(f"Chi-square test results saved to {output_test_file}")
    print(f"Filtered alignment saved to {output_alignment_file}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Perform chi-square test on gene alignment data and filter species based on p-values")
    parser.add_argument("-i", "--input", required=True, help="Input alignment file")
    parser.add_argument("-o", "--output", required=True, help="Output file for pruned alignment")
    parser.add_argument("-ot", "--output_test", required=True, help="Output file for chi test results")
    parser.add_argument("-or", "--output_removed", required=True, help="Output file for removed species report")

    args = parser.parse_args()

    main(args.input, args.output, args.output_test, args.output_removed)
