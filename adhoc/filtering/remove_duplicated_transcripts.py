import os
from Bio import AlignIO
import argparse

def list_msa_files(dir_path):
    """List all MSA files in the given directory."""
    msa_files = []
    for msa_file in os.listdir(dir_path):
        if msa_file.endswith(".fa"):  # Assuming all MSA files have a .fasta extension
            msa_files.append(os.path.join(dir_path, msa_file))
    return msa_files

def group_files_by_gene(msa_files):
    """Group MSA files by their gene names."""
    gene_files = {}
    for msa_path in msa_files:
        gene_name = extract_gene_name(msa_path)
        if gene_name not in gene_files:
            gene_files[gene_name] = []
        gene_files[gene_name].append(msa_path)
        print(f"Grouped {msa_path} under gene: {gene_name}")
    return gene_files

def extract_gene_name(msa_path):
    """Extract the gene name from an MSA file path."""
    filename = os.path.basename(msa_path)
    gene_name = filename.split(".")[1]  # Assuming gene name is the second part in the filename
    print(f"Extracted gene name: {gene_name} from file: {filename}")
    return gene_name

def find_best_msa_for_gene(files):
    """Find the MSA file with the longest alignment for a given gene."""
    best_ratio = 0
    best_file = None

    for msa_path in files:
        alignment = AlignIO.read(msa_path, "fasta")
        sequence_length = len(alignment[0].seq)  # Assume all sequences have the same length

        print(f"File: {msa_path} has alignment length: {sequence_length}")

        if sequence_length > best_ratio:
            best_ratio = sequence_length
            best_file = msa_path
            print(f"New best file for this gene: {msa_path} with length: {sequence_length}")

    return best_ratio, best_file

def process_directory(dir_path):
    """Process the directory, find the best MSA file for each gene, and clean up the rest."""
    print("Processing directory...")
    msa_files = list_msa_files(dir_path)
    print("Processing", msa_files)
    gene_files = group_files_by_gene(msa_files)
    gene_counter = {}

    for gene_name, files in gene_files.items():
        print(f"Processing gene: {gene_name} with {len(files)} files")
        best_ratio, best_file = find_best_msa_for_gene(files)
        gene_counter[gene_name] = (best_ratio, best_file)

    cleanup_files(gene_files, gene_counter)
    return gene_counter

def cleanup_files(gene_files, gene_counter):
    """Delete the MSA files that are not the best for their respective genes."""
    for gene_name, files in gene_files.items():
        best_file = gene_counter[gene_name][1]
        for msa_path in files:
            if msa_path != best_file:
                print(f"Deleting file with worse ratio: {msa_path}")
                os.remove(msa_path)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Process directories of MSA files and remove duplicate or inferior MSAs.")
    parser.add_argument("dir_path", help="Directory containing MSA files to process.")
    args = parser.parse_args()

    print(f"Starting processing for directory: {args.dir_path}")
    gene_counter = process_directory(args.dir_path)
    print("Processing complete. Best MSA files by gene:")
    for gene, (ratio, file) in gene_counter.items():
        print(f"Gene: {gene}, Best Alignment Length: {ratio}, File: {file}")
