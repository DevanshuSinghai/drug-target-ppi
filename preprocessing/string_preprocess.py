"""
STRING PPI Preprocessor
Reads 9606.protein.links.full.v12.0.txt
Filters by combined_score >= threshold
Outputs:
  - edges_filtered.csv   : protein1_idx, protein2_idx, score
  - protein_names.txt    : line i = protein name at index i (1-based for MATLAB)
  - stats.txt            : summary stats
"""

import sys
import os

INPUT_FILE = r"D:\CIC\NM\9606.protein.links.full.v12.0.txt\9606.protein.links.full.v12.0.txt"
OUTPUT_DIR = r"D:\CIC\NM\drug-target-ppi\data"
SCORE_THRESHOLD = 700   # high confidence (STRING uses 0-1000 scale)

def main():
    print(f"Reading STRING file...")
    print(f"Score threshold: >= {SCORE_THRESHOLD}")

    protein_to_idx = {}
    idx_counter = 1   # MATLAB is 1-based
    edges = []

    with open(INPUT_FILE, 'r') as f:
        header = f.readline()  # skip header

        for line_num, line in enumerate(f, 1):
            if line_num % 1_000_000 == 0:
                print(f"  Processed {line_num:,} lines, kept {len(edges):,} edges...")

            parts = line.strip().split()
            if len(parts) < 16:
                continue

            p1 = parts[0].replace("9606.", "")   # strip taxon prefix
            p2 = parts[1].replace("9606.", "")
            score = int(parts[15])                 # combined_score is column 16

            if score < SCORE_THRESHOLD:
                continue

            if p1 not in protein_to_idx:
                protein_to_idx[p1] = idx_counter
                idx_counter += 1
            if p2 not in protein_to_idx:
                protein_to_idx[p2] = idx_counter
                idx_counter += 1

            edges.append((protein_to_idx[p1], protein_to_idx[p2], score))

    n_proteins = idx_counter - 1
    n_edges = len(edges)
    print(f"\nDone.")
    print(f"Proteins : {n_proteins:,}")
    print(f"Edges    : {n_edges:,}")

    # Write edge list (1-based indices for MATLAB)
    edges_file = os.path.join(OUTPUT_DIR, "edges_filtered.csv")
    with open(edges_file, 'w') as f:
        f.write("protein1_idx,protein2_idx,score\n")
        for p1, p2, s in edges:
            f.write(f"{p1},{p2},{s}\n")
    print(f"Edges written to: {edges_file}")

    # Write protein name list (line i = protein at MATLAB index i)
    idx_to_protein = {v: k for k, v in protein_to_idx.items()}
    names_file = os.path.join(OUTPUT_DIR, "protein_names.txt")
    with open(names_file, 'w') as f:
        for i in range(1, idx_counter):
            f.write(idx_to_protein[i] + "\n")
    print(f"Protein names written to: {names_file}")

    # Write stats
    stats_file = os.path.join(OUTPUT_DIR, "stats.txt")
    with open(stats_file, 'w') as f:
        f.write(f"Score threshold: {SCORE_THRESHOLD}\n")
        f.write(f"Proteins: {n_proteins}\n")
        f.write(f"Edges: {n_edges}\n")
        f.write(f"Density: {n_edges / (n_proteins * (n_proteins-1)):.6f}\n")
    print(f"Stats written to: {stats_file}")

if __name__ == "__main__":
    main()
