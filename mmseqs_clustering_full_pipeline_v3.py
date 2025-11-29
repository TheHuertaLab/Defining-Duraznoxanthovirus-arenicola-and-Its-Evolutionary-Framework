#!/usr/bin/env python3

import os
import glob
import subprocess
import argparse
import numpy as np
import pandas as pd
from Bio import SeqIO
from tqdm import tqdm
import logging
import shutil
import sys
import collections

# Visualization imports (optional)
try:
    import seaborn as sns
    import matplotlib.pyplot as plt
    from scipy.cluster.hierarchy import linkage, to_tree
    from scipy.spatial.distance import squareform, pdist

    HAS_VIS_LIBS = True
except Exception:
    HAS_VIS_LIBS = False


# Logging
def setup_logger(log_file=None, console_level=logging.INFO):
    logger = logging.getLogger("protein_pipeline")
    logger.setLevel(logging.DEBUG)  # capture everything; handlers will filter

    # Clear existing handlers
    if logger.handlers:
        for h in list(logger.handlers):
            logger.removeHandler(h)

    # Console handler (INFO by default)
    ch = logging.StreamHandler()
    ch.setLevel(console_level)
    ch_formatter = logging.Formatter(
        "%(asctime)s - %(levelname)s - %(message)s", "%H:%M:%S"
    )
    ch.setFormatter(ch_formatter)
    logger.addHandler(ch)

    # File handler (DEBUG)
    if log_file:
        fh = logging.FileHandler(log_file)
        fh.setLevel(logging.DEBUG)
        fh_formatter = logging.Formatter(
            "%(asctime)s - %(levelname)s - %(name)s - %(message)s"
        )
        fh.setFormatter(fh_formatter)
        logger.addHandler(fh)

    return logger


# Core functions
def extract_proteins(genbank_file, out_handle, protein_counter, logger=None):
    try:
        with open(genbank_file, "r") as gb_handle:
            for record in SeqIO.parse(gb_handle, "genbank"):
                protein_counter = 1
                accession_number = record.id.split(".")[0]
                for feature in record.features:
                    if feature.type == "CDS" and "translation" in feature.qualifiers:
                        protein_sequence = feature.qualifiers["translation"][0]
                        product = feature.qualifiers.get("product", ["Unknown"])[0]
                        protein_acc = feature.qualifiers.get("protein_id", ["Unknown"])[
                            0
                        ]
                        protein_id = f"{accession_number}_{protein_counter}"
                        out_handle.write(
                            f">{protein_id} {product} {protein_acc}\n{protein_sequence}\n"
                        )
                        protein_counter += 1
    except Exception as e:
        if logger:
            logger.error(f"Error extracting proteins from {genbank_file}: {e}")
        raise
    return protein_counter


def run_mmseqs(
    input_file,
    output_file,
    log,
    threads,
    config,
    db_path,
    cluster_db_path,
    tmp_dir,
    logger=None,
):
    if shutil.which("mmseqs") is None:
        raise FileNotFoundError(
            "mmseqs binary not found in PATH. Please install MMseqs2 and ensure it's on PATH."
        )

    params = {
        "db": "proteome",
        "db_path": db_path,
        "cluster_db": "clusters",
        "cluster_db_path": cluster_db_path,
        "min_seq_id": config["mmseqs2"].get("min_seq_id", 0.7),
        "cov_mode": config["mmseqs2"].get("cov_mode", 0),
        "sensitivity": config["mmseqs2"].get("sensitivity", 7.5),
        "coverage": config["mmseqs2"].get("coverage", 0.5),
        "evalue": config["mmseqs2"].get("evalue", 0.001),
        "cluster_mode": config["mmseqs2"].get("cluster_mode", 0),
    }

    os.makedirs(tmp_dir, exist_ok=True)
    os.makedirs(params["db_path"], exist_ok=True)
    os.makedirs(params["cluster_db_path"], exist_ok=True)

    # --- Define commands ---
    createdb_cmd = f"mmseqs createdb {input_file} {params['db_path']}/{params['db']}"
    cluster_cmd = (
        f"mmseqs cluster {params['db_path']}/{params['db']} {params['cluster_db_path']}/{params['cluster_db']} {tmp_dir} "
        f"--min-seq-id {params['min_seq_id']} --cov-mode {params['cov_mode']} "
        f"--threads {threads} -s {params['sensitivity']} -c {params['coverage']}"
    )
    createtsv_cmd = f"mmseqs createtsv {params['db_path']}/{params['db']} {params['db_path']}/{params['db']} {params['cluster_db_path']}/{params['cluster_db']} {output_file}"

    # --- Define check files for each step ---
    db_check_file = f"{params['db_path']}/{params['db']}.dbtype"
    cluster_check_file = f"{params['cluster_db_path']}/{params['cluster_db']}.dbtype"
    tsv_check_file = output_file # This is the final output file

    # --- Flags for smart error reporting ---
    createdb_skipped = False
    cluster_skipped = False

    # Run commands and stream output to log files if provided
    try:
        # 1. Check for Database
        if os.path.exists(db_check_file):
            if logger:
                logger.info(f"MMseqs database found ({db_check_file}). Skipping 'createdb'.")
            createdb_skipped = True
        else:
            if logger:
                logger.info("Running: mmseqs createdb")
            with open(log["createdb"], "w") as fh:
                subprocess.run(
                    createdb_cmd,
                    shell=True,
                    check=True,
                    stdout=fh,
                    stderr=subprocess.STDOUT,
                )

        # 2. Check for Cluster results
        if os.path.exists(cluster_check_file):
            if logger:
                logger.info(f"MMseqs cluster results found ({cluster_check_file}). Skipping 'cluster'.")
            cluster_skipped = True
        else:
            if logger:
                logger.info("Running: mmseqs cluster")
            with open(log["cluster"], "w") as fh:
                subprocess.run(
                    cluster_cmd, shell=True, check=True, stdout=fh, stderr=subprocess.STDOUT
                )
            
        # 3. Check for final TSV
        # We also check size > 0 in case an empty file was created by a failed run
        if os.path.exists(tsv_check_file) and os.path.getsize(tsv_check_file) > 0:
            if logger:
                logger.info(f"MMseqs TSV output found ({tsv_check_file}). Skipping 'createtsv'.")
        else:
            if logger:
                logger.info("Running: mmseqs createtsv")
            with open(log["createtsv"], "w") as fh:
                subprocess.run(
                    createtsv_cmd,
                    shell=True,
                    check=True,
                    stdout=fh,
                    stderr=subprocess.STDOUT,
                )

    except subprocess.CalledProcessError as e:
        if logger:
            base_msg = f"MMseqs2 failed: {e}. See log files in {os.path.dirname(log['createdb'])}"
            
            # Smart error based on what failed and what was skipped
            if "cluster" in str(e.cmd) and createdb_skipped:
                base_msg += (
                    f"\n    NOTE: The 'mmseqs cluster' command failed after 'createdb' was skipped."
                    f"\n    This can happen if the existing database is incomplete or corrupted."
                    f"\n    Try deleting the database directory to force recreation: {params['db_path']}"
                )
            elif "createtsv" in str(e.cmd) and cluster_skipped:
                 base_msg += (
                    f"\n    NOTE: The 'mmseqs createtsv' command failed after 'cluster' was skipped."
                    f"\n    This can happen if the existing cluster results are incomplete or corrupted."
                    f"\n    Try deleting the cluster results directory to force recreation: {params['cluster_db_path']}"
                )
            logger.error(base_msg)
        raise

    # clean up tmp
    try:
        if os.path.exists(tmp_dir):
            for entry in glob.glob(os.path.join(tmp_dir, "*")):
                try:
                    if os.path.isdir(entry):
                        shutil.rmtree(entry)
                    else:
                        os.remove(entry)
                except Exception:
                    pass
        if logger:
            logger.debug("Temporary files cleaned.")
    except Exception:
        pass


def generate_clusters(mmseqs_output_file, output_fasta, clusters_dir, logger=None):
    os.makedirs(clusters_dir, exist_ok=True)
    with open(mmseqs_output_file, "r") as tsv_file:
        lines = [line.strip().split("\t") for line in tsv_file.readlines()]
        clusters = {}
        for line in lines:
            if len(line) == 2:
                clusters.setdefault(line[0], []).append(line[1])

    records = {record.id: record for record in SeqIO.parse(output_fasta, "fasta")}
    cluster_items = list(clusters.items())

    for i, (repr_id, prots) in enumerate(
        tqdm(cluster_items, desc="Generating cluster FASTA", unit="cluster"), 1
    ):
        cluster_id = f"cluster_{i}"
        cluster_fasta = os.path.join(clusters_dir, f"{cluster_id}.faa")
        written = 0
        with open(cluster_fasta, "w") as fout:
            seqs = [records[prot] for prot in prots if prot in records]
            if seqs:
                SeqIO.write(seqs, fout, "fasta")
                written = len(seqs)
        if logger:
            logger.debug(f"Wrote {written} sequences to {cluster_fasta}")

    if logger:
        logger.info(f"Cluster FASTA files saved to {clusters_dir}")


def create_protein_cluster_matrix(fasta_dir, output_csv, logger=None, binary=False):
    """
    Memory-efficient version that streams to CSV line-by-line.
    If binary=True, outputs 1/0 for presence/absence.
    If binary=False, outputs protein counts.
    """
    cluster_files = sorted([f for f in os.listdir(fasta_dir) if f.endswith(".faa")])
    if not cluster_files:
        if logger:
            logger.warning(
                f"No .faa cluster files found in {fasta_dir}. Output matrix will be empty."
            )
        pd.DataFrame().to_csv(output_csv)
        return

    # --- Step 1: Get all genome IDs first ---
    if logger:
        logger.info("Scanning all clusters to identify all genomes...")
    all_genomes = set()
    for cluster_file in tqdm(
        cluster_files, desc="Scanning for genomes", unit="file"
    ):
        file_path = os.path.join(fasta_dir, cluster_file)
        try:
            for record in SeqIO.parse(file_path, "fasta"):
                if "_" in record.id:
                    genome_id = record.id.split("_", 1)[0]
                    all_genomes.add(genome_id)
                else:
                    if logger:
                        logger.warning(
                            f"Protein ID '{record.id}' in {cluster_file} lacks '_' separator. "
                            "Cannot determine genome. Skipping this record."
                        )
        except Exception as e:
            if logger:
                logger.error(f"Error parsing {file_path} during genome scan: {e}. Skipping.")
            continue
    
    if not all_genomes:
        if logger:
            logger.warning("No genomes found in any cluster files. Output matrix will be empty.")
        pd.DataFrame().to_csv(output_csv)
        return

    sorted_genomes = sorted(list(all_genomes))
    if logger:
        logger.info(f"Found {len(sorted_genomes)} genomes. Building matrix...")

    # --- Step 2: Stream cluster counts directly to CSV ---
    try:
        with open(output_csv, "w") as f_out:
            # Write header
            header = "cluster_id," + ",".join(sorted_genomes) + "\n"
            f_out.write(header)

            # Process each cluster file and write its row
            for cluster_file in tqdm(
                cluster_files, desc="Building presence/absence matrix", unit="file"
            ):
                file_path = os.path.join(fasta_dir, cluster_file)
                cluster_name = os.path.basename(cluster_file) # e.g., cluster_1.faa
                
                genome_ids_in_cluster = []
                try:
                    for record in SeqIO.parse(file_path, "fasta"):
                        if "_" in record.id:
                            genome_id = record.id.split("_", 1)[0]
                            genome_ids_in_cluster.append(genome_id)
                except Exception as e:
                    if logger:
                        logger.error(f"Error parsing {file_path}: {e}. Skipping file.")
                    continue
                
                # Build the row based on mode (binary or count)
                row = [cluster_name]
                if not genome_ids_in_cluster:
                    # All zeros for an empty cluster
                    row.extend(['0'] * len(sorted_genomes))
                elif binary:
                    # Binary mode: '1' if present, '0' if absent
                    genomes_present = set(genome_ids_in_cluster)
                    for genome in sorted_genomes:
                        row.append('1' if genome in genomes_present else '0')
                else:
                    # Count mode (original logic)
                    counts = collections.Counter(genome_ids_in_cluster)
                    for genome in sorted_genomes:
                        row.append(str(counts.get(genome, 0)))

                f_out.write(",".join(row) + "\n")

    except Exception as e:
        if logger:
            logger.error(f"Failed to write matrix to {output_csv}: {e}")
        raise

    if logger:
        logger.info(f"Presence/absence matrix saved to {output_csv}")

def create_protein_summary_matrix(fasta_dir, output_csv, output_fasta, logger=None):
    to_df = []
    proteome = SeqIO.parse(output_fasta, "fasta")

    for record in proteome:
        id = record.id
        description = (
            record.description.split(id, maxsplit=1)[1].strip()
            if id in record.description
            else record.description
        )
        to_df.append([id, description, ""])

    df = pd.DataFrame(to_df, columns=["protein", "description", "cluster"])
    df.set_index("protein", inplace=True)

    clusters = glob.glob(os.path.join(fasta_dir, "*.faa"))
    for faa in clusters:
        cluster = os.path.basename(faa).replace(".faa", "")
        records = [record.id for record in SeqIO.parse(faa, "fasta")]
        for record in records:
            if record in df.index:
                df.loc[record, "cluster"] = cluster

    df.to_csv(output_csv)
    if logger:
        logger.info(f"Summary table saved to {output_csv}")


def extract_core_clusters(binary_matrix_csv_path, core_clusters_output_csv, logger=None):
    """
    Reads a binary presence/absence matrix and extracts cluster IDs that
    are present (1) in all genomes.
    """
    if not os.path.exists(binary_matrix_csv_path) or os.path.getsize(binary_matrix_csv_path) == 0:
        if logger:
            logger.warning(f"Binary matrix file not found or is empty: {binary_matrix_csv_path}. Skipping core cluster extraction.")
        return

    core_cluster_count = 0
    try:
        with open(binary_matrix_csv_path, "r") as f_in, \
             open(core_clusters_output_csv, "w") as f_out:

            # Write header for the new core cluster file
            f_out.write("core_cluster_id\n")

            # Read header of the binary matrix
            header_line = f_in.readline().strip()
            header_parts = header_line.split(",")
            
            # Check if there are any genomes (header is 'cluster_id,genome1,genome2...')
            num_genomes = len(header_parts) - 1
            if num_genomes == 0:
                if logger:
                    logger.warning(f"No genomes found in header of {binary_matrix_csv_path}. Cannot find core clusters.")
                return

            # Read cluster rows
            for line in tqdm(f_in, desc="Finding core clusters", unit="cluster"):
                line = line.strip()
                if not line:
                    continue
                    
                parts = line.split(",")
                cluster_id = parts[0]
                values = parts[1:]
                
                # Check if all values are '1' and the row is not malformed
                if len(values) == num_genomes and all(v == '1' for v in values):
                    f_out.write(f"{cluster_id}\n")
                    core_cluster_count += 1
        
        if logger:
            logger.info(f"Found {core_cluster_count} core clusters. Saved to {core_clusters_output_csv}")

    except Exception as e:
        if logger:
            logger.error(f"Error during core cluster extraction: {e}")
        raise


# Visualization
def linkage_to_newick(linkage_matrix, labels):
    tree, nodes = to_tree(linkage_matrix, rd=True)

    def build_newick(node):
        if node.is_leaf():
            return f"{labels[node.id]}:{node.dist:.6f}"
        left_str = build_newick(node.left)
        right_str = build_newick(node.right)
        return f"({left_str},{right_str}):{node.dist:.6f}"

    return build_newick(tree) + ";"


def run_visualization(matrix_csv, base_out, fig_format, dpi, logger=None, no_vis=False):
    if not HAS_VIS_LIBS:
        raise ImportError(
            "Visualization libraries missing (seaborn/matplotlib/scipy). Install them to run visualization."
        )

    if not os.path.exists(matrix_csv):
        raise FileNotFoundError(
            f"Matrix file for visualization not found or is empty: {matrix_csv}. Skipping visualisation"
        )
        return

    if logger:
            logger.info(f"Streaming large matrix file: {matrix_csv}")

    # Get genomes via FASTA headers
    try:
        with open(matrix_csv, 'r') as f:
            header_line = f.readline().strip()
        # [1:] to skip 'cluster_id'
        genomes = header_line.split(',')[1:]
        num_genomes = len(genomes)
        
        if num_genomes == 0:
            if logger:
                logger.warning("Matrix file has no genomes. Skipping visualization.")
            return
    except Exception as e:
        if logger:
            logger.error(f"Failed to read header from {matrix_csv}: {e}")
        return

    # Get cluster counts for pre-allocation
    if logger:
        logger.info("Counting clusters (rows) for memory allocation...")
    try:
        with open(matrix_csv, 'r') as f:
            # -1 for the header
            num_clusters = sum(1 for line in f) - 1
        
        if num_clusters <= 0:
            if logger:
                logger.warning("Matrix file has no clusters. Skipping visualization.")
            return
    except Exception as e:
        if logger:
            logger.error(f"Failed to count lines in {matrix_csv}: {e}")
        return
        
    if logger:
        logger.info(f"Found {num_genomes} genomes and {num_clusters} clusters.")
    
    # Set a reasonable limit for rendering a heatmap.
    MAX_CLUSTERS_FOR_HEATMAP = 50000 
        
    # Pre-allocate numpy array for genomes and clusters to created a transposed, binary matrix
    try:
        if logger:
            logger.info(f"Allocating memory for {num_genomes}x{num_clusters} binary matrix...")
        # We use uint8 as it's 1 byte (like bool) and numpy math is fast on it
        genomes_by_clusters_bin = np.zeros((num_genomes, num_clusters), dtype=np.uint8) 
        if logger:
             logger.info("Memory allocated.")
    except MemoryError:
        if logger:
            logger.error(f"FATAL: Failed to allocate memory for {num_genomes}x{num_clusters} binary matrix.")
            logger.error("The matrix is too large to process, even with optimizations. Try filtering your data.")
        return
    except Exception as e:
        if logger:
            logger.error(f"Failed to create numpy array: {e}")
        return

    # Stream CSV and populate numpy array
    if logger:
        logger.info("Streaming CSV to populate binary matrix...")
    try:
        # Use pandas read_csv with an iterator for robustness
        # We set index_col=0 so the chunk columns match the genome list
        chunk_iter = pd.read_csv(matrix_csv, index_col=0, chunksize=1000)
        
        cluster_idx = 0
        for chunk in tqdm(chunk_iter, desc="Processing matrix chunks", unit="chunks"):
            # chunk is (clusters_in_chunk, genomes)
            # Apply binary map (>= 1)
            chunk_bin = chunk.map(lambda x: 1 if x >= 1 else 0)
            
            # Transpose the chunk and put it in the big array
            # chunk_bin.T is (genomes, clusters_in_chunk)
            # .values gives the numpy array
            chunk_end = cluster_idx + len(chunk_bin)
            genomes_by_clusters_bin[:, cluster_idx:chunk_end] = chunk_bin.T.values
            
            cluster_idx = chunk_end

    except Exception as e:
        if logger:
            logger.error(f"Error during CSV streaming: {e}")
        return

    if logger:
        logger.info("Finished building binary matrix in memory.")
    
    # We can skip saving the binary.csv, as it would also be huge.
    if logger:
        logger.info(f"Skipping save of binary CSV matrix ({base_out}_binary.csv) due to large size.")

    # Jaccard distance + linkage
    if logger:
        logger.info("Calculating Jaccard distance for genomes...")
    binary_dist = pdist(genomes_by_clusters_bin, metric="jaccard")
    row_linkage = linkage(binary_dist, method="complete")

    # Save Newick
    newick_str = linkage_to_newick(row_linkage, genomes)
    newick_file = f"{base_out}_complete_dendrogram.newick"
    with open(newick_file, "w") as f:
        f.write(newick_str + "\n")
    if logger:
        logger.info(f"Presence/absence dendrogram saved to {newick_file}")
   
    if not no_vis:
        if num_clusters > MAX_CLUSTERS_FOR_HEATMAP:
            if logger:
                logger.warning(
                    f"Found {num_clusters} clusters, which exceeds the heatmap threshold of {MAX_CLUSTERS_FOR_HEATMAP}. "
                    "Skipping the binary clustermap visualization to prevent errors. "
                    f"The genome dendrogram (Jaccard clustering) was saved to: {newick_file}"
                )
        else:
            # Original Clustermap for binary matrix
            if logger:
                logger.info(f"Rendering binary clustermap for {num_clusters} clusters...")
            sns.set_theme(font_scale=1)
            ax1 = sns.clustermap(
                genomes_by_clusters_bin,  # Already (genomes, clusters)
                cmap="Blues",
                row_linkage=row_linkage,  # Cluster genomes
                col_cluster=True,         # Cluster clusters
                yticklabels=True,         # Show genome names
                xticklabels=False,        
                figsize=(20, 10),
            )

            # Hide column dendrogram visually
            ax1.ax_col_dendrogram.set_visible(False)

            ax1.ax_cbar.set_label("# of proteins (1 = present)")
            ax1.ax_heatmap.set_yticklabels(
                genomes, rotation=0, fontsize=6
            )
            vis_file = f"{base_out}_binary.{fig_format}"
            plt.savefig(vis_file, format=fig_format, dpi=dpi)
            plt.close()
            if logger:
                logger.info(f"Binary clustermap figure saved to {vis_file}")
    elif logger:
         logger.info("Skipping binary clustermap plot due to --no-vis.")

    # % Shared proteins
    if logger:
        logger.info("Calculating shared protein percentage matrix...")
    shared_pct = pd.DataFrame(index=genomes, columns=genomes, dtype=float)
    
    # This loop is now all in numpy
    for i, g1 in enumerate(tqdm(genomes, desc="Calculating shared pct", unit="genome")):
        for j, g2 in enumerate(genomes):
            if i > j: # Symmetric matrix
                shared_pct.loc[g1, g2] = shared_pct.loc[g2, g1]
                continue
            
            a = genomes_by_clusters_bin[i, :] # row for g1
            b = genomes_by_clusters_bin[j, :] # row for g2
            
            intersection = (a & b).sum() # sum() on uint8 is fast
            union = (a | b).sum()
            
            shared_pct.loc[g1, g2] = (intersection / union * 100) if union > 0 else 0
    
    if logger:
        logger.info("Finished shared protein percentage matrix.")

    shared_dist = 1 - (shared_pct / 100)
    condensed = squareform(shared_dist.values, checks=False)
    linkage_shared = linkage(condensed, method="complete")

    shared_newick = linkage_to_newick(linkage_shared, genomes)
    shared_newick_file = f"{base_out}_shared_proteins_dendrogram.newick"
    with open(shared_newick_file, "w") as f:
        f.write(shared_newick + "\n")
    if logger:
        logger.info(f"Shared-proteins dendrogram saved to {shared_newick_file}")

    if not no_vis:
        if logger:
            logger.info("Rendering shared-percent clustermap...")
        ax2 = sns.clustermap(
            shared_pct.astype(float),
            cmap="Reds",
            row_linkage=linkage_shared,
            col_linkage=linkage_shared,
            yticklabels=True,
            xticklabels=False,
            figsize=(12, 10),
            annot=False,
        )

        # Hide column dendrogram visually
        ax2.ax_col_dendrogram.set_visible(False)

        ax2.ax_cbar.set_label("% Shared Protein Subfamilies")
        ax2.ax_heatmap.set_yticklabels(
            ax2.ax_heatmap.get_yticklabels(), rotation=0, fontsize=6
        )
        shared_vis = f"{base_out}_shared_pct.{fig_format}"
        plt.savefig(shared_vis, format=fig_format, dpi=dpi)
        plt.close()
        if logger:
            logger.info(f"Shared-percent clustermap figure saved to {shared_vis}")

        # Save shared matrix (ordered by clustering)
        ordered_rows = ax2.dendrogram_row.reordered_ind
        ordered_cols = ax2.dendrogram_col.reordered_ind
        try:
            shared_pct_ordered = shared_pct.iloc[ordered_rows, ordered_cols]
        except Exception:
            shared_pct_ordered = shared_pct
        shared_pct_file = f"{base_out}_shared_pct.csv"
        shared_pct_ordered.to_csv(shared_pct_file)
        if logger:
            logger.info(f"Shared percent matrix (ordered) saved to {shared_pct_file}")
    else:
        if logger:
            logger.info("Skipping shared-percent clustermap plot due to --no-vis.")
        # Save the UNORDERED shared matrix
        shared_pct_file = f"{base_out}_shared_pct.csv"
        shared_pct.to_csv(shared_pct_file)
        if logger:
            logger.info(f"Shared percent matrix (unordered) saved to {shared_pct_file}")



# CLI
def parse_args():
    parser = argparse.ArgumentParser(
        description="Extract proteins, cluster with MMseqs2, and optionally visualize."
    )
    parser.add_argument(
        "--input_dir",
        type=str,
        help="Directory containing input GenBank files (.gb/.gbk).",
    )
    parser.add_argument(
        "--input_fasta",
        type=str,
        help="Path to a single multi-FASTA file containing all proteins. (Mutually exclusive with --input_dir). "
             "NOTE: FASTA headers MUST be in the format '>GenomeID_ProteinID' (e.g., '>PhageA_001', '>PhageB_002') "
             "for the presence/absence matrix to work correctly.",
    )
    parser.add_argument(
        "--output_dir",
        type=str,
        required=True,
        help="Base directory for output results.",
    )
    parser.add_argument(
        "--threads", type=int, default=32, help="Number of threads to use for MMseqs2."
    )
    parser.add_argument(
        "--min_seq_ids",
        type=str,
        default="0.7",
        help="Comma-separated list of min_seq_id values (e.g. 0.7,0.9).",
    )
    parser.add_argument(
        "--fig_format",
        type=str,
        default="png",
        choices=["png", "pdf", "svg", "eps", "tiff"],
        help="Format for saved figures.",
    )
    parser.add_argument("--dpi", type=int, default=300, help="DPI for figures.")
    parser.add_argument(
        "--no-vis", action="store_true", help="Disable visualization steps."
    )
    parser.add_argument(
        "--log-level",
        type=str,
        default="INFO",
        choices=["DEBUG", "INFO", "WARNING", "ERROR"],
        help="Console log level.",
    )
    return parser.parse_args()


def main():
    args = parse_args()

    # Prepare directories and logger (global run log)
    os.makedirs(args.output_dir, exist_ok=True)
    run_log = os.path.join(args.output_dir, "run.log")
    console_level = getattr(logging, args.log_level.upper(), logging.INFO)
    logger = setup_logger(log_file=run_log, console_level=console_level)

    if not args.input_dir and not args.input_fasta:
        logger.error("Error: You must provide either --input_dir or --input_fasta.")
        sys.exit(1)
    if args.input_dir and args.input_fasta:
        logger.error("Error: --input_dir and --input_fasta are mutually exclusive. Please provide only one.")
        sys.exit(1)

    logger.info("Starting pipeline")
    if shutil.which("mmseqs") is None:
        logger.warning(
            "mmseqs not found in PATH. If MMseqs2 clustering is required, install it or add to PATH. The script will still run extraction and visualization (if requested) where possible."
        )

    # Extract proteins
    output_fasta = os.path.join(args.output_dir, "all_proteins.fasta")

    if args.input_fasta:
        # Option 1: Use the provided FASTA file
        logger.info(f"Using provided FASTA file: {args.input_fasta}")
        if not os.path.exists(args.input_fasta):
            logger.error(f"Input FASTA file not found: {args.input_fasta}")
            sys.exit(1)
        try:
            # We copy the file so the rest of the script works without changes
            shutil.copyfile(args.input_fasta, output_fasta)
            logger.info(f"Copied proteins to: {output_fasta}")
        except Exception as e:
            logger.error(f"Failed to copy {args.input_fasta} to {output_fasta}: {e}")
            sys.exit(1)

    elif args.input_dir:
        # Option 2: Extract from GenBank files (Original Behavior)
        if not os.path.isdir(args.input_dir):
            logger.error(f"Input directory not found: {args.input_dir}")
            sys.exit(1)
        
        protein_counter = 1
        gb_files = sorted(
            [
                f
                for f in os.listdir(args.input_dir)
                if f.endswith(".gb") or f.endswith(".gbk")
            ]
        )
        if not gb_files:
            logger.error(f"No GenBank files (.gb/.gbk) found in {args.input_dir}. Exiting.")
            sys.exit(1)

        logger.info(f"Extracting proteins from {len(gb_files)} GenBank files...")
        with open(output_fasta, "w") as out_handle:
            for filename in tqdm(gb_files, desc="Extracting proteins", unit="file"):
                infile = os.path.join(args.input_dir, filename)
                try:
                    protein_counter = extract_proteins(
                        infile, out_handle, protein_counter, logger=logger
                    )
                except Exception as e:
                    logger.error(f"Failed on {filename}: {e}")

        logger.info(f"Extracted proteins written to: {output_fasta}")

    # MMseqs2 workflow for each min_seq_id
    min_seq_ids = [float(x.strip()) for x in args.min_seq_ids.split(",") if x.strip()]
    for min_seq_id in min_seq_ids:
        seqid_str = str(min_seq_id).replace(".", "_")
        results_dir = os.path.join(args.output_dir, f"mmseqs_seqid_{seqid_str}")
        os.makedirs(results_dir, exist_ok=True)

        db_path = os.path.join(results_dir, "db")
        cluster_db_path = os.path.join(results_dir, "cluster_results")
        mmseqs_output_file = os.path.join(results_dir, "mmseqs_output.tsv")
        log_files = {
            "createdb": os.path.join(results_dir, "createdb.log"),
            "cluster": os.path.join(results_dir, "cluster.log"),
            "createtsv": os.path.join(results_dir, "createtsv.log"),
        }
        tmp_dir = os.path.join(results_dir, "tmp")

        # Per-run logger (append)
        run_logger = setup_logger(
            log_file=os.path.join(results_dir, "run.log"), console_level=console_level
        )
        run_logger.info(f"Running MMseqs2 clustering for min_seq_id={min_seq_id}")

        config = {
            "mmseqs2": {
                "min_seq_id": min_seq_id,
                "cov_mode": 0,
                "sensitivity": 7.5,
                "coverage": 0.5,
                "evalue": 0.001,
                "cluster_mode": 0,
            }
        }

        if shutil.which("mmseqs") is None:
            run_logger.error(
                "mmseqs binary not found; skipping MMseqs2 steps for this run."
            )
            # still attempt to generate empty placeholders so downstream steps behave predictably
            open(mmseqs_output_file, "w").close()
        else:
            try:
                run_mmseqs(
                    output_fasta,
                    mmseqs_output_file,
                    log_files,
                    args.threads,
                    config,
                    db_path,
                    cluster_db_path,
                    tmp_dir,
                    logger=run_logger,
                )
                run_logger.info("MMseqs2 finished successfully.")
            except Exception as e:
                run_logger.error(f"MMseqs2 failed: {e}")
                # continue to downstream steps where possible

        # Generate cluster FASTA files
        clusters_dir = os.path.join(results_dir, "clusters")
        try:
            generate_clusters(
                mmseqs_output_file, output_fasta, clusters_dir, logger=run_logger
            )
        except Exception as e:
            run_logger.error(f"Failed to generate cluster FASTA files: {e}")

        # Create presence/absence (COUNT) matrix
        matrix_csv = os.path.join(
            results_dir, f"protein_cluster_matrix_seqid_{seqid_str}.csv"
        )
        try:
            # Explicitly call with binary=False for the count matrix
            create_protein_cluster_matrix(clusters_dir, matrix_csv, logger=run_logger, binary=False)
        except Exception as e:
            run_logger.error(f"Failed to create presence/absence (count) matrix: {e}")

        # Create BINARY presence/absence matrix
        binary_matrix_csv = os.path.join(
            results_dir, f"protein_cluster_matrix_binary_seqid_{seqid_str}.csv"
        )
        try:
            # Call again with binary=True for the binary matrix
            create_protein_cluster_matrix(clusters_dir, binary_matrix_csv, logger=run_logger, binary=True)
        except Exception as e:
            run_logger.error(f"Failed to create binary presence/absence matrix: {e}")

        # Create CORE CLUSTER list from binary matrix
        core_clusters_csv = os.path.join(
            results_dir, f"core_protein_clusters_seqid_{seqid_str}.csv"
        )
        try:
            extract_core_clusters(
                binary_matrix_csv, # Input binary matrix
                core_clusters_csv,   # Output core cluster list
                logger=run_logger
            )
        except Exception as e:
            run_logger.error(f"Failed to extract core protein clusters: {e}")

        # Create summary table
        summary_csv = os.path.join(
            results_dir, f"protein_cluster_summary_seqid_{seqid_str}.csv"
        )
        try:
            create_protein_summary_matrix(
                clusters_dir, summary_csv, output_fasta, logger=run_logger
            )
        except Exception as e:
            run_logger.error(f"Failed to create protein summary table: {e}")

        # Visualization (optional)
        if not HAS_VIS_LIBS:
            run_logger.warning(
                "Visualization libraries are not available (seaborn/matplotlib/scipy). Skipping dendrogram and visualization steps."
            )
        else:
            if args.no_vis:
                run_logger.info(
                    "--no-vis enabled. Skipping graphical plots, but will still generate dendrogram (.newick) files."
                )
            base_vis = os.path.join(results_dir, f"cluster_vis_seqid_{seqid_str}")
            try:
                run_visualization(
                    binary_matrix_csv, 
                    base_vis,
                    args.fig_format,
                    args.dpi,
                    logger=run_logger,
                    no_vis=args.no_vis  
                )
            except Exception as e:
                run_logger.error(f"Dendrogram/Visualization failed: {e}")

        run_logger.info(f"Completed processing for min_seq_id={min_seq_id}")

    logger.info("Pipeline finished.")


if __name__ == "__main__":
    main()