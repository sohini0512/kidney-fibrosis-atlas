"""
Spatial transcriptomics data download and processing script.

Author: Sohini
Date: 2024-12-19

This script handles downloading and processing spatial transcriptomics data
from various sources (GEO, KPMP, local files) and converts to h5ad format.
"""

import argparse
import subprocess
import sys
from pathlib import Path
import scanpy as sc
import pandas as pd
import numpy as np


def download_from_geo(geo_accession: str, output_dir: str):
    """
    Download spatial data from GEO accession.
    
    Parameters
    ----------
    geo_accession : str
        GEO accession (e.g., "GSE183279")
    output_dir : str
        Output directory for downloaded files
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    print(f"Downloading from GEO: {geo_accession}")
    print("Note: This requires GEOquery R package or manual download from GEO website")
    print(f"GEO URL: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={geo_accession}")
    print(f"\nManual steps:")
    print(f"1. Visit the GEO page above")
    print(f"2. Download supplementary files (tar.gz)")
    print(f"3. Extract to: {output_dir}")
    print(f"4. Look for SpaceRanger outputs or count matrices")
    
    # Try R GEOquery if available
    try:
        r_script = f"""
        library(GEOquery)
        getGEOSuppFiles("{geo_accession}", baseDir="{output_dir}")
        """
        subprocess.run(["Rscript", "-e", r_script], check=True)
        print("Downloaded using R GEOquery")
    except:
        print("R GEOquery not available. Please download manually.")


def process_spaceranger_output(spaceranger_dir: str, output_h5ad: str):
    """
    Convert SpaceRanger output to h5ad.
    
    Parameters
    ----------
    spaceranger_dir : str
        Path to SpaceRanger output directory
    output_h5ad : str
        Output h5ad file path
    """
    spaceranger_dir = Path(spaceranger_dir)
    output_h5ad = Path(output_h5ad)
    output_h5ad.parent.mkdir(parents=True, exist_ok=True)
    
    print(f"Processing SpaceRanger output: {spaceranger_dir}")
    
    # Check if it's a SpaceRanger directory
    matrix_dir = spaceranger_dir / "filtered_feature_bc_matrix"
    spatial_dir = spaceranger_dir / "spatial"
    
    if not matrix_dir.exists():
        raise ValueError(f"SpaceRanger output not found: {matrix_dir}")
    
    # Load with scanpy
    adata = sc.read_visium(str(spaceranger_dir))
    
    print(f"Loaded: {adata.shape}")
    print(f"Saving to: {output_h5ad}")
    adata.write_h5ad(output_h5ad)
    print("Done!")


def process_count_matrix(matrix_path: str, spatial_coords_path: str, output_h5ad: str):
    """
    Process count matrix (H5 or MTX) with spatial coordinates.
    
    Parameters
    ----------
    matrix_path : str
        Path to count matrix (H5 or MTX directory)
    spatial_coords_path : str
        Path to spatial coordinates CSV
    output_h5ad : str
        Output h5ad file path
    """
    matrix_path = Path(matrix_path)
    output_h5ad = Path(output_h5ad)
    output_h5ad.parent.mkdir(parents=True, exist_ok=True)
    
    print(f"Processing count matrix: {matrix_path}")
    
    # Load matrix
    if matrix_path.suffix == ".h5":
        adata = sc.read_10x_h5(str(matrix_path))
    elif matrix_path.is_dir():
        adata = sc.read_10x_mtx(str(matrix_path))
    else:
        raise ValueError(f"Unknown matrix format: {matrix_path}")
    
    # Add spatial coordinates
    if spatial_coords_path:
        coords = pd.read_csv(spatial_coords_path, index_col=0)
        if "pxl_col_in_fullres" in coords.columns and "pxl_row_in_fullres" in coords.columns:
            adata.obsm["spatial"] = coords[["pxl_col_in_fullres", "pxl_row_in_fullres"]].values
        elif "x" in coords.columns and "y" in coords.columns:
            adata.obsm["spatial"] = coords[["x", "y"]].values
        else:
            print("Warning: Could not find spatial coordinate columns")
    
    print(f"Loaded: {adata.shape}")
    print(f"Saving to: {output_h5ad}")
    adata.write_h5ad(output_h5ad)
    print("Done!")


def extract_tar_and_find_spatial(tar_path: str, extract_to: str = None):
    """
    Extract tar.gz file and find spatial data inside.
    
    Parameters
    ----------
    tar_path : str
        Path to tar.gz file
    extract_to : str
        Directory to extract to (default: same directory as tar)
    """
    import tarfile
    tar_path = Path(tar_path)
    
    if extract_to is None:
        extract_to = tar_path.parent / tar_path.stem.replace('.tar', '')
    else:
        extract_to = Path(extract_to)
    
    extract_to.mkdir(parents=True, exist_ok=True)
    
    print(f"Extracting {tar_path.name} to {extract_to}...")
    with tarfile.open(tar_path, 'r:gz') as tar:
        tar.extractall(extract_to)
    print(f"Extracted to: {extract_to}")
    
    # Now find spatial files in extracted directory
    find_spatial_files(str(extract_to))


def find_spatial_files(directory: str):
    """
    Find spatial data files in a directory.
    
    Parameters
    ----------
    directory : str
        Directory to search
    """
    directory = Path(directory)
    
    print(f"Searching for spatial data in: {directory}")
    
    # Look for SpaceRanger outputs (filtered_feature_bc_matrix)
    spaceranger_dirs = list(directory.rglob("filtered_feature_bc_matrix"))
    if spaceranger_dirs:
        print(f"\nFound {len(spaceranger_dirs)} SpaceRanger outputs:")
        for d in spaceranger_dirs:
            sample_dir = d.parent.parent if (d.parent / "spatial").exists() else d.parent
            print(f"  - {sample_dir}")
            print(f"    Matrix: {d}")
            spatial_dir = sample_dir / "spatial"
            if spatial_dir.exists():
                print(f"    Spatial: {spatial_dir}")
    
    # Look for H5 files
    h5_files = list(directory.rglob("*.h5"))
    if h5_files:
        print(f"\nFound {len(h5_files)} H5 count matrices:")
        for f in h5_files[:10]:  # Show first 10
            print(f"  - {f}")
        if len(h5_files) > 10:
            print(f"  ... and {len(h5_files) - 10} more")
    
    # Look for MTX directories
    mtx_dirs = list(directory.rglob("matrix.mtx.gz"))
    if mtx_dirs:
        print(f"\nFound {len(mtx_dirs)} MTX count matrices:")
        for f in mtx_dirs[:10]:
            print(f"  - {f.parent}")
        if len(mtx_dirs) > 10:
            print(f"  ... and {len(mtx_dirs) - 10} more")
    
    # Look for tar.gz files (may need extraction)
    tar_files = list(directory.glob("*.tar.gz"))
    if tar_files:
        print(f"\nFound {len(tar_files)} tar.gz files (may contain SpaceRanger outputs):")
        for f in tar_files[:5]:
            print(f"  - {f.name}")
        if len(tar_files) > 5:
            print(f"  ... and {len(tar_files) - 5} more")
        print(f"\nTo extract and process, run:")
        print(f"  python download_spatial_data.py extract-tar --tar <path_to_tar.gz>")


def main():
    parser = argparse.ArgumentParser(
        description="Download and process spatial transcriptomics data"
    )
    subparsers = parser.add_subparsers(dest="command", help="Command to run")
    
    # Download from GEO
    dl_parser = subparsers.add_parser("download-geo", help="Download from GEO")
    dl_parser.add_argument("--geo", required=True, help="GEO accession (e.g., GSE183279)")
    dl_parser.add_argument("--output", default="data/raw/spatial", help="Output directory")
    
    # Process SpaceRanger
    sr_parser = subparsers.add_parser("process-spaceranger", help="Process SpaceRanger output")
    sr_parser.add_argument("--input", required=True, help="SpaceRanger output directory")
    sr_parser.add_argument("--output", required=True, help="Output h5ad file")
    
    # Process count matrix
    cm_parser = subparsers.add_parser("process-matrix", help="Process count matrix")
    cm_parser.add_argument("--matrix", required=True, help="Count matrix (H5 or MTX dir)")
    cm_parser.add_argument("--coords", help="Spatial coordinates CSV")
    cm_parser.add_argument("--output", required=True, help="Output h5ad file")
    
    # Find files
    find_parser = subparsers.add_parser("find", help="Find spatial data files")
    find_parser.add_argument("--directory", required=True, help="Directory to search")
    
    # Extract tar
    extract_parser = subparsers.add_parser("extract-tar", help="Extract tar.gz and find spatial data")
    extract_parser.add_argument("--tar", required=True, help="Path to tar.gz file")
    extract_parser.add_argument("--output", help="Directory to extract to (default: same dir as tar)")
    
    args = parser.parse_args()
    
    if args.command == "download-geo":
        download_from_geo(args.geo, args.output)
    elif args.command == "process-spaceranger":
        process_spaceranger_output(args.input, args.output)
    elif args.command == "process-matrix":
        process_count_matrix(args.matrix, args.coords, args.output)
    elif args.command == "find":
        find_spatial_files(args.directory)
    elif args.command == "extract-tar":
        extract_tar_and_find_spatial(args.tar, args.output)
    else:
        parser.print_help()


if __name__ == "__main__":
    main()
