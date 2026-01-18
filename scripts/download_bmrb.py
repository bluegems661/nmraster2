#!/usr/bin/env python3
"""
Download BMRB chemical shift data using PyNMRSTAR

This script downloads chemical shift data from BMRB entries and exports
them to Parquet format for efficient processing in Rust.

Requirements:
    pip install pynmrstar pandas pyarrow

Usage:
    python3 scripts/download_bmrb.py <output_path.parquet> [--entry-ids ID1 ID2 ...]
    python3 scripts/download_bmrb.py data/bmrb/processed/chemical_shifts.parquet
    python3 scripts/download_bmrb.py test.parquet --entry-ids 15000
"""

import argparse
import sys
from pathlib import Path
from typing import List, Dict, Any

try:
    import pynmrstar as nmrstar
    import pandas as pd
except ImportError as e:
    print(f"Error: Missing required Python package: {e}", file=sys.stderr)
    print("Install with: pip install pynmrstar pandas pyarrow", file=sys.stderr)
    sys.exit(1)


def parse_chemical_shifts(entry: nmrstar.Entry) -> List[Dict[str, Any]]:
    """
    Extract chemical shift data from a BMRB entry

    Args:
        entry: PyNMRSTAR Entry object

    Returns:
        List of dictionaries containing chemical shift data
    """
    rows = []
    bmrb_id = entry.entry_id

    # Find assigned chemical shifts saveframe
    for saveframe in entry.get_saveframes_by_category("assigned_chemical_shifts"):
        # Get experimental conditions
        ph = None
        temperature = None
        pressure = None

        # Try to extract conditions from saveframe tags
        try:
            conditions = saveframe.get_tag("_Sample_condition_list.ID")
            # Note: Full condition parsing would require looking up the
            # sample_conditions saveframe. For now, we'll leave these as None
            # and let the Rust filter handle missing values.
        except KeyError:
            pass

        # Extract chemical shifts from loop
        for loop in saveframe.loops:
            if loop.category == "_Atom_chem_shift":
                # Get tag names (these are the column headers)
                tag_names = loop.get_tag_names()

                # Find column indices
                try:
                    seq_id_idx = tag_names.index("_Atom_chem_shift.Seq_ID")
                    comp_id_idx = tag_names.index("_Atom_chem_shift.Comp_ID")
                    atom_id_idx = tag_names.index("_Atom_chem_shift.Atom_ID")
                    val_idx = tag_names.index("_Atom_chem_shift.Val")
                    val_err_idx = tag_names.index("_Atom_chem_shift.Val_err")
                    atom_type_idx = tag_names.index("_Atom_chem_shift.Atom_type")
                except ValueError as e:
                    print(f"Warning: Missing expected column in {bmrb_id}: {e}", file=sys.stderr)
                    continue

                # Process each row
                for row in loop.data:
                    try:
                        seq_id = int(row[seq_id_idx])
                        residue_type = row[comp_id_idx]
                        atom_name = row[atom_id_idx]
                        shift_value = float(row[val_idx])
                        shift_error = row[val_err_idx]
                        atom_type = row[atom_type_idx]

                        # Convert error to float or None
                        if shift_error and shift_error != ".":
                            try:
                                shift_error = float(shift_error)
                            except ValueError:
                                shift_error = None
                        else:
                            shift_error = None

                        rows.append({
                            "bmrb_id": bmrb_id,
                            "residue_seq_id": seq_id,
                            "residue_type": residue_type,
                            "atom_name": atom_name,
                            "atom_type": atom_type,
                            "shift_value": shift_value,
                            "shift_error": shift_error,
                            "ph": ph,
                            "temperature": temperature,
                            "pressure": pressure,
                            "citation": None,  # Could extract from entry citations
                        })
                    except (ValueError, IndexError) as e:
                        print(f"Warning: Skipping malformed row in {bmrb_id}: {e}", file=sys.stderr)
                        continue

    return rows


def download_entry(entry_id: str) -> List[Dict[str, Any]]:
    """
    Download and parse a single BMRB entry

    Args:
        entry_id: BMRB entry ID (e.g., "15000")

    Returns:
        List of chemical shift data dictionaries
    """
    print(f"Downloading BMRB entry {entry_id}...", file=sys.stderr)
    try:
        entry = nmrstar.Entry.from_database(entry_id)
        shifts = parse_chemical_shifts(entry)
        print(f"  -> Found {len(shifts)} chemical shifts", file=sys.stderr)
        return shifts
    except Exception as e:
        print(f"Error downloading {entry_id}: {e}", file=sys.stderr)
        return []


def download_all_protein_entries() -> List[Dict[str, Any]]:
    """
    Download chemical shifts from all protein entries in BMRB

    Note: This downloads ALL protein entries and may take a long time!
    Consider using a list of specific entry IDs instead.

    Returns:
        List of chemical shift data dictionaries
    """
    print("Warning: Downloading ALL protein entries will take a long time!", file=sys.stderr)
    print("Consider using --entry-ids to specify specific entries.", file=sys.stderr)

    # Get list of all protein entries
    # Note: This requires the BMRB API or a pre-compiled list
    # For now, we'll use a small sample list
    entry_ids = ["15000", "15153", "15357"]  # Ubiquitin, GB1, Protein G

    all_shifts = []
    for entry_id in entry_ids:
        shifts = download_entry(entry_id)
        all_shifts.extend(shifts)

    return all_shifts


def main():
    parser = argparse.ArgumentParser(description="Download BMRB chemical shift data")
    parser.add_argument("output", type=str, help="Output Parquet file path")
    parser.add_argument("--entry-ids", nargs="+", help="Specific BMRB entry IDs to download")
    parser.add_argument("--all", action="store_true", help="Download all protein entries (slow!)")

    args = parser.parse_args()

    # Collect chemical shifts
    all_shifts = []

    if args.entry_ids:
        # Download specific entries
        for entry_id in args.entry_ids:
            shifts = download_entry(entry_id)
            all_shifts.extend(shifts)
    elif args.all:
        # Download all protein entries
        all_shifts = download_all_protein_entries()
    else:
        # Default: download a few common test proteins
        print("No entry IDs specified. Downloading test set (ubiquitin, GB1, Protein G)...", file=sys.stderr)
        for entry_id in ["15000", "15153", "15357"]:
            shifts = download_entry(entry_id)
            all_shifts.extend(shifts)

    if not all_shifts:
        print("Error: No chemical shifts downloaded!", file=sys.stderr)
        sys.exit(1)

    # Convert to DataFrame
    df = pd.DataFrame(all_shifts)

    # Ensure output directory exists
    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    # Write to Parquet
    print(f"Writing {len(df)} chemical shifts to {args.output}...", file=sys.stderr)
    df.to_parquet(args.output, compression="snappy", index=False)

    print(f"Done! Saved to {args.output}", file=sys.stderr)

    # Print summary
    print(f"\nSummary:", file=sys.stderr)
    print(f"  Total shifts: {len(df)}", file=sys.stderr)
    print(f"  Unique BMRB IDs: {df['bmrb_id'].nunique()}", file=sys.stderr)
    print(f"  Residue types: {', '.join(df['residue_type'].unique()[:10])}", file=sys.stderr)
    print(f"  Atom types: {', '.join(df['atom_type'].unique())}", file=sys.stderr)


if __name__ == "__main__":
    main()
