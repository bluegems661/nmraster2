#!/usr/bin/env python3
"""
Download ALL protein BMRB entries and extract chemical shifts

This script downloads chemical shift data from ALL protein entries in BMRB
(~17,000 entries) and exports them to Parquet format.

This will take several hours to complete. Progress is saved incrementally
so the script can be resumed if interrupted.

Usage:
    python3 scripts/download_all_bmrb.py data/bmrb/processed/chemical_shifts_all.parquet
"""

import argparse
import sys
import time
from pathlib import Path
from typing import List, Dict, Any
import os

try:
    import pynmrstar as nmrstar
    import pandas as pd
except ImportError as e:
    print(f"Error: Missing required Python package: {e}", file=sys.stderr)
    print("Install with: pip install pynmrstar pandas pyarrow", file=sys.stderr)
    sys.exit(1)


def parse_chemical_shifts(entry: nmrstar.Entry) -> List[Dict[str, Any]]:
    """Extract chemical shift data from a BMRB entry"""
    rows = []
    bmrb_id = entry.entry_id

    # Find assigned chemical shifts saveframe
    for saveframe in entry.get_saveframes_by_category("assigned_chemical_shifts"):
        # Extract chemical shifts from loop
        for loop in saveframe.loops:
            if loop.category == "_Atom_chem_shift":
                # Get tag names
                tag_names = loop.get_tag_names()

                # Find column indices
                try:
                    seq_id_idx = tag_names.index("_Atom_chem_shift.Seq_ID")
                    comp_id_idx = tag_names.index("_Atom_chem_shift.Comp_ID")
                    atom_id_idx = tag_names.index("_Atom_chem_shift.Atom_ID")
                    val_idx = tag_names.index("_Atom_chem_shift.Val")
                    val_err_idx = tag_names.index("_Atom_chem_shift.Val_err")
                    atom_type_idx = tag_names.index("_Atom_chem_shift.Atom_type")
                except ValueError:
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
                            "ph": None,
                            "temperature": None,
                            "pressure": None,
                            "citation": None,
                        })
                    except (ValueError, IndexError):
                        continue

    return rows


def download_entry(entry_id: str) -> List[Dict[str, Any]]:
    """Download and parse a single BMRB entry"""
    try:
        entry = nmrstar.Entry.from_database(entry_id)
        shifts = parse_chemical_shifts(entry)
        return shifts
    except Exception as e:
        print(f"  Error downloading {entry_id}: {e}", file=sys.stderr)
        return []


def main():
    parser = argparse.ArgumentParser(description="Download ALL protein BMRB entries")
    parser.add_argument("output", type=str, help="Output Parquet file path")
    parser.add_argument("--entry-list", type=str, default="data/bmrb/protein_entries.txt",
                        help="File containing list of entry IDs (one per line)")
    parser.add_argument("--batch-size", type=int, default=100,
                        help="Save progress every N entries")
    parser.add_argument("--start-from", type=int, default=0,
                        help="Start from entry index (for resuming)")

    args = parser.parse_args()

    # Load entry list
    entry_list_path = Path(args.entry_list)
    if not entry_list_path.exists():
        print(f"Error: Entry list not found: {entry_list_path}", file=sys.stderr)
        sys.exit(1)

    with open(entry_list_path) as f:
        entry_ids = [line.strip() for line in f if line.strip()]

    print(f"Found {len(entry_ids)} protein entries to download", file=sys.stderr)
    print(f"Starting from entry {args.start_from}", file=sys.stderr)
    print(f"Saving progress every {args.batch_size} entries", file=sys.stderr)
    print(f"Output: {args.output}", file=sys.stderr)
    print("", file=sys.stderr)
    print("This will take several hours. Press Ctrl+C to pause (progress will be saved).", file=sys.stderr)
    print("=" * 80, file=sys.stderr)
    print("", file=sys.stderr)

    # Ensure output directory exists
    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    all_shifts = []
    start_time = time.time()
    successful = 0
    failed = 0

    try:
        for idx, entry_id in enumerate(entry_ids[args.start_from:], start=args.start_from):
            # Download entry
            shifts = download_entry(entry_id)

            if shifts:
                all_shifts.extend(shifts)
                successful += 1
                status = f"✓ {len(shifts)} shifts"
            else:
                failed += 1
                status = "✗ no data"

            # Progress update
            elapsed = time.time() - start_time
            rate = (idx + 1 - args.start_from) / elapsed if elapsed > 0 else 0
            eta_seconds = (len(entry_ids) - idx - 1) / rate if rate > 0 else 0
            eta_hours = eta_seconds / 3600

            print(f"[{idx+1}/{len(entry_ids)}] {entry_id}: {status} | "
                  f"{successful} OK, {failed} failed | "
                  f"{len(all_shifts):,} total shifts | "
                  f"ETA: {eta_hours:.1f}h",
                  file=sys.stderr)

            # Save progress periodically
            if (idx + 1) % args.batch_size == 0 and all_shifts:
                print(f"\n>>> Saving progress ({len(all_shifts):,} shifts)...", file=sys.stderr)
                df = pd.DataFrame(all_shifts)
                df.to_parquet(args.output, compression="snappy", index=False)
                print(f">>> Saved to {args.output}\n", file=sys.stderr)

    except KeyboardInterrupt:
        print("\n\n>>> Interrupted by user. Saving progress...", file=sys.stderr)

    # Final save
    if all_shifts:
        print(f"\n>>> Final save ({len(all_shifts):,} shifts)...", file=sys.stderr)
        df = pd.DataFrame(all_shifts)
        df.to_parquet(args.output, compression="snappy", index=False)
        print(f">>> Saved to {args.output}", file=sys.stderr)

        # Summary
        print("\n" + "=" * 80, file=sys.stderr)
        print("SUMMARY:", file=sys.stderr)
        print(f"  Entries processed: {successful + failed}", file=sys.stderr)
        print(f"  Successful: {successful}", file=sys.stderr)
        print(f"  Failed: {failed}", file=sys.stderr)
        print(f"  Total chemical shifts: {len(df):,}", file=sys.stderr)
        print(f"  Unique BMRB IDs: {df['bmrb_id'].nunique()}", file=sys.stderr)
        print(f"  Residue types: {len(df['residue_type'].unique())}", file=sys.stderr)
        print(f"  Atom types: {', '.join(df['atom_type'].unique())}", file=sys.stderr)
        print(f"  Output: {args.output}", file=sys.stderr)

        elapsed = time.time() - start_time
        print(f"  Time elapsed: {elapsed/3600:.2f} hours", file=sys.stderr)
    else:
        print("Error: No chemical shifts downloaded!", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
