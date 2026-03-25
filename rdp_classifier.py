#!/usr/bin/env python
"""
Galaxy wrapper script for RDP Classifier.
Handles input/output conversion and invokes the RDP Classifier command-line tool.
"""

import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile
from datetime import datetime


def parse_args():
    parser = argparse.ArgumentParser(
        description="Galaxy wrapper for RDP Classifier"
    )
    parser.add_argument(
        "--input", required=True,
        help="Input FASTA file path"
    )
    parser.add_argument(
        "--output", required=True,
        help="Output classification file path"
    )
    parser.add_argument(
        "--hierarchical_output", required=True,
        help="Output hierarchical counts file path"
    )
    parser.add_argument(
        "--taxonomy_qiime", default=None,
        help="Output QIIME-style taxonomy table path"
    )
    parser.add_argument(
        "--taxonomy_wide", default=None,
        help="Output wide-format taxonomy table path"
    )
    parser.add_argument(
        "--abundance_table", default=None,
        help="Optional input abundance/OTU table"
    )
    parser.add_argument(
        "--merged_classic", default=None,
        help="Output merged classic OTU table with taxonomy"
    )
    parser.add_argument(
        "--merged_biom", default=None,
        help="Output merged BIOM JSON file with taxonomy metadata"
    )
    parser.add_argument(
        "--gene", default="16srrna",
        choices=["16srrna", "fungallsu", "fungalits_warcup", "fungalits_unite"],
        help="Gene target for classification"
    )
    parser.add_argument(
        "--confidence", type=float, default=0.8,
        help="Confidence cutoff (0.0-1.0)"
    )
    parser.add_argument(
        "--format", default="tab",
        choices=["tab", "xml", "biom"],
        help="Output format"
    )
    parser.add_argument(
        "--custom_training", default=None,
        help="Path to custom training data (tar.gz from RDP Train tool)"
    )
    return parser.parse_args()


FORMAT_MAP = {
    "tab": "fixrank",
    "xml": "allrank",
    "biom": "biom",
}

RANK_PREFIXES = {
    "domain": "d__",
    "phylum": "p__",
    "class": "c__",
    "order": "o__",
    "family": "f__",
    "genus": "g__",
}

RANK_ORDER = ["domain", "phylum", "class", "order", "family", "genus"]


def extract_training_model(archive_path, extract_dir):
    """Extract tar.gz training model and return path to .properties file.

    Supports both tar.gz archives (from RDP Train tool) and plain
    .properties files (legacy/direct input).
    """
    # Check if it's actually a tar.gz
    if tarfile.is_tarfile(archive_path):
        with tarfile.open(archive_path, "r:*") as tar:
            tar.extractall(path=extract_dir)
        # Find .properties file
        for fname in os.listdir(extract_dir):
            if fname.endswith(".properties"):
                props_path = os.path.join(extract_dir, fname)
                print(f"Using training model: {props_path}")
                return props_path
        # Check subdirectories
        for root, dirs, files in os.walk(extract_dir):
            for fname in files:
                if fname.endswith(".properties"):
                    props_path = os.path.join(root, fname)
                    print(f"Using training model: {props_path}")
                    return props_path
        sys.exit(
            "Error: No .properties file found in training archive. "
            "Please ensure the archive was created by the RDP Train tool."
        )
    else:
        # Might be a plain .properties file (legacy support)
        # Copy it to extract_dir so relative paths still work
        dest = os.path.join(extract_dir, os.path.basename(archive_path))
        shutil.copyfile(archive_path, dest)
        print(f"Using training file directly: {dest}")
        return dest


def parse_fixrank_line(line):
    """Parse a fixrank classification line into structured data."""
    fields = line.strip().split("\t")
    feature_id = fields[0]

    ranks = {}
    i = 2  # skip ID and orientation
    while i + 2 < len(fields):
        taxon = fields[i].strip()
        rank = fields[i + 1].strip().lower()
        try:
            conf = float(fields[i + 2].strip())
        except (ValueError, IndexError):
            conf = 0.0
        if rank in RANK_ORDER:
            ranks[rank] = (taxon, conf)
        i += 3

    return feature_id, ranks


def build_taxonomy_dict(classification_file):
    """Parse classification file and return dict mapping feature_id to taxonomy info."""
    taxonomy = {}
    with open(classification_file, "r") as fin:
        for line in fin:
            if not line.strip():
                continue
            feature_id, ranks = parse_fixrank_line(line)

            taxon_parts = []
            min_conf = 1.0
            for rank in RANK_ORDER:
                if rank in ranks:
                    taxon, conf = ranks[rank]
                    prefix = RANK_PREFIXES.get(rank, "")
                    taxon_parts.append(f"{prefix}{taxon}")
                    min_conf = min(min_conf, conf)

            taxonomy[feature_id] = {
                "qiime_string": ";".join(taxon_parts),
                "ranks": ranks,
                "min_confidence": min_conf,
                "lineage": [ranks[r][0] if r in ranks else "Unclassified" for r in RANK_ORDER],
            }
    return taxonomy


def generate_qiime_taxonomy(classification_file, output_file):
    """Generate QIIME-style taxonomy table."""
    taxonomy = build_taxonomy_dict(classification_file)
    with open(output_file, "w") as fout:
        writer = csv.writer(fout, delimiter="\t")
        writer.writerow(["Feature ID", "Taxon", "Confidence"])
        for feature_id, info in taxonomy.items():
            writer.writerow([feature_id, info["qiime_string"], f"{info['min_confidence']:.4f}"])


def generate_wide_taxonomy(classification_file, output_file):
    """Generate wide-format taxonomy table."""
    taxonomy = build_taxonomy_dict(classification_file)
    with open(output_file, "w") as fout:
        writer = csv.writer(fout, delimiter="\t")
        header = ["Feature ID"]
        for rank in RANK_ORDER:
            header.append(rank.capitalize())
            header.append(f"{rank.capitalize()}_confidence")
        writer.writerow(header)

        for feature_id, info in taxonomy.items():
            row = [feature_id]
            for rank in RANK_ORDER:
                if rank in info["ranks"]:
                    taxon, conf = info["ranks"][rank]
                    row.append(taxon)
                    row.append(f"{conf:.4f}")
                else:
                    row.append("Unclassified")
                    row.append("0.0000")
            writer.writerow(row)


def read_abundance_table(filepath):
    """Read an abundance table (OTU/ASV table)."""
    sample_ids = []
    data = {}

    with open(filepath, "r") as fin:
        header_line = None
        for line in fin:
            stripped = line.strip()
            if not stripped:
                continue
            if stripped.startswith("#OTU ID") or stripped.startswith("#OTU_ID"):
                header_line = stripped
                break
            elif stripped.startswith("#"):
                continue
            else:
                header_line = stripped
                break

        if header_line is None:
            sys.stderr.write("Warning: Empty abundance table\n")
            return sample_ids, data

        fields = header_line.split("\t")
        if fields[-1].lower() in ("taxonomy", "consensus lineage", "taxon"):
            sample_ids = fields[1:-1]
            has_taxonomy_col = True
        else:
            sample_ids = fields[1:]
            has_taxonomy_col = False

        for line in fin:
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            fields = stripped.split("\t")
            feature_id = fields[0]

            if has_taxonomy_col:
                count_fields = fields[1:-1]
            else:
                count_fields = fields[1:len(sample_ids) + 1]

            counts = []
            for val in count_fields:
                try:
                    counts.append(float(val))
                except ValueError:
                    counts.append(0.0)

            while len(counts) < len(sample_ids):
                counts.append(0.0)

            data[feature_id] = counts

    return sample_ids, data


def generate_merged_classic(classification_file, abundance_file, output_file):
    """Generate classic OTU table with taxonomy column appended."""
    taxonomy = build_taxonomy_dict(classification_file)
    sample_ids, abundance = read_abundance_table(abundance_file)

    if not sample_ids:
        sys.stderr.write("Warning: No samples found in abundance table\n")
        with open(output_file, "w") as f:
            f.write("#OTU ID\ttaxonomy\n")
        return

    with open(output_file, "w") as fout:
        fout.write("# Constructed from RDP Classifier results and abundance table\n")
        header = ["#OTU ID"] + sample_ids + ["taxonomy"]
        fout.write("\t".join(header) + "\n")

        for feature_id, counts in abundance.items():
            if feature_id in taxonomy:
                tax_string = taxonomy[feature_id]["qiime_string"]
            else:
                tax_string = "Unclassified"
                sys.stderr.write(
                    f"Warning: Feature '{feature_id}' not found in classification results\n"
                )

            count_strs = []
            for c in counts:
                if c == int(c):
                    count_strs.append(str(int(c)))
                else:
                    count_strs.append(f"{c:.6g}")

            row = [feature_id] + count_strs + [tax_string]
            fout.write("\t".join(row) + "\n")

    matched = sum(1 for fid in abundance if fid in taxonomy)
    total = len(abundance)
    sys.stderr.write(
        f"Merged classic table: {matched}/{total} features matched with taxonomy\n"
    )


def generate_merged_biom(classification_file, abundance_file, output_file):
    """Generate BIOM 1.0 JSON format with taxonomy metadata."""
    taxonomy = build_taxonomy_dict(classification_file)
    sample_ids, abundance = read_abundance_table(abundance_file)

    if not sample_ids:
        sys.stderr.write("Warning: No samples found in abundance table\n")
        biom_obj = {
            "id": "RDP_Classifier_merged",
            "format": "Biological Observation Matrix 1.0.0",
            "type": "OTU table",
            "generated_by": "RDP Classifier Galaxy wrapper",
            "date": datetime.utcnow().isoformat(),
            "matrix_type": "dense",
            "matrix_element_type": "float",
            "shape": [0, 0],
            "rows": [],
            "columns": [],
            "data": [],
        }
        with open(output_file, "w") as fout:
            json.dump(biom_obj, fout, indent=2)
        return

    feature_ids = list(abundance.keys())

    rows = []
    for fid in feature_ids:
        if fid in taxonomy:
            tax_list = []
            for rank, name in zip(RANK_ORDER, taxonomy[fid]["lineage"]):
                prefix = RANK_PREFIXES.get(rank, "")
                tax_list.append(f"{prefix}{name}")
            row_meta = {"id": fid, "metadata": {"taxonomy": tax_list}}
        else:
            row_meta = {
                "id": fid,
                "metadata": {"taxonomy": [f"{RANK_PREFIXES[r]}Unclassified" for r in RANK_ORDER]},
            }
        rows.append(row_meta)

    columns = [{"id": sid, "metadata": None} for sid in sample_ids]

    data = [abundance[fid] for fid in feature_ids]

    biom_obj = {
        "id": "RDP_Classifier_merged",
        "format": "Biological Observation Matrix 1.0.0",
        "format_url": "http://biom-format.org",
        "type": "OTU table",
        "generated_by": "RDP Classifier Galaxy wrapper v2.14",
        "date": datetime.utcnow().isoformat(),
        "matrix_type": "dense",
        "matrix_element_type": "float",
        "shape": [len(feature_ids), len(sample_ids)],
        "rows": rows,
        "columns": columns,
        "data": data,
    }

    with open(output_file, "w") as fout:
        json.dump(biom_obj, fout, indent=2)

    matched = sum(1 for fid in feature_ids if fid in taxonomy)
    sys.stderr.write(
        f"Merged BIOM: {matched}/{len(feature_ids)} features matched with taxonomy\n"
    )


def run_classifier(args):
    """Build and execute the RDP Classifier command."""
    output_format = FORMAT_MAP.get(args.format, "fixrank")

    with tempfile.TemporaryDirectory() as tmp_dir:
        tmp_output = os.path.join(tmp_dir, "classification.txt")
        tmp_hier = os.path.join(tmp_dir, "hierarchical.txt")

        cmd = [
            "rdp_classifier",
            "classify",
            "--conf", str(args.confidence),
            "--format", output_format,
            "--gene", args.gene,
            "--outputFile", tmp_output,
            "--hier_outfile", tmp_hier,
        ]

        # Handle custom training data (tar.gz from RDP Train tool)
        model_dir = None
        if args.custom_training:
            model_dir = os.path.join(tmp_dir, "custom_model")
            os.makedirs(model_dir)
            properties_path = extract_training_model(
                args.custom_training, model_dir
            )
            cmd.extend(["--train_propfile", properties_path])

        cmd.append(args.input)

        print(f"Running: {' '.join(cmd)}")
        sys.stdout.flush()

        try:
            result = subprocess.run(
                cmd,
                capture_output=True,
                text=True,
                check=False,
            )
        except FileNotFoundError:
            sys.exit(
                "Error: RDP Classifier ('rdp_classifier') not found. "
                "Ensure rdp_classifier is installed via conda."
            )

        if result.returncode != 0:
            sys.stderr.write("RDP Classifier STDERR:\n")
            sys.stderr.write(result.stderr)
            sys.exit(
                f"RDP Classifier failed with exit code {result.returncode}"
            )

        if result.stderr:
            sys.stderr.write(result.stderr)

        # Copy main outputs
        copy_file(tmp_output, args.output)
        copy_file(tmp_hier, args.hierarchical_output)

        # Generate taxonomy tables
        has_valid_output = (
            args.format == "tab"
            and os.path.exists(tmp_output)
            and os.path.getsize(tmp_output) > 0
        )

        if has_valid_output:
            if args.taxonomy_qiime:
                try:
                    generate_qiime_taxonomy(tmp_output, args.taxonomy_qiime)
                except Exception as e:
                    sys.stderr.write(f"Warning: Failed to generate QIIME taxonomy: {e}\n")
                    _write_empty_qiime(args.taxonomy_qiime)

            if args.taxonomy_wide:
                try:
                    generate_wide_taxonomy(tmp_output, args.taxonomy_wide)
                except Exception as e:
                    sys.stderr.write(f"Warning: Failed to generate wide taxonomy: {e}\n")
                    _write_empty_wide(args.taxonomy_wide)

            if args.abundance_table:
                if args.merged_classic:
                    try:
                        generate_merged_classic(
                            tmp_output, args.abundance_table, args.merged_classic
                        )
                    except Exception as e:
                        sys.stderr.write(
                            f"Warning: Failed to generate merged classic table: {e}\n"
                        )
                        with open(args.merged_classic, "w") as f:
                            f.write("#OTU ID\ttaxonomy\n")

                if args.merged_biom:
                    try:
                        generate_merged_biom(
                            tmp_output, args.abundance_table, args.merged_biom
                        )
                    except Exception as e:
                        sys.stderr.write(
                            f"Warning: Failed to generate merged BIOM: {e}\n"
                        )
                        with open(args.merged_biom, "w") as f:
                            json.dump({"error": str(e)}, f)
        else:
            if args.taxonomy_qiime:
                _write_empty_qiime(args.taxonomy_qiime)
            if args.taxonomy_wide:
                _write_empty_wide(args.taxonomy_wide)

    print("RDP Classifier completed successfully.")


def _write_empty_qiime(path):
    with open(path, "w") as f:
        f.write("Feature ID\tTaxon\tConfidence\n")


def _write_empty_wide(path):
    with open(path, "w") as f:
        header = ["Feature ID"]
        for rank in RANK_ORDER:
            header.append(rank.capitalize())
            header.append(f"{rank.capitalize()}_confidence")
        f.write("\t".join(header) + "\n")


def copy_file(src, dst):
    """Copy file from src to dst, handling missing files."""
    if os.path.exists(src):
        shutil.copyfile(src, dst)
    else:
        with open(dst, "w") as f_out:
            pass
        sys.stderr.write(f"Warning: Expected output file not found: {src}\n")


if __name__ == "__main__":
    args = parse_args()
    run_classifier(args)
