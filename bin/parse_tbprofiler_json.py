#!/usr/bin/env python3

import argparse
import csv
import json


def write_summary(report, outfile):

    fieldnames = [
        "id",
        "date",
        "strain",
        "drug_resistance",
        "median_depth"
    ]

    with open(outfile, "w", newline="") as f:

        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()

        writer.writerow({
            "id": report.get("id", ""),
            "date": report.get("timestamp", "").split("T")[0],
            "strain": report.get("sub_lineage", ""),
            "drug_resistance": report.get("drtype", ""),
            "median_depth": report.get("qc", {}).get("genome_median_depth", "")
        })


def write_lineage(report, sample_id, outfile):

    fieldnames = [
        "sample_id",
        "lineage",
        "family",
        "rd",
        "fraction"
    ]

    with open(outfile, "w", newline="") as f:

        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()

        for row in report.get("lineage", []):

            writer.writerow({
                "sample_id": sample_id,
                "lineage": str(row.get("lineage") or "").removeprefix("lineage"),
                "family": row.get("family", ""),
                "rd": row.get("rd", ""),
                "fraction": row.get("fraction", "")
            })


def write_resistance(report, sample_id, outfile):

    fieldnames = [
        "sample_id",
        "drug",
        "genotypic_resistance"
    ]

    with open(outfile, "w", newline="") as f:

        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()

        for row in report.get("drug_resistance_interpretation", []):

            writer.writerow({
                "sample_id": sample_id,
                "drug": row.get("drug", "").capitalize(),
                "genotypic_resistance": row.get("interpretation", "")
            })


def write_resistance_mutations(report, sample_id, outfile):

    fieldnames = [
        "sample_id",
        "drug",
        "gene",
        "mutation",
        "estimated_fraction",
        "comment"
    ]

    # Build lookup of resistance variants
    variant_lookup = {}

    for variant in report.get("dr_variants", []):

        gene = variant.get("gene_name", "")
        change = variant.get("change", "")

        if gene and change:

            key = f"{gene}:{change}"

            variant_lookup.setdefault(key, []).append(variant)

    with open(outfile, "w", newline="") as f:

        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()

        for row in report.get("drug_resistance_interpretation", []):

            drug = row.get("drug", "")

            comments = list(dict.fromkeys(
                comment
                for comment in row.get("comments", [])
                if comment
            ))

            comment_text = " | ".join(comments)

            for mechanism in row.get("resistance_mechanisms", []):

                # Intrinsic resistance is recorded in the comments
                if mechanism == "intrinsic_resistance":
                    continue

                if ":" not in mechanism:
                    continue

                gene, mutation = mechanism.split(":", 1)

                variants = variant_lookup.get(mechanism, [])

                if variants:

                    for variant in variants:

                        fraction = variant.get("freq")

                        writer.writerow({
                            "sample_id": sample_id,
                            "drug": drug.capitalize(),
                            "gene": gene,
                            "mutation": mutation,
                            "estimated_fraction": (
                                f"{fraction:.2f}"
                                if fraction is not None else ""
                            ),
                            "comment": comment_text
                        })

                else:

                    writer.writerow({
                        "sample_id": sample_id,
                        "drug": drug.capitalize(),
                        "gene": gene,
                        "mutation": mutation,
                        "estimated_fraction": "",
                        "comment": comment_text
                    })


def main(args):

    with open(args.json) as f:
        report = json.load(f)

    sample_id = args.sample_id or report.get("id", "")
    prefix = args.prefix or sample_id

    write_summary(
        report,
        prefix + "_tbprofiler_summary.csv"
    )

    write_lineage(
        report,
        sample_id,
        prefix + "_tbprofiler_lineage.csv"
    )

    write_resistance(
        report,
        sample_id,
        prefix + "_tbprofiler_resistance.csv"
    )

    write_resistance_mutations(
        report,
        sample_id,
        prefix + "_tbprofiler_resistance_mutations.csv"
    )


if __name__ == "__main__":

    parser = argparse.ArgumentParser(
        description="Parse TBProfiler JSON outputs"
    )

    parser.add_argument("--json", required=True, help="TBProfiler JSON file")
    parser.add_argument("--sample-id")
    parser.add_argument("--prefix")

    args = parser.parse_args()

    main(args)