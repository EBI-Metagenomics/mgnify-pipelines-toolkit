#!/usr/bin/env python
# -*- coding: utf-8 -*-

# Copyright 2025 EMBL - European Bioinformatics Institute
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
# http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

import argparse
import logging

import pandas as pd

from mgnify_pipelines_toolkit.analysis.shared.gff.io import iter_gff_rows, parse_attr_str

logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s: %(message)s")

SANNTIS_VERSION = "0.9.6"

f"""
Script parses SanntiS GFF output and adds descriptions of annotated MIBiGs classes.
Descriptions were pre-parsed for version {SANNTIS_VERSION} and stored as a dictionary.
"""

DESCRIPTIONS = {
    "Polyketide": "Built from iterative condensation of acetate units derived from acetyl-CoA",
    "Terpene": "Composed of isoprene (C5) units derived from isopentenyl pyrophosphate",
    "Alkaloid": "Nitrogen-containing compounds derived from amino acids (e.g., ornithine, lysine, tyrosine, tryptophan)",
    "RiPP": "Ribosomally synthesised and Post-translationally modified Peptide",
    "NRP": "Nonribosomal Peptide",
    "Saccharide": "Carbohydrate-based natural products (e.g., aminoglycoside antibiotics)",
    "Other": "Catch-all class for clusters encoding metabolites outside main classes (e.g., cyclitols, indolocarbazoles, and phosphonates)",
}


def describe_mibig_class(mibig_class: str) -> str:
    """
    Build a description for a MIBiG class reported by SanntiS.
    Hybrid classes (e.g. "NRP Polyketide", "Polyketide Saccharide") are space-separated,
    so each class is described separately and the descriptions are joined with "; ".

    :raises ValueError: if the class is empty or any of its parts has no description in DESCRIPTIONS.
    """
    if pd.isna(mibig_class) or not str(mibig_class).strip():
        raise ValueError("Empty MIBiG class in SanntiS output, cannot build a description")
    descriptions = []
    for single_class in str(mibig_class).split():
        if single_class not in DESCRIPTIONS:
            raise ValueError(
                f"No description for MIBiG class '{single_class}' (in '{mibig_class}'). "
                f"Known classes: {', '.join(DESCRIPTIONS)}. Add it to DESCRIPTIONS."
            )
        descriptions.append(DESCRIPTIONS[single_class])
    return "; ".join(descriptions)


def parse_args():
    description = (
        "Sanntis output summary generator. "
        "Script takes SanntiS GFF and counts pairs of (nearest_MiBIG, nearest_MiBIG_class)."
        "It also adds pre-parsed descriptions of classes stored in that script as a dictionary. "
        f"Descriptions were taken from SanntiS docs v{SANNTIS_VERSION}."
    )
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("-i", "--sanntis-gff", help="SanntiS GFF", required=True)
    parser.add_argument("-o", "--output", help="SanntiS summary TSV output file.", required=True)
    args = parser.parse_args()
    return args.sanntis_gff, args.output


def main():
    input_gff, output_filename = parse_args()
    dict_list = [parse_attr_str(cols[8]) for _, cols in iter_gff_rows(input_gff)]

    df = pd.DataFrame(dict_list)
    df = df.rename(
        columns={
            "nearest_MiBIG": "nearest_mibig",
            "nearest_MiBIG_class": "nearest_mibig_class",
        }
    )
    df_grouped = df.groupby(["nearest_mibig", "nearest_mibig_class"]).size().reset_index(name="count")
    df_grouped = df_grouped.sort_values(by="count", ascending=False)

    df_grouped["description"] = df_grouped["nearest_mibig_class"].apply(describe_mibig_class)
    df_merged = df_grouped[["nearest_mibig", "nearest_mibig_class", "description", "count"]]
    df_merged.to_csv(output_filename, sep="\t", index=False)


if __name__ == "__main__":
    main()
