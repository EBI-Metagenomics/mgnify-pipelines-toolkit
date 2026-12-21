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

import logging
from pathlib import Path

import click
import pandas as pd

from mgnify_pipelines_toolkit.analysis.shared.gff.io import iter_gff_rows, parse_attr_str

logger = logging.getLogger(__name__)

SANNTIS_VERSION = "0.9.6"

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


def main(input_gff: Path, output_filename: Path) -> None:
    """Write a TSV summary of SanntiS hits.

    Log a warning and return if the GFF has no cluster or cluster-border rows.

    :param input_gff: Path to the SanntiS GFF, optionally compressed.
    :param output_filename: Path to the summary TSV.
    :raises ValueError: If a hit has a missing MIBiG attribute or an unknown class.
    """
    dict_list = []
    for _, columns in iter_gff_rows(input_gff):
        # Full SanntiS output includes CDS rows without MiBIG attributes.
        if columns[2] not in ("CLUSTER", "CLUSTER_border"):
            continue

        attributes = parse_attr_str(columns[8])
        feature_id = attributes.get("ID", "<unknown>")

        # Pandas drops rows with missing group keys.
        if not attributes.get("nearest_MiBIG_class", "").strip():
            raise ValueError(f"Empty MIBiG class in SanntiS output for feature {feature_id}")
        if not attributes.get("nearest_MiBIG", "").strip():
            raise ValueError(f"Empty MIBiG accession in SanntiS output for feature {feature_id}")

        dict_list.append(attributes)

    if not dict_list:
        logger.warning("No cluster or cluster-border rows found in SanntiS GFF: %s", input_gff)
        return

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


@click.command(
    help="Summarise SanntiS hits by MIBiG accession and class.",
    epilog=f"Class descriptions come from the SanntiS v{SANNTIS_VERSION} documentation.",
    context_settings={"help_option_names": ["-h", "--help"]},
)
@click.option("-i", "--sanntis-gff", "input_gff", type=click.Path(exists=True, dir_okay=False, path_type=Path), required=True, help="SanntiS GFF.")
@click.option("-o", "--output", "output_filename", type=click.Path(dir_okay=False, path_type=Path), required=True, help="Summary TSV output file.")
def cli(input_gff: Path, output_filename: Path) -> None:
    """Run the SanntiS summary command.

    :param input_gff: Path to the SanntiS GFF.
    :param output_filename: Path to the summary TSV.
    """
    main(input_gff, output_filename)


if __name__ == "__main__":
    cli()
