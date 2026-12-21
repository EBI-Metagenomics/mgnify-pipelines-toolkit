# Copyright 2026 EMBL - European Bioinformatics Institute
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
# https://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.


import csv
from pathlib import Path

import pytest
from click.testing import CliRunner

from mgnify_pipelines_toolkit.analysis.assembly.summarise_sanntis_bgcs import cli, main

GffFeature = tuple[str, int, int, str]
CDS_FEATURE: GffFeature = ("CDS", 1, 5, "ID=cds;sanntis_probability=0.900")


def _write_gff(path: Path, *features: GffFeature) -> None:
    """Write SanntiS GFF rows on a single test contig.

    :param path: Path to the GFF file.
    :param features: Feature type, start, end and raw attribute string for each row.
    """
    with path.open("w", newline="") as handle:
        handle.write("##gff-version 3\n")
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE)
        for feature_type, start, end, attributes in features:
            writer.writerow(("contig", "SanntiS", feature_type, start, end, ".", ".", ".", attributes))


@pytest.mark.parametrize("feature_type", ["CLUSTER", "CLUSTER_border"])
def test_main_summarises_cluster_features_and_skips_cds(tmp_path: Path, feature_type: str) -> None:
    """Write a summary of cluster features through the Python API.

    :param tmp_path: Directory for the input and output files.
    :param feature_type: Type of cluster feature to summarise.
    """
    gff = tmp_path / "sanntis.gff"
    attributes = "ID=valid;nearest_MiBIG=BGC0000001;nearest_MiBIG_class=NRP"
    _write_gff(gff, CDS_FEATURE, (feature_type, 1, 5, attributes))
    output = tmp_path / "summary.tsv"

    main(gff, output)

    with output.open(newline="") as handle:
        assert list(csv.reader(handle, delimiter="\t")) == [
            ["nearest_mibig", "nearest_mibig_class", "description", "count"],
            ["BGC0000001", "NRP", "Nonribosomal Peptide", "1"],
        ]


def test_cli_summarises_full_sanntis_gff(tmp_path: Path) -> None:
    """Count the cluster and its border from a full SanntiS GFF.

    :param tmp_path: Directory for the GFF and summary files.
    """
    gff = tmp_path / "sanntis.gff"
    mibig = "nearest_MiBIG=BGC0000001;nearest_MiBIG_class=NRP"
    _write_gff(
        gff,
        ("CLUSTER", 1, 30, f"ID=cluster;{mibig}"),
        ("CLUSTER_border", 1, 20, f"ID=cluster_1;{mibig}"),
        CDS_FEATURE,
    )
    output = tmp_path / "summary.tsv"

    result = CliRunner().invoke(cli, ["-i", str(gff), "-o", str(output)])

    assert result.exit_code == 0
    with output.open(newline="") as handle:
        assert list(csv.reader(handle, delimiter="\t")) == [
            ["nearest_mibig", "nearest_mibig_class", "description", "count"],
            ["BGC0000001", "NRP", "Nonribosomal Peptide", "2"],
        ]


@pytest.mark.parametrize("features", [None, (), (CDS_FEATURE,)], ids=["empty", "header-only", "cds-only"])
def test_cli_warns_when_gff_has_no_clusters(tmp_path: Path, caplog: pytest.LogCaptureFixture, features: tuple[GffFeature, ...] | None) -> None:
    """Exit successfully when the GFF has no cluster rows.

    :param tmp_path: Directory for the input and output paths.
    :param caplog: Captured log messages.
    :param features: GFF features. None creates an empty file with no header.
    """
    gff = tmp_path / "sanntis.gff"
    if features is None:
        gff.touch()
    else:
        _write_gff(gff, *features)
    output = tmp_path / "summary.tsv"

    result = CliRunner().invoke(cli, ["-i", str(gff), "-o", str(output)])

    assert result.exit_code == 0
    assert caplog.messages == [f"No cluster or cluster-border rows found in SanntiS GFF: {gff}"]
    assert not output.exists()


@pytest.mark.parametrize(
    ("attributes", "expected_error"),
    [
        pytest.param("nearest_MiBIG=BGC0000002", "Empty MIBiG class", id="missing-class"),
        pytest.param("nearest_MiBIG=BGC0000002;nearest_MiBIG_class", "Empty MIBiG class", id="bare-class"),
        pytest.param("nearest_MiBIG_class=NRP", "Empty MIBiG accession", id="missing-accession"),
    ],
)
def test_cli_rejects_hits_with_missing_mibig_attributes(tmp_path: Path, attributes: str, expected_error: str) -> None:
    """Reject an invalid entry even when another entry is valid.

    :param tmp_path: Directory for the GFF input and expected TSV output.
    :param attributes: MIBiG attributes for the invalid hit.
    :param expected_error: Expected start of the error message.
    """
    gff = tmp_path / "sanntis.gff"
    valid_attributes = "ID=valid;nearest_MiBIG=BGC0000001;nearest_MiBIG_class=NRP"
    _write_gff(
        gff,
        ("CLUSTER", 1, 5, valid_attributes),
        ("CLUSTER", 6, 10, f"ID=invalid;{attributes}"),
    )

    output = tmp_path / "summary.tsv"
    result = CliRunner().invoke(cli, ["--sanntis-gff", str(gff), "--output", str(output)])

    assert result.exit_code == 1
    assert isinstance(result.exception, ValueError)
    assert str(result.exception) == f"{expected_error} in SanntiS output for feature invalid"
    assert not output.exists()
