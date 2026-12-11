"""Tests for workflow/lib/geome.py, the GEOME sample sheet generator.

tests/data/geome/project446_subset.json is a real GEOME API response for
project 446, cut down to a few specimens with empty fields removed:
  - the 8 Foetorepus agassizii records (paired-end, on SRA);
  - USNM:FISH:411102, registered as two Sample records in two expeditions,
    only one of which has an SRA run;
  - USNM:FISH:415621, one Sample with two sequenced tissues;
  - CI_2095835a.1.1, a record with no SRA run.
Edge cases the real data do not show are built from synthetic records.
"""

import csv
import gzip
import json
import sys
from pathlib import Path

import pytest
import yaml
from jsonschema import Draft202012Validator

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "workflow" / "lib"))

import geome  # noqa: E402
from geome import GeomeError, bcid_from_safe_id, build_sheet, safe_id  # noqa: E402

FIXTURE = REPO / "tests" / "data" / "geome" / "project446_subset.json"
SCHEMAS = REPO / "workflow" / "schemas"


@pytest.fixture
def snapshot():
    return geome.load_snapshot(FIXTURE)


def validate(rows, schema_name):
    """Check rows against a snpArcher schema, as the workflow would read the CSV."""
    validator = Draft202012Validator(yaml.safe_load((SCHEMAS / schema_name).read_text()))
    for row in rows:
        record = {key: value for key, value in row.items() if value != ""}
        if "mark_duplicates" in record:
            record["mark_duplicates"] = record["mark_duplicates"] == "true"
        for key in ("lat", "long"):
            if key in record:
                record[key] = float(record[key])
        errors = [error.message for error in validator.iter_errors(record)]
        assert not errors, (row, errors)


# --- Synthetic records ----------------------------------------------------------------


def spec(
    material,
    *,
    shoulder="Ab2",
    expedition="EXP1",
    runs=("SRR1",),
    layout="paired",
    selection="RANDOM",
    lat="10.5",
    lon="-20.25",
    scientific_name="Genus species",
    genus="",
    epithet="",
):
    return dict(locals())


def make_snapshot(*specs):
    content = {entity: [] for entity in geome.ENTITIES}
    for s in specs:
        exp, material = s["expedition"], s["material"]
        tissue_id, event_id = f"{material}.1", f"EV{material}"
        fastq_id = f"{tissue_id}.1"
        content["Event"].append(
            {
                "eventID": event_id,
                "expeditionCode": exp,
                "bcid": f"ark:/21547/{s['shoulder']}e{event_id}",
                "decimalLatitude": s["lat"],
                "decimalLongitude": s["lon"],
            }
        )
        content["Sample"].append(
            {
                "materialSampleID": material,
                "eventID": event_id,
                "expeditionCode": exp,
                "bcid": f"ark:/21547/{s['shoulder']}{material}",
                "scientificName": s["scientific_name"],
                "genus": s["genus"],
                "specificEpithet": s["epithet"],
            }
        )
        content["Tissue"].append(
            {
                "tissueID": tissue_id,
                "materialSampleID": material,
                "expeditionCode": exp,
                "bcid": f"ark:/21547/{s['shoulder']}t{tissue_id}",
            }
        )
        biosample = (
            {"accession": "SAMN1", "experiment": {"runAccessions": list(s["runs"])}}
            if s["runs"]
            else "null"
        )
        content["fastqMetadata"].append(
            {
                "identifier": fastq_id,
                "tissueID": tissue_id,
                "expeditionCode": exp,
                "bcid": f"ark:/21547/{s['shoulder']}f{fastq_id}",
                "libraryLayout": s["layout"],
                "librarySelection": s["selection"],
                "bioSample": biosample,
            }
        )
    return {
        "api_url": "test",
        "project_id": "999",
        "query": "test",
        "retrieved": "2026-01-01T00:00:00Z",
        "authenticated": False,
        "content": content,
    }


# --- Identifiers ------------------------------------------------------------------------


@pytest.mark.parametrize(
    "bcid, expected, reversible",
    [
        ("ark:/21547/Dzw2USNM:FISH:411102", "Dzw2USNM-FISH-411102", True),
        ("ark:/21547/GkF2CI_2095835a", "GkF2CI_2095835a", True),
        ("ark:/21547/FLs2USNM:Biorepository:AB4OY70.1", "FLs2USNM-Biorepository-AB4OY70.1", True),
        # An original "-" would come back as ":".
        ("ark:/21547/Ab2KU-1234", "Ab2KU-1234", False),
        # Characters other than ":" also become "-", so they cannot come back.
        ("ark:/21547/Ab2MCZ 12/3", "Ab2MCZ-12-3", False),
    ],
)
def test_safe_id(bcid, expected, reversible):
    assert safe_id(bcid) == (expected, reversible)
    if reversible:
        assert bcid_from_safe_id(expected) == bcid


def test_safe_id_rejects_non_ark():
    with pytest.raises(GeomeError, match="Not an ARK"):
        safe_id("USNM:FISH:411102")


# --- Real records -----------------------------------------------------------------------


def test_one_taxon(snapshot):
    rows, metadata, manifest = build_sheet(snapshot, taxa=["Foetorepus agassizii"])
    assert len(rows) == 8 and len(metadata) == 8
    assert {row["input_type"] for row in rows} == {"srr"}
    assert {row["mark_duplicates"] for row in rows} == {""}
    for meta in metadata:
        assert meta["taxon"] == "Foetorepus agassizii"
        assert meta["geome_project"] == "446"
        assert bcid_from_safe_id(meta["sample_id"]) == meta["geome_bcid"]
    assert manifest["warnings"] == []
    assert manifest["counts"]["fastq_records_returned"] == 13
    validate(rows, "samples.schema.yaml")
    validate(metadata, "sample_metadata.schema.yaml")


def test_taxon_filter_ignores_case(snapshot):
    rows, _, manifest = build_sheet(snapshot, taxa=["foetorepus AGASSIZII"])
    assert len(rows) == 8
    assert manifest["filters"]["taxa"] == ["foetorepus AGASSIZII"]


def test_whole_fixture(snapshot):
    rows, metadata, manifest = build_sheet(snapshot)
    by_sample = {}
    for row in rows:
        by_sample.setdefault(row["sample_id"], []).append(row)

    # One Sample with two sequenced tissues: two rows, one sample, two libraries.
    two_tissues = by_sample["FDY2USNM-FISH-415621"]
    assert sorted(row["input"] for row in two_tissues) == ["SRR22396670", "SRR22396681"]
    assert len({row["library_id"] for row in two_tissues}) == 2

    # Records with no SRA run are excluded and say why: the Mastigias record,
    # and the copy of USNM:FISH:411102 whose NovaSeq run is not on SRA.
    excluded = {item["fastq_bcid"]: item["reasons"] for item in manifest["excluded"]}
    assert excluded == {
        "ark:/21547/GkL2CI_2095835a.1.1": [geome.REASON_NO_SRA],
        "ark:/21547/Dzy2USNM:Biorepository:AF4CF01.1": [geome.REASON_NO_SRA],
    }

    # The specimen registered twice is included once, from the copy with reads,
    # and reported; with only one copy included there is no warning.
    assert "EEX2USNM-FISH-411102" in by_sample
    assert "Dzw2USNM-FISH-411102" not in by_sample
    repeated = {item["material_sample_id"]: item for item in manifest["repeated_specimens"]}
    assert repeated["USNM:FISH:411102"]["included_as"] == ["EEX2USNM-FISH-411102"]
    assert len(repeated["USNM:FISH:411102"]["sample_bcids"]) == 2
    assert manifest["warnings"] == []

    assert manifest["counts"]["samples"] == len(metadata) == 10
    validate(rows, "samples.schema.yaml")
    validate(metadata, "sample_metadata.schema.yaml")


def test_taxon_summary(snapshot):
    summary = {row[0]: row[1:] for row in geome.taxon_summary(snapshot)}
    assert summary["Foetorepus agassizii"] == (8, 8, 8, 8)
    # The Mastigias record has no SRA run, so it has no usable sample.
    assert summary["Vallicula multiformis"][0] == 0


# --- Synthetic edge cases -----------------------------------------------------------------


def test_single_end_and_missing_runs_are_excluded():
    snap = make_snapshot(spec("A1", layout="single"), spec("A2", runs=()), spec("A3"))
    rows, _, manifest = build_sheet(snap)
    assert [row["sample_id"] for row in rows] == ["Ab2A3"]
    reasons = {item["fastq_identifier"]: item["reasons"] for item in manifest["excluded"]}
    assert reasons == {"A1.1.1": [geome.REASON_LAYOUT], "A2.1.1": [geome.REASON_NO_SRA]}


def test_unrecognized_run_accession_is_excluded():
    rows, _, manifest = build_sheet(make_snapshot(spec("A1", runs=("not-a-run",))))
    assert rows == []
    assert manifest["excluded"][0]["reasons"] == [geome.REASON_BAD_RUN]


def test_reduced_representation_turns_off_duplicate_marking():
    snap = make_snapshot(
        spec("R1", selection="Reduced Representation", runs=("SRR1",)),
        spec("W1", selection="RANDOM", runs=("SRR2",)),
    )
    rows, _, _ = build_sheet(snap)
    assert {row["sample_id"]: row["mark_duplicates"] for row in rows} == {
        "Ab2R1": "false",
        "Ab2W1": "",
    }


def test_collision_stops():
    snap = make_snapshot(spec("X:1", runs=("SRR1",)), spec("X-1", runs=("SRR2",)))
    with pytest.raises(GeomeError, match="all become sample_id Ab2X-1"):
        build_sheet(snap)


def test_irreversible_id_warns_but_continues():
    rows, metadata, manifest = build_sheet(make_snapshot(spec("KU-1234")))
    assert rows[0]["sample_id"] == "Ab2KU-1234"
    assert metadata[0]["geome_bcid"] == "ark:/21547/Ab2KU-1234"
    assert len(manifest["warnings"]) == 1
    assert "cannot be converted back" in manifest["warnings"][0]


def test_run_listed_twice_stops():
    snap = make_snapshot(spec("A1", runs=("SRR1",)), spec("A2", runs=("SRR1",)))
    with pytest.raises(GeomeError, match="SRA run SRR1 is listed by 2 FASTQ records"):
        build_sheet(snap)


def test_too_long_id_stops():
    with pytest.raises(GeomeError, match="longer than 80"):
        build_sheet(make_snapshot(spec("L" * 90)))


def test_specimen_included_twice_warns():
    snap = make_snapshot(
        spec("M1", shoulder="Ab2", expedition="EXP1", runs=("SRR1",)),
        spec("M1", shoulder="Ac2", expedition="EXP2", runs=("SRR2",)),
    )
    rows, _, manifest = build_sheet(snap)
    assert sorted(row["sample_id"] for row in rows) == ["Ab2M1", "Ac2M1"]
    assert manifest["warnings"] == [
        "materialSampleID M1 is included as 2 separate samples: Ab2M1, Ac2M1"
    ]


def test_missing_parent_is_excluded():
    snap = make_snapshot(spec("A1"))
    snap["content"]["Tissue"] = []
    rows, _, manifest = build_sheet(snap)
    assert rows == []
    assert geome.REASON_NO_PARENT in manifest["excluded"][0]["reasons"]


def test_taxon_falls_back_to_genus_and_epithet():
    snap = make_snapshot(
        spec("A1", scientific_name="", genus="Coryphaenoides", epithet="rupestris")
    )
    rows, metadata, _ = build_sheet(snap, taxa=["Coryphaenoides rupestris"])
    assert len(rows) == 1 and metadata[0]["taxon"] == "Coryphaenoides rupestris"


def test_bad_coordinates_are_left_blank():
    snap = make_snapshot(spec("A1", lat="95", lon="east"), spec("A2", runs=("SRR2",)))
    _, metadata, manifest = build_sheet(snap)
    coords = {meta["sample_id"]: (meta["lat"], meta["long"]) for meta in metadata}
    assert coords == {"Ab2A1": ("", ""), "Ab2A2": (10.5, -20.25)}
    assert manifest["counts"]["samples_without_coordinates"] == 1


def test_expedition_filter():
    snap = make_snapshot(
        spec("A1", expedition="EXP1", runs=("SRR1",)),
        spec("A2", shoulder="Ac2", expedition="EXP2", runs=("SRR2",)),
    )
    rows, _, _ = build_sheet(snap, expeditions=["EXP2"])
    assert [row["sample_id"] for row in rows] == ["Ac2A2"]


# --- Fetching ---------------------------------------------------------------------------


def test_fetch_project_pages_and_keeps_shared_parents_once(monkeypatch):
    full = make_snapshot(
        spec("A1", runs=("SRR1",)), spec("A2", runs=("SRR2",)), spec("A3", runs=("SRR3",))
    )["content"]
    urls = []

    def fake_get_json(url, timeout):
        urls.append(url)
        page = int(url.rsplit("page=", 1)[1])
        fastq = full["fastqMetadata"][page * 2 : (page + 1) * 2]
        # Every page repeats all parents, as GEOME does for parents shared across pages.
        return {
            "page": page,
            "limit": 2,
            "content": {
                "fastqMetadata": fastq,
                "Tissue": full["Tissue"],
                "Sample": full["Sample"],
                "Event": full["Event"],
            },
        }

    monkeypatch.setattr(geome, "_get_json", fake_get_json)
    snap = geome.fetch_project(999, page_size=2)
    assert len(urls) == 2
    assert {entity: len(records) for entity, records in snap["content"].items()} == {
        "fastqMetadata": 3,
        "Tissue": 3,
        "Sample": 3,
        "Event": 3,
    }
    assert snap["project_id"] == "999" and snap["authenticated"] is False


# --- Writing and the command line ------------------------------------------------------------


def test_command_line_writes_outputs(tmp_path, capsys):
    outdir = tmp_path / "out"
    args = [
        "--from-snapshot",
        str(FIXTURE),
        "--taxon",
        "Foetorepus agassizii",
        "--outdir",
        str(outdir),
    ]
    assert geome.main(args) == 0
    assert "Samples: 8 (8 SRA runs)" in capsys.readouterr().out

    with open(outdir / "samples.csv") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 8
    with open(outdir / "sample_metadata.csv") as handle:
        assert len(list(csv.DictReader(handle))) == 8
    manifest = json.loads((outdir / "geome_manifest.json").read_text())
    assert manifest["source"]["snapshot"] == "geome_records.json.gz"
    with gzip.open(outdir / "geome_records.json.gz", "rt") as handle:
        assert json.load(handle)["project_id"] == "446"

    # Existing outputs are kept unless --force is given.
    assert geome.main(args) == 1
    assert "already exist" in capsys.readouterr().err
    assert geome.main(args + ["--force"]) == 0


def test_command_line_rebuilds_from_its_own_snapshot(tmp_path):
    first, second = tmp_path / "first", tmp_path / "second"
    assert geome.main(["--from-snapshot", str(FIXTURE), "--outdir", str(first)]) == 0
    assert (
        geome.main(
            ["--from-snapshot", str(first / "geome_records.json.gz"), "--outdir", str(second)]
        )
        == 0
    )
    assert (first / "samples.csv").read_text() == (second / "samples.csv").read_text()


def test_command_line_with_nothing_usable_writes_nothing(tmp_path, capsys):
    outdir = tmp_path / "out"
    assert (
        geome.main(
            ["--from-snapshot", str(FIXTURE), "--taxon", "No such fish", "--outdir", str(outdir)]
        )
        == 1
    )
    assert "No usable records" in capsys.readouterr().err
    assert not outdir.exists()


def test_command_line_lists_taxa(capsys):
    assert geome.main(["--from-snapshot", str(FIXTURE), "--list-taxa"]) == 0
    lines = capsys.readouterr().out.splitlines()
    assert lines[0] == "taxon\tusable_samples\tsamples\tusable_runs\tfastq_records"
    assert lines[1] == "Foetorepus agassizii\t8\t8\t8\t8"
