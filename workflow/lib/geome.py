"""Build a snpArcher sample sheet from a GEOME project.

GEOME (https://geome-db.org) records specimens as Event -> Sample -> Tissue ->
fastqMetadata. This module queries a project's FASTQ records together with
their parents and writes, into one output directory:

  samples.csv            the snpArcher sample sheet: one row per SRA run
  sample_metadata.csv    one row per sample: lat/long and the GEOME identifiers
  geome_manifest.json    what was queried, what was included or excluded, and why
  geome_records.json.gz  the raw API response, to rebuild the sheet later

Each snpArcher sample is one GEOME Sample record. Its sample_id is a file-safe
form of the Sample BCID: the "ark:/<NAAN>/" prefix is dropped and every
character outside [A-Za-z0-9._-] becomes "-". For example
ark:/21547/Dzw2USNM:FISH:411102 becomes Dzw2USNM-FISH-411102. The same string
names the sample's files and its VCF column, and the full BCID is kept in
sample_metadata.csv and the manifest. See dev/geome/findings.md.

Usage:
  python workflow/lib/geome.py --project 446 --list-taxa
  python workflow/lib/geome.py --project 446 --taxon "Foetorepus agassizii" --outdir DIR
  python workflow/lib/geome.py --from-snapshot DIR/geome_records.json.gz --outdir DIR2
"""

import argparse
import csv
import gzip
import json
import re
import sys
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from datetime import UTC, datetime
from pathlib import Path

API_URL = "https://api.geome-db.org"
PAGE_SIZE = 1000
USER_AGENT = "snpArcher-geome (https://github.com/harvardinformatics/snparcher)"
ENTITIES = ("fastqMetadata", "Tissue", "Sample", "Event")

# snpArcher's sample_id and library_id rules (workflow/schemas/samples.schema.yaml).
UNSAFE_CHARS = re.compile(r"[^A-Za-z0-9._-]")
MAX_ID_LENGTH = 80
ARK = re.compile(r"^ark:/(\d+)/(.+)$")
RUN_ACCESSION = re.compile(r"^[SED]RR\d+$")

OUTPUT_FILES = {
    "samples": "samples.csv",
    "metadata": "sample_metadata.csv",
    "manifest": "geome_manifest.json",
    "snapshot": "geome_records.json.gz",
}

REASON_NO_PARENT = "no linked Tissue and Sample record in the same expedition"
REASON_LAYOUT = "not paired-end; snpArcher supports paired-end reads only"
REASON_NO_SRA = "no SRA run; local FASTQ files are not supported yet"
REASON_BAD_RUN = "run accession not recognized"


class GeomeError(Exception):
    """A problem that must stop the sample sheet from being written."""


# --- Identifiers ----------------------------------------------------------------


def safe_id(bcid):
    """Return (file-safe id, reversible) for a BCID such as ark:/21547/Dzw2USNM:FISH:411102.

    reversible is True when bcid_from_safe_id() gives back exactly this BCID,
    which holds when every replaced character was ":" and the original had no "-".
    """
    match = ARK.match(bcid or "")
    if not match:
        raise GeomeError(f"Not an ARK identifier: {bcid!r}")
    blade = match.group(2)
    replaced = set(UNSAFE_CHARS.findall(blade))
    reversible = "-" not in blade and replaced <= {":"}
    return UNSAFE_CHARS.sub("-", blade), reversible


def bcid_from_safe_id(sample_id, naan="21547"):
    """Invert safe_id() for an id it reported as reversible."""
    return f"ark:/{naan}/{sample_id.replace('-', ':')}"


def taxon_name(sample):
    """scientificName, or genus + specificEpithet when it is empty, or genus alone."""
    name = (sample.get("scientificName") or "").strip()
    if name:
        return name
    genus = (sample.get("genus") or "").strip()
    epithet = (sample.get("specificEpithet") or "").strip()
    return f"{genus} {epithet}" if genus and epithet else genus


def run_accessions(fastq):
    """The SRA run accessions of a fastqMetadata record ([] when not submitted)."""
    biosample = fastq.get("bioSample")
    if not isinstance(biosample, dict):
        return []
    return list((biosample.get("experiment") or {}).get("runAccessions") or [])


def biosample_accession(fastq):
    biosample = fastq.get("bioSample")
    return biosample.get("accession") if isinstance(biosample, dict) else None


def is_reduced_representation(fastq):
    return (fastq.get("librarySelection") or "").strip().lower() == "reduced representation"


def _coordinate(value, low, high):
    """A decimal coordinate within [low, high], or None."""
    try:
        number = float(str(value).strip())
    except (TypeError, ValueError):
        return None
    return number if low <= number <= high else None


# --- Fetching and snapshots -------------------------------------------------------


def _utc_now():
    return datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


def _get_json(url, timeout):
    request = urllib.request.Request(
        url,
        headers={
            "Accept": "application/json",
            "Accept-Encoding": "gzip",
            "User-Agent": USER_AGENT,
        },
    )
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            body = response.read()
    except urllib.error.HTTPError as error:
        detail = error.read()[:300].decode("utf-8", "replace")
        raise GeomeError(f"GEOME API returned HTTP {error.code} for {url}: {detail}") from error
    except urllib.error.URLError as error:
        raise GeomeError(f"Could not reach the GEOME API at {url}: {error.reason}") from error
    if body[:2] == b"\x1f\x8b":
        body = gzip.decompress(body)
    return json.loads(body)


def project_query(project_id):
    return f"_projects_:{project_id} _select_:[Event,Sample,Tissue]"


def fetch_project(project_id, api_url=API_URL, page_size=PAGE_SIZE, timeout=120):
    """Fetch a project's fastqMetadata records with their Tissue, Sample and Event parents.

    Returns a snapshot: the records plus where and when they came from. Each
    page holds its FASTQ records and their parents; parents shared between
    pages are kept once.
    """
    query = project_query(project_id)
    content = {entity: [] for entity in ENTITIES}
    seen = {entity: set() for entity in ENTITIES}
    page = 0
    while True:
        params = urllib.parse.urlencode({"q": query, "limit": page_size, "page": page})
        data = _get_json(f"{api_url}/records/fastqMetadata/json?{params}", timeout)
        page_content = data.get("content") or {}
        for entity in ENTITIES:
            for record in page_content.get(entity, []):
                if record["bcid"] not in seen[entity]:
                    seen[entity].add(record["bcid"])
                    content[entity].append(record)
        if len(page_content.get("fastqMetadata", [])) < page_size:
            break
        page += 1
    return {
        "api_url": api_url,
        "project_id": str(project_id),
        "query": query,
        "retrieved": _utc_now(),
        "authenticated": False,
        "content": content,
    }


def save_snapshot(snapshot, path):
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        json.dump(snapshot, handle)


def load_snapshot(path):
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8") as handle:
        snapshot = json.load(handle)
    for entity in ENTITIES:
        snapshot["content"].setdefault(entity, [])
    return snapshot


# --- Linking records ------------------------------------------------------------


def link_records(content):
    """Yield (fastq, tissue, sample, event) with parents found in the fastq record's expedition."""
    tissues = {(t["tissueID"], t["expeditionCode"]): t for t in content["Tissue"]}
    samples = {(s["materialSampleID"], s["expeditionCode"]): s for s in content["Sample"]}
    events = {(e["eventID"], e["expeditionCode"]): e for e in content["Event"]}
    for fastq in content["fastqMetadata"]:
        expedition = fastq.get("expeditionCode")
        tissue = tissues.get((fastq.get("tissueID"), expedition))
        sample = samples.get((tissue["materialSampleID"], expedition)) if tissue else None
        event = events.get((sample.get("eventID"), expedition)) if sample else None
        yield fastq, tissue, sample, event


def _in_scope(fastq, sample, taxa, expeditions):
    if expeditions and fastq.get("expeditionCode") not in expeditions:
        return False
    if taxa:
        return sample is not None and taxon_name(sample).lower() in taxa
    return True


# --- Taxon summary --------------------------------------------------------------


def taxon_summary(snapshot):
    """Rows of (taxon, usable samples, samples, usable runs, FASTQ records), most usable first.

    "Usable" means paired-end with an SRA run, the records build_sheet() includes.
    """
    samples = defaultdict(set)
    usable_samples = defaultdict(set)
    usable_runs = Counter()
    records = Counter()
    for fastq, _tissue, sample, _event in link_records(snapshot["content"]):
        taxon = taxon_name(sample) if sample else "(no linked Sample)"
        taxon = taxon or "(no taxon)"
        records[taxon] += 1
        if sample is None:
            continue
        samples[taxon].add(sample["bcid"])
        runs = [run for run in run_accessions(fastq) if RUN_ACCESSION.match(run)]
        if (fastq.get("libraryLayout") or "").lower() == "paired" and runs:
            usable_samples[taxon].add(sample["bcid"])
            usable_runs[taxon] += len(runs)
    rows = [
        (taxon, len(usable_samples[taxon]), len(samples[taxon]), usable_runs[taxon], records[taxon])
        for taxon in records
    ]
    return sorted(rows, key=lambda row: (-row[1], -row[2], row[0]))


# --- Building the sheet ---------------------------------------------------------


def build_sheet(snapshot, taxa=(), expeditions=()):
    """Turn a snapshot into sample sheet rows, metadata rows and a manifest.

    Records the sheet cannot use (single-end, not on SRA, unlinked) are
    excluded and listed with their reasons. Raises GeomeError when two GEOME
    records would share a snpArcher identifier or an identifier is too long.
    """
    taxa_given = sorted({t.strip() for t in taxa if t.strip()})
    taxa_filter = {t.lower() for t in taxa_given}
    expedition_filter = {e.strip() for e in expeditions if e.strip()}
    content = snapshot["content"]

    in_scope = 0
    excluded = []
    included = []  # (fastq, tissue, sample, event, runs)
    for fastq, tissue, sample, event in link_records(content):
        if not _in_scope(fastq, sample, taxa_filter, expedition_filter):
            continue
        in_scope += 1
        reasons = []
        if sample is None:
            reasons.append(REASON_NO_PARENT)
        if (fastq.get("libraryLayout") or "").strip().lower() != "paired":
            reasons.append(REASON_LAYOUT)
        runs = run_accessions(fastq)
        if not runs:
            reasons.append(REASON_NO_SRA)
        elif not all(RUN_ACCESSION.match(run) for run in runs):
            reasons.append(REASON_BAD_RUN)
        if reasons:
            excluded.append(
                {
                    "fastq_bcid": fastq.get("bcid"),
                    "fastq_identifier": fastq.get("identifier"),
                    "expedition": fastq.get("expeditionCode"),
                    "library_layout": fastq.get("libraryLayout"),
                    "run_accessions": runs,
                    "reasons": reasons,
                }
            )
            continue
        included.append((fastq, tissue, sample, event, runs))

    warnings = []
    samples = {}  # sample bcid -> manifest entry
    sample_ids = defaultdict(set)  # safe id -> sample bcids
    run_owners = defaultdict(list)  # run -> fastq bcids
    rows = []
    for fastq, tissue, sample, event, runs in included:
        sample_bcid = sample["bcid"]
        if sample_bcid not in samples:
            sample_id, reversible = safe_id(sample_bcid)
            sample_ids[sample_id].add(sample_bcid)
            lat = _coordinate((event or {}).get("decimalLatitude"), -90, 90)
            lon = _coordinate((event or {}).get("decimalLongitude"), -180, 180)
            samples[sample_bcid] = {
                "sample_id": sample_id,
                "bcid": sample_bcid,
                "bcid_reversible": reversible,
                "material_sample_id": sample.get("materialSampleID"),
                "expedition": sample.get("expeditionCode"),
                "taxon": taxon_name(sample),
                "event_bcid": (event or {}).get("bcid"),
                "lat": lat,
                "long": lon,
                "libraries": [],
            }
            if not reversible:
                warnings.append(
                    f"{sample_id}: cannot be converted back to {sample_bcid} exactly; "
                    "the full BCID is in sample_metadata.csv"
                )
        entry = samples[sample_bcid]
        library_id, _ = safe_id(fastq["bcid"])
        entry["libraries"].append(
            {
                "library_id": library_id,
                "fastq_bcid": fastq["bcid"],
                "fastq_identifier": fastq.get("identifier"),
                "tissue_bcid": tissue.get("bcid"),
                "tissue_id": tissue.get("tissueID"),
                "biosample": biosample_accession(fastq),
                "run_accessions": runs,
                "library_layout": fastq.get("libraryLayout"),
                "library_selection": fastq.get("librarySelection"),
                "library_strategy": fastq.get("libraryStrategy"),
                "instrument_model": fastq.get("instrumentModel"),
            }
        )
        for run in runs:
            run_owners[run].append(fastq["bcid"])
            rows.append(
                {
                    "sample_id": entry["sample_id"],
                    "input_type": "srr",
                    "input": run,
                    "library_id": library_id,
                    # Blank takes the config default (reads.mark_duplicates).
                    "mark_duplicates": "false" if is_reduced_representation(fastq) else "",
                }
            )

    _check_identifiers(sample_ids, samples, run_owners)

    repeated = _repeated_specimens(content, samples)
    for item in repeated:
        if len(item["included_as"]) > 1:
            warnings.append(
                f"materialSampleID {item['material_sample_id']} is included as "
                f"{len(item['included_as'])} separate samples: {', '.join(item['included_as'])}"
            )

    metadata = [
        {
            "sample_id": entry["sample_id"],
            "lat": "" if entry["lat"] is None else entry["lat"],
            "long": "" if entry["long"] is None else entry["long"],
            "geome_bcid": entry["bcid"],
            "geome_project": snapshot.get("project_id", ""),
            "geome_expedition": entry["expedition"],
            "geome_material_sample_id": entry["material_sample_id"],
            "taxon": entry["taxon"],
        }
        for entry in samples.values()
    ]

    reason_counts = Counter(reason for item in excluded for reason in item["reasons"])
    manifest = {
        "created": _utc_now(),
        "generator": "workflow/lib/geome.py",
        "source": {
            "api_url": snapshot.get("api_url"),
            "project_id": snapshot.get("project_id"),
            "query": snapshot.get("query"),
            "retrieved": snapshot.get("retrieved"),
            "authenticated": snapshot.get("authenticated", False),
        },
        "filters": {"taxa": taxa_given, "expeditions": sorted(expedition_filter)},
        "sample_id_rule": (
            "Sample BCID without its 'ark:/<NAAN>/' prefix, with every character "
            "outside [A-Za-z0-9._-] replaced by '-'"
        ),
        "counts": {
            "fastq_records_returned": len(content["fastqMetadata"]),
            "fastq_records_in_scope": in_scope,
            "fastq_records_included": len(included),
            "fastq_records_excluded": len(excluded),
            "excluded_by_reason": dict(reason_counts),
            "samples": len(samples),
            "runs": len(rows),
            "samples_without_coordinates": sum(
                1 for entry in samples.values() if entry["lat"] is None or entry["long"] is None
            ),
        },
        "warnings": warnings,
        "samples": list(samples.values()),
        "repeated_specimens": repeated,
        "excluded": excluded,
    }
    return rows, metadata, manifest


def _check_identifiers(sample_ids, samples, run_owners):
    problems = []
    for sample_id, bcids in sample_ids.items():
        if len(bcids) > 1:
            problems.append(
                f"Sample BCIDs {', '.join(sorted(bcids))} all become sample_id {sample_id}"
            )
        if len(sample_id) > MAX_ID_LENGTH:
            problems.append(f"sample_id {sample_id} is longer than {MAX_ID_LENGTH} characters")
    for entry in samples.values():
        library_ids = Counter(lib["library_id"] for lib in entry["libraries"])
        for library_id, count in library_ids.items():
            if count > 1:
                problems.append(
                    f"{count} FASTQ records of sample {entry['sample_id']} become library_id {library_id}"
                )
            if len(library_id) > MAX_ID_LENGTH:
                problems.append(
                    f"library_id {library_id} is longer than {MAX_ID_LENGTH} characters"
                )
    for run, owners in run_owners.items():
        if len(owners) > 1:
            problems.append(
                f"SRA run {run} is listed by {len(owners)} FASTQ records: {', '.join(owners)}"
            )
    if problems:
        raise GeomeError("Cannot write a sample sheet:\n  " + "\n  ".join(problems))


def _repeated_specimens(content, samples):
    """materialSampleIDs of included samples that also appear under other Sample BCIDs."""
    by_material = defaultdict(list)
    for sample in content["Sample"]:
        by_material[sample["materialSampleID"]].append(sample)
    included_bcids = set(samples)
    repeated = []
    seen = set()
    for entry in samples.values():
        material = entry["material_sample_id"]
        records = by_material.get(material, [])
        if len(records) < 2 or material in seen:
            continue
        seen.add(material)
        repeated.append(
            {
                "material_sample_id": material,
                "sample_bcids": [
                    {"bcid": s["bcid"], "expedition": s["expeditionCode"]} for s in records
                ],
                "included_as": sorted(
                    samples[s["bcid"]]["sample_id"] for s in records if s["bcid"] in included_bcids
                ),
            }
        )
    return repeated


# --- Writing ----------------------------------------------------------------------


SAMPLE_COLUMNS = ["sample_id", "input_type", "input", "library_id", "mark_duplicates"]
METADATA_COLUMNS = [
    "sample_id",
    "lat",
    "long",
    "geome_bcid",
    "geome_project",
    "geome_expedition",
    "geome_material_sample_id",
    "taxon",
]


def _write_csv(path, columns, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_outputs(outdir, snapshot, rows, metadata, manifest, force=False):
    outdir = Path(outdir)
    paths = {key: outdir / name for key, name in OUTPUT_FILES.items()}
    existing = [str(p) for p in paths.values() if p.exists()]
    if existing and not force:
        raise GeomeError(
            "Output files already exist (use --force to replace them): " + ", ".join(existing)
        )
    outdir.mkdir(parents=True, exist_ok=True)
    _write_csv(paths["samples"], SAMPLE_COLUMNS, rows)
    _write_csv(paths["metadata"], METADATA_COLUMNS, metadata)
    manifest["source"]["snapshot"] = paths["snapshot"].name
    with open(paths["manifest"], "w") as handle:
        json.dump(manifest, handle, indent=2)
        handle.write("\n")
    save_snapshot(snapshot, paths["snapshot"])
    return paths


def format_summary(manifest, paths=None):
    source = manifest["source"]
    counts = manifest["counts"]
    login = "logged in" if source.get("authenticated") else "not logged in"
    lines = [f"GEOME project {source['project_id']}, retrieved {source['retrieved']} ({login})"]
    filters = manifest["filters"]
    if filters["taxa"] or filters["expeditions"]:
        parts = []
        if filters["taxa"]:
            parts.append("taxon " + ", ".join(filters["taxa"]))
        if filters["expeditions"]:
            parts.append("expedition " + ", ".join(filters["expeditions"]))
        lines.append("Filters: " + "; ".join(parts))
    lines.append(
        f"FASTQ records: {counts['fastq_records_returned']} returned, "
        f"{counts['fastq_records_in_scope']} matched the filters, "
        f"{counts['fastq_records_included']} included"
    )
    lines.append(f"Samples: {counts['samples']} ({counts['runs']} SRA runs)")
    if counts["samples_without_coordinates"]:
        lines.append(f"Samples without coordinates: {counts['samples_without_coordinates']}")
    if counts["excluded_by_reason"]:
        lines.append("Excluded records:")
        for reason, number in sorted(counts["excluded_by_reason"].items(), key=lambda kv: -kv[1]):
            lines.append(f"  {number:6d}  {reason}")
    if manifest["repeated_specimens"]:
        lines.append(
            f"Specimens with more than one Sample BCID: {len(manifest['repeated_specimens'])} "
            "(see repeated_specimens in the manifest)"
        )
    if manifest["warnings"]:
        lines.append(f"Warnings ({len(manifest['warnings'])}):")
        lines.extend(f"  {warning}" for warning in manifest["warnings"])
    if paths:
        lines.append("Wrote:")
        lines.extend(f"  {path}" for path in paths.values())
    return "\n".join(lines)


# --- Command line -----------------------------------------------------------------


def parse_args(argv):
    parser = argparse.ArgumentParser(
        description="Build a snpArcher sample sheet from a GEOME project.",
    )
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--project", help="GEOME project ID, e.g. 446 for ark:/21547/R2446")
    source.add_argument(
        "--from-snapshot",
        metavar="FILE",
        help="Use a saved geome_records.json.gz instead of querying GEOME",
    )
    parser.add_argument(
        "--taxon",
        action="append",
        default=[],
        help="Keep only this taxon (scientificName, or genus and species); repeatable",
    )
    parser.add_argument(
        "--expedition",
        action="append",
        default=[],
        help="Keep only this expedition code; repeatable",
    )
    parser.add_argument("--outdir", help="Directory for the sample sheet and its companions")
    parser.add_argument(
        "--list-taxa",
        action="store_true",
        help="Print the project's taxa with usable sample counts, then exit",
    )
    parser.add_argument("--force", action="store_true", help="Replace existing output files")
    parser.add_argument("--api-url", default=API_URL, help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    if not args.list_taxa and not args.outdir:
        parser.error("--outdir is required unless --list-taxa is given")
    return args


def main(argv=None):
    args = parse_args(argv)
    try:
        if args.from_snapshot:
            snapshot = load_snapshot(args.from_snapshot)
        else:
            snapshot = fetch_project(args.project, api_url=args.api_url)

        if args.list_taxa:
            writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
            writer.writerow(["taxon", "usable_samples", "samples", "usable_runs", "fastq_records"])
            writer.writerows(taxon_summary(snapshot))
            return 0

        rows, metadata, manifest = build_sheet(snapshot, args.taxon, args.expedition)
        if not rows:
            raise GeomeError(
                "No usable records matched; nothing written.\n" + format_summary(manifest)
            )
        paths = write_outputs(args.outdir, snapshot, rows, metadata, manifest, force=args.force)
        print(format_summary(manifest, paths))
        return 0
    except GeomeError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
