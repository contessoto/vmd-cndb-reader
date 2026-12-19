"""Rebuild data/encode-tracks.tsv from the NDB physical-model annotation JSON.

Usage: python3 scripts/encode_catalog.py /path/to/encode-physical-models.json

Only ChIP-seq peak files listed as inputs to the corresponding ENCODE model
are included. An experiment may contribute to more than one model.
"""
import argparse
import json
from pathlib import Path
import re


DEFAULT_OUTPUT = Path(__file__).resolve().parents[1] / "data" / "encode-tracks.tsv"
S3 = re.compile(
    r"https://encode-public\.s3\.amazonaws\.com/[0-9]{4}/[0-9]{2}/[0-9]{2}/"
    r"[a-f0-9]{8}-(?:[a-f0-9]{4}-){3}[a-f0-9]{12}/(ENCFF[0-9]{3}[A-Z]{3})\.(cndb|bed\.gz|bigWig)"
)


def stream_url(record, extension):
    url = record["stream_url"]
    match = S3.fullmatch(url)
    if not match or match.groups() != (record["accession"], extension):
        raise ValueError(f"Invalid ENCODE S3 stream for {record['accession']}")
    return url


def experiment(record):
    value = record["accession"]
    if not re.fullmatch(r"ENCSR[0-9]{3}[A-Z]{3}", value):
        raise ValueError(f"Invalid ENCODE accession {value!r}")
    return value


def row(*fields):
    if any(not field.strip() or not field.isprintable() for field in fields):
        raise ValueError("Catalog fields must be nonempty single-line strings")
    return "\t".join(fields) + "\n"


def catalog(document):
    annotations = document["annotations"]
    if document["schema_version"] != 2 or document["record_count"] != len(annotations):
        raise ValueError("Unsupported or incomplete physical-model catalog")
    models = {}
    for annotation in annotations:
        model = annotation["cndb"]
        file_id, assembly = model["accession"], model["assembly"]
        if file_id in models or annotation["assembly"] != assembly:
            raise ValueError(f"Duplicate model or inconsistent assembly for {file_id}")
        biosample = annotation["biosample"]["term_name"]
        header = row("M", file_id, experiment(annotation), stream_url(model, "cndb"),
                     assembly, biosample)
        tracks = {}
        for data in sorted(annotation["experimental_inputs"], key=lambda r: r["accession"]):
            peak = data.get("peak_file")
            if data["assay_term_name"] != "ChIP-seq" or not peak or peak["assembly"] != assembly:
                continue
            size = peak["file_size"]
            if peak["file_format"] != "bed" or type(size) is not int or size <= 0:
                raise ValueError(f"Invalid BED metadata for {peak['accession']}")
            item = row("P", file_id, data["target"], experiment(data), peak["accession"],
                       str(size), stream_url(peak, "bed.gz"))
            tracks.setdefault(peak["accession"], item)
        models[file_id] = (biosample.casefold(), header, sorted(tracks.values(), key=str.casefold))

    for _, header, tracks in sorted(models.values()):
        yield header
        yield from tracks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("-o", "--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    rows = list(catalog(json.loads(args.source.read_text(encoding="utf-8"))))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_bytes("".join(rows).encode("utf-8"))
    count = sum(line.startswith("M\t") for line in rows)
    print(f"{count} CNDB models, {len(rows) - count} ChIP-seq peak associations")


if __name__ == "__main__":
    main()
