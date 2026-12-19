"""Build related-tracks.tsv from released ENCODE File searches.

Search GRCh38 with each physical model's biosample ontology ID and hg19
for GM12878. Use the same File fields as encode_signals plus target.label.
Keep model inputs separate from supplemental tracks for the same term.
"""
import argparse
import json
from pathlib import Path
from encode_catalog import row, stream_url

DATA = Path(__file__).resolve().parents[1] / "data"


def related(models, exports):
    profiles = {("hg19", "EFO:0002784"): ["GM12878-hg19"]}
    for model in models["annotations"]:
        key = model["assembly"], model["biosample"]["term_id"]
        profiles.setdefault(key, []).append(model["cndb"]["accession"])
    existing = set()
    for name in ("encode-tracks.tsv", "encode-signals.tsv"):
        for line in (DATA / name).read_text().splitlines():
            fields = line.split("\t")
            if fields[0] != "M":
                existing.add((fields[1], fields[4]))
    for path in exports:
        for f in json.loads(path.read_text())["@graph"]:
            if not f["dataset"].startswith("/experiments/"):
                continue
            key = f["assembly"], f["biosample_ontology"]["term_id"]
            assay, output = f["assay_term_name"], f["output_type"]
            size = f["file_size"]
            if assay == "ChIP-seq" and f["file_format_type"] == "narrowPeak":
                label = f.get("target", {}).get("label")
                if not label or size > 8388608 or not f["cloud_metadata"]["url"].endswith(".bed.gz"):
                    continue
                code, ext = "P", "bed.gz"
            elif assay == "RNA-seq" and output in ("plus strand signal of unique reads",
                                                  "minus strand signal of unique reads"):
                label = "RNA-seq " + ("+" if output.startswith("plus") else "-")
                reps = ",".join(map(str, f.get("biological_replicates", [])))
                if reps:
                    label += " rep " + reps
                code, ext = "R", "bigWig"
            else:
                continue
            file_id = f["accession"]
            for model_id in profiles.get(key, []):
                if (model_id, file_id) in existing:
                    continue
                url = stream_url(dict(accession=file_id, stream_url=f["cloud_metadata"]["url"]), ext)
                existing.add((model_id, file_id))
                yield row(code, model_id, label, f["dataset"].split("/")[2], file_id, str(size), url, "related")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("models", type=Path)
    parser.add_argument("exports", type=Path, nargs="+")
    args = parser.parse_args()
    print("".join(sorted(related(json.loads(args.models.read_text()), args.exports))), end="")
