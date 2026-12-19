"""Join released ENCODE File search JSON exports to NDB's physical models.

Use the GRCh38 File search with status=released and include cloud_metadata,
biosample_ontology, dataset, output_type, assembly, accession, file_size,
biological_replicates, file_format_type and assay_term_name. RNA-seq files
must belong to an input experiment. ATAC-seq matches only the biosample term.
"""
import argparse
import json
from pathlib import Path

from encode_catalog import row, stream_url


def signals(models, files):
    for model in models["annotations"]:
        inputs = {x["accession"] for x in model["experimental_inputs"]
                  if x["assay_term_name"] == "RNA-seq"}
        choices = {}
        for f in files:
            if f["assembly"] != model["assembly"] or not f["dataset"].startswith("/experiments/"):
                continue
            exp = f["dataset"].split("/")[2]
            kind = f["assay_term_name"]
            output = f["output_type"]
            size = f["file_size"]
            if kind == "RNA-seq" and exp in inputs and output in (
                    "plus strand signal of unique reads", "minus strand signal of unique reads"):
                strand = "+" if output.startswith("plus") else "-"
                tag, suffix = "R", "bigWig"
                label = f"RNA-seq {strand}"
            elif (kind == "ATAC-seq" and f["biosample_ontology"]["term_id"] == model["biosample"]["term_id"]
                  and f["file_format_type"] == "narrowPeak" and size <= 8388608
                  and output in ("IDR thresholded peaks", "replicated peaks", "optimal IDR thresholded peaks")):
                tag, suffix = "A", "bed.gz"
                label = "ATAC-seq IDR" if "IDR" in output else "ATAC-seq replicated"
            else:
                continue
            url = stream_url(dict(accession=f["accession"], stream_url=f["cloud_metadata"]["url"]), suffix)
            rep = ",".join(map(str, f.get("biological_replicates", [])))
            if rep:
                label += " rep " + rep
            choices[f["accession"]] = row(tag, model["cndb"]["accession"], label, exp,
                                          f["accession"], str(size), url)
        yield from sorted(choices.values())


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("models", type=Path)
    cli.add_argument("exports", type=Path, nargs="+")
    args = cli.parse_args()
    records = [f for p in args.exports for f in json.loads(p.read_text())["@graph"]]
    print("".join(signals(json.loads(args.models.read_text()), records)), end="")
