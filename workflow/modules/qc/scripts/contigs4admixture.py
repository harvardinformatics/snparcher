import csv


def load_admixture_map(map_file):
    conversion_dict = {}
    with open(map_file, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"plink_contig", "admixture_id"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise ValueError("contig_map.tsv must contain plink_contig and admixture_id columns")
        for row in reader:
            conversion_dict[row["plink_contig"]] = str(row["admixture_id"])
    return conversion_dict


def generate_mapping(map_file, bim_file, output_file):
    conversion_dict = load_admixture_map(map_file)

    # read bim file and replace the scaffold names with numbering 1:n (n = number of scaffolds)
    updated_lines = []
    with open(bim_file) as f:
        for line in f:
            elements = line.strip().split("\t")
            scaffold = elements[0]
            if scaffold in conversion_dict:
                elements[0] = conversion_dict[scaffold]
            updated_lines.append("\t".join(elements))

    with open(output_file, "w") as f:
        for line in updated_lines:
            f.write(line + "\n")


# Snakemake defines `snakemake` when it runs this file from a script: directive.
smk = snakemake  # noqa: F821
generate_mapping(smk.input.contig_map, smk.input.bim, smk.output.bim)
