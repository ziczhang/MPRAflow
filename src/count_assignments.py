# Step 1: Resolve barcodes with a single compatible CRE.
def barcode_labels(assoc):
    labels = {}
    for name, barcodes in assoc.items():
        for barcode in barcodes:
            if barcode in labels and labels[barcode] != name:
                labels[barcode] = None
            else:
                labels[barcode] = name
    return {barcode: name for barcode, name in labels.items() if name is not None and name != "no_BC"}


# Step 2: Verify that uniquely assigned barcodes refer to unambiguous design identifiers.
def validate_design_ids(design_ids, labels):
    unique_ids = set(design_ids)
    if not unique_ids or len(unique_ids) != len(design_ids) or "no_BC" in unique_ids:
        raise ValueError("The design must contain unique FASTA IDs, excluding the reserved no_BC label")
    missing = set(labels.values()).difference(unique_ids)
    if missing:
        raise ValueError(f"{len(missing)} assigned CRE IDs missing from design (first: {min(missing)!r}); "
                         "use the design from the association run")
