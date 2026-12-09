"""Read the phenopacket-store release and shape it into one row per patient."""

import json
import zipfile
from pathlib import Path

import pandas as pd

from src.constants import PHENOPACKETS_DIR


def read_phenopackets(path: Path = PHENOPACKETS_DIR / "all_phenopackets.zip") -> list[dict]:
    """Every phenopacket of the release, read straight from the zip (one JSON file per patient)."""
    with zipfile.ZipFile(path) as archive:
        return [json.loads(archive.read(n)) for n in archive.namelist() if n.endswith(".json")]


def patient(phenopacket: dict) -> dict:
    """Causal gene, disease, papers, and observed and excluded terms of one phenopacket.

    Every phenopacket of the release has one diagnosis. The gene is missing when the cause is not a
    single gene (e.g. a chromosomal deletion).
    """
    features = phenopacket.get("phenotypicFeatures", [])
    diagnosis = phenopacket["interpretations"][0]["diagnosis"]
    variant = diagnosis["genomicInterpretations"][0]["variantInterpretation"]
    gene = variant["variationDescriptor"].get("geneContext", {})
    return {
        "patient_id": phenopacket["id"],
        "gene": gene.get("symbol"),
        "disease_id": diagnosis["disease"]["id"],
        "pmids": frozenset(r["id"] for r in phenopacket["metaData"].get("externalReferences", [])),
        "observed": frozenset(f["type"]["id"] for f in features if not f.get("excluded")),
        "excluded": frozenset(f["type"]["id"] for f in features if f.get("excluded")),
    }


def read_patients(path: Path = PHENOPACKETS_DIR / "all_phenopackets.zip") -> pd.DataFrame:
    """Patient id -> causal gene, disease, papers, and observed and excluded terms."""
    return pd.DataFrame(map(patient, read_phenopackets(path))).set_index("patient_id")
