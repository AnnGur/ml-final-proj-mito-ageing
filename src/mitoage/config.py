"""Paths, tissue lists and fixed choices used across the project."""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
# MITOAGE_DATA / MITOAGE_RESULTS let you point at another data folder (e.g. a test set)
DATA = Path(os.environ.get("MITOAGE_DATA", ROOT / "data"))
DATA_RAW = DATA / "raw"
DATA_PROCESSED = DATA / "processed"
RESULTS = Path(os.environ.get("MITOAGE_RESULTS", ROOT / "results"))
FIGURES = RESULTS / "figures"
TABLES = RESULTS / "tables"

GTEX_DIR = DATA_RAW / "gtex"
MITO_DIR = DATA_RAW / "mitocarta"
MOTRPAC_DIR = DATA_RAW / "motrpac"

SUBJECTS_FILE = GTEX_DIR / "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt"
SAMPLES_FILE = GTEX_DIR / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"
MITOPATHWAYS_FILE = MITO_DIR / "Human.MitoPathways3.0.gmx"
MITOCARTA_FILE = MITO_DIR / "Human.MitoCarta3.0.xls"
# MoTrPAC main-paper transcriptomics results (unadjusted) + rat->human map: primary comparison
MOTRPAC_STD_DIR = MOTRPAC_DIR / "standard_da"
# MoTrPAC mitochondria-paper results, adjusted for mitochondrial content (mt_reads / cardiolipin)
MOTRPAC_DEA_FILE = MOTRPAC_DIR / "TRNSCRPT_timeweise_dea.RData"

# file key -> GTEx tissue name (SMTSD). Keep in sync with scripts/download_data.sh
TISSUES = {
    "muscle_skeletal": "Muscle - Skeletal",
    "heart_left_ventricle": "Heart - Left Ventricle",
    "artery_tibial": "Artery - Tibial",
    "adipose_subcutaneous": "Adipose - Subcutaneous",
    "liver": "Liver",
    "lung": "Lung",
    "skin_sun_exposed_lower_leg": "Skin - Sun Exposed (Lower leg)",
}

# GTEx tissue key -> MoTrPAC tissue code (compared after removing '-' and upper-casing)
MOTRPAC_TISSUES = {
    "muscle_skeletal": "SKMGN",
    "heart_left_ventricle": "HEART",
    "liver": "LIVER",
    "adipose_subcutaneous": "WATSC",
    "lung": "LUNG",
}

AGE_BRACKETS = ["20-29", "30-39", "40-49", "50-59", "60-69", "70-79"]
AGE_MIDPOINTS = {b: int(b[:2]) + 4.5 for b in AGE_BRACKETS}
YOUNG = {"20-29", "30-39"}
OLD = {"60-69", "70-79"}
AGE_3GROUPS = {"20-29": "20-39", "30-39": "20-39", "40-49": "40-59",
               "50-59": "40-59", "60-69": "60-79", "70-79": "60-79"}

# GTEx DTHHRDY (Hardy scale)
HARDY = {
    0: "ventilator",
    1: "violent_fast",
    2: "fast_natural",
    3: "intermediate",
    4: "slow",
}
SEX = {1: "male", 2: "female"}

RANDOM_STATE = 42


def available_tissues() -> list[str]:
    """Tissue keys whose GTEx TPM file has been downloaded."""
    return [t for t in TISSUES if (GTEX_DIR / f"gene_tpm_v8_{t}.gct.gz").exists()]
MIN_PATHWAY_GENES = 5
