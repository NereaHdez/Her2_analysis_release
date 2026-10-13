"""
01_parse_clinical_xmls.py
=========================
Parsea todos los XMLs clínicos de TCGA-BRCA y genera una tabla maestra (clinical_master.csv).

Uso:
    python 01_parse_clinical_xmls.py --xml_dir ./clinical_xmls --output clinical_master.csv

Estructura esperada de xml_dir:
    clinical_xmls/
        nationwidechildrens_org_clinical_TCGA-A1-XXXX.xml
        nationwidechildrens_org_clinical_TCGA-A2-XXXX.xml
        ...

El script funciona ya con el XML de muestra. Cuando tengas todos los XMLs
descargados del GDC, apunta --xml_dir a la carpeta que los contenga.
"""

import os
import glob
import argparse
import pandas as pd
import xml.etree.ElementTree as ET
from pathlib import Path


# ── Campos que extraemos ────────────────────────────────────────────────────

# Campos con preferred_name en el XML
PREFERRED_NAME_FIELDS = {
    # HER2 / ERBB2  (her2_status_by_ihc se guarda con su nombre original del XML)
    "her2_status_by_ihc":            "her2_status_by_ihc",
    "her2_ihc_score":                "her2_ihc_score",
    "her2_fish_status":              "her2_fish_status",
    "her2_cent17_ratio":             "her2_cent17_ratio",
    "her2_copy_number":              "her2_copy_number",
    "cent17_copy_number":            "cent17_copy_number",
    "her2_ihc_percent_positive":     "her2_ihc_pct_pos",
    "her2_positivity_method_text":   "her2_positivity_method",
    # HER2 en nuevo evento tumoral (follow-up)
    "nte_her2_status":               "nte_her2_status",
    "nte_her2_fish_status":          "nte_her2_fish_status",
    "nte_her2_positivity_ihc_score": "nte_her2_ihc_score",
    # ER / PR
    "er_status_by_ihc":         "er_ihc_status",
    "er_ihc_score":             "er_ihc_score",
    "pr_status_by_ihc":         "pr_ihc_status",
    # Staging
    "ajcc_pathologic_tumor_stage": "stage_pathologic",
    "ajcc_clinical_tumor_stage":   "stage_clinical",
    "ajcc_staging_edition":        "stage_edition",
    # Histología
    "histologic_diagnosis":        "histologic_type",
    # Demografía
    "gender":                      "gender",
    "race":                        "race",
    "ethnicity":                   "ethnicity",
    "menopause_status":            "menopause_status",
    # Supervivencia
    "vital_status":                "vital_status",
    "death_days_to":               "days_to_death",
    "last_contact_days_to":        "days_to_last_followup",
    # Ganglios linfáticos
    "lymph_nodes_examined":        "lymph_nodes_examined",
    "lymph_nodes_examined_count":  "lymph_nodes_count",
    "lymph_nodes_examined_he_count": "lymph_nodes_positive_he",
    "lymph_nodes_examined_ihc_count": "lymph_nodes_positive_ihc",
    # Tratamiento
    "history_neoadjuvant_treatment":    "neoadjuvant_tx",
    "pharmaceutical_therapy_drug_name": "drug_name",
    "pharmaceutical_therapy_type":      "drug_type",
    "treatment_best_response":          "treatment_response",
    "radiation_treatment_adjuvant":     "radiation_adjuvant",
    # Recurrencia
    "new_tumor_event_dx_indicator":     "new_tumor_event",
    "new_tumor_event_dx_days_to":       "days_to_new_tumor",
    "new_tumor_event_site":             "new_tumor_site",
    # Margin
    "margin_status":                    "margin_status",
    # Diagnóstico inicial
    "method_initial_path_dx":           "biopsy_method",
    "anatomic_organ_subdivision":       "tumor_quadrant",
}

# Campos que NO tienen preferred_name → se sacan por tag local
TAG_LOCAL_FIELDS = {
    "age_at_initial_pathologic_diagnosis": "age_at_diagnosis",
    "bcr_patient_barcode":                 "patient_id",   # backup por si acaso
}


# ── Parser ───────────────────────────────────────────────────────────────────

def parse_xml(xml_path: str) -> dict:
    """Extrae todos los campos relevantes de un XML clínico de TCGA-BRCA."""
    try:
        tree = ET.parse(xml_path)
        root = tree.getroot()
    except ET.ParseError as e:
        print(f"  [WARN] No se pudo parsear {xml_path}: {e}")
        return {}

    record = {"xml_file": os.path.basename(xml_path)}

    # ── Índice por preferred_name ──────────────────────────────────────────
    pn_index = {}   # preferred_name → list of values (puede haber repetidos, ej. drugs)
    tag_index = {}  # local_tag      → first value

    for elem in root.iter():
        text = elem.text.strip() if elem.text and elem.text.strip() else None
        pn = elem.get("preferred_name", "").strip()
        local = elem.tag.split("}")[-1]

        if pn:
            if pn not in pn_index:
                pn_index[pn] = []
            if text:
                pn_index[pn].append(text)

        if local and text and local not in tag_index:
            tag_index[local] = text

    # ── Extraer patient_id desde shared:bcr_patient_barcode ───────────────
    barcode_vals = pn_index.get("", [])  # preferred_name vacío → bcr_patient_barcode
    # Buscar directamente por tag local
    record["patient_id"] = tag_index.get("bcr_patient_barcode", None)

    # Campos donde el último valor es el más reciente (follow-up updates)
    TAKE_LAST = {
        "vital_status", "last_contact_days_to", "death_days_to",
        "new_tumor_event_dx_indicator", "new_tumor_event_dx_days_to",
        "treatment_best_response",
    }

    # ── Mapear campos preferred_name ──────────────────────────────────────
    for pn, col in PREFERRED_NAME_FIELDS.items():
        vals = pn_index.get(pn, [])
        if not vals:
            record[col] = None
        elif len(vals) == 1:
            record[col] = vals[0]
        elif pn in TAKE_LAST:
            # Tomar el último valor (follow-up más reciente)
            record[col] = vals[-1]
        else:
            # Campos multivaluados genuinos (ej. varios drugs) → concatenar con |
            unique_vals = list(dict.fromkeys(vals))  # deduplicar manteniendo orden
            record[col] = " | ".join(unique_vals)

    # ── Mapear campos por tag local ────────────────────────────────────────
    for local, col in TAG_LOCAL_FIELDS.items():
        if col not in record or record[col] is None:
            record[col] = tag_index.get(local, None)

    return record


# ── Post-procesado ───────────────────────────────────────────────────────────

def postprocess(df: pd.DataFrame) -> pd.DataFrame:
    """Limpieza y variables derivadas."""

    # ── 1. Normalizar HER2 IHC status ─────────────────────────────────────
    her2_map = {
        "positive": "Positive",
        "negative": "Negative",
        "equivocal": "Equivocal",
        "indeterminate": "Equivocal",
    }
    df["her2_status_by_ihc"] = (
        df["her2_status_by_ihc"]
        .str.lower()
        .map(her2_map)
        .fillna(df["her2_status_by_ihc"])
    )

    # ── 2. HER2 score numérico (0, 1, 2, 3) ──────────────────────────────
    score_map = {"0": 0, "1+": 1, "2+": 2, "3+": 3,
                 "0+": 0, "1": 1, "2": 2, "3": 3}
    df["her2_ihc_score_num"] = df["her2_ihc_score"].map(score_map)

    # ── 3. HER2 final status (ASCO/CAP 2018) ─────────────────────────────
    #   Positive  = IHC 3+  OR  (IHC 2+ AND FISH Positive)
    #   Negative  = IHC 0/1+ OR  (IHC 2+ AND FISH Negative)
    #   Equivocal = IHC 2+ AND FISH Equivocal/missing
    def her2_final(row):
        ihc = str(row.get("her2_status_by_ihc") or "").lower()
        score = row.get("her2_ihc_score_num")
        fish = str(row.get("her2_fish_status") or "").lower()

        if ihc == "positive" or score == 3:
            # IHC 3+ → positivo directo
            if score == 3 or (score is None and ihc == "positive"):
                return "Positive"
        if score == 2 or ihc == "equivocal":
            if "positive" in fish:
                return "Positive"
            elif "negative" in fish:
                return "Negative"
            else:
                return "Equivocal"
        if score in [0, 1] or ihc == "negative":
            return "Negative"
        return None

    df["her2_final"] = df.apply(her2_final, axis=1)

    # ── 4. ER/PR numérico ─────────────────────────────────────────────────
    pos_neg = {"positive": 1, "negative": 0, "indeterminate": None}
    df["er_positive"] = df["er_ihc_status"].str.lower().map(pos_neg)
    df["pr_positive"] = df["pr_ihc_status"].str.lower().map(pos_neg)

    # ── 5. Subtipo IHC (HR+/HER2-, HR+/HER2+, HR-/HER2+, TNBC) ─────────
    def ihc_subtype(row):
        her2 = row.get("her2_final")
        er = row.get("er_positive")
        pr = row.get("pr_positive")
        hr = 1 if (er == 1 or pr == 1) else (0 if (er == 0 and pr == 0) else None)
        if her2 is None or hr is None:
            return None
        if her2 == "Positive" and hr == 1:
            return "HR+HER2+"
        if her2 == "Positive" and hr == 0:
            return "HR-HER2+"
        if her2 == "Negative" and hr == 1:
            return "HR+HER2-"
        if her2 == "Negative" and hr == 0:
            return "TNBC"
        return None

    df["ihc_subtype"] = df.apply(ihc_subtype, axis=1)

    # ── 6. Overall survival (días) ────────────────────────────────────────
    df["days_to_death"] = pd.to_numeric(df["days_to_death"], errors="coerce")
    df["days_to_last_followup"] = pd.to_numeric(df["days_to_last_followup"], errors="coerce")
    df["os_days"] = df["days_to_death"].fillna(df["days_to_last_followup"])
    df["os_event"] = (df["vital_status"].str.lower() == "dead").astype(float)

    # ── 7. Edad numérica ─────────────────────────────────────────────────
    df["age_at_diagnosis"] = pd.to_numeric(df["age_at_diagnosis"], errors="coerce")

    # ── 8. FISH binario ──────────────────────────────────────────────────
    fish_map = {"positive": 1, "negative": 0, "equivocal": None}
    df["her2_fish_positive"] = df["her2_fish_status"].str.lower().map(fish_map)

    # ── 9. Stage simplificado ────────────────────────────────────────────
    def simplify_stage(s):
        if pd.isna(s):
            return None
        s = str(s).upper()
        for roman in ["IV", "III", "II", "I"]:
            if roman in s:
                return roman
        return None

    df["stage_simple"] = df["stage_pathologic"].apply(simplify_stage)

    return df


# ── Main ─────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description="Parsea XMLs clínicos TCGA-BRCA")
    parser.add_argument("--xml_dir", default=".", help="Directorio con los XMLs")
    parser.add_argument("--output", default="clinical_master.csv", help="CSV de salida")
    parser.add_argument("--pattern", default="*clinical*.xml", help="Glob pattern")
    args = parser.parse_args()

    xml_files = glob.glob(os.path.join(args.xml_dir, "**", args.pattern), recursive=True)
    xml_files += glob.glob(os.path.join(args.xml_dir, args.pattern))
    xml_files = list(set(xml_files))

    if not xml_files:
        print(f"[ERROR] No se encontraron XMLs en {args.xml_dir} con patrón '{args.pattern}'")
        return

    print(f"Encontrados {len(xml_files)} XMLs. Parseando...")

    records = []
    for f in sorted(xml_files):
        rec = parse_xml(f)
        if rec:
            records.append(rec)

    df = pd.DataFrame(records)
    df = postprocess(df)

    # Orden de columnas
    priority_cols = [
        "patient_id", "xml_file",
        "her2_status_by_ihc", "her2_ihc_score", "her2_ihc_score_num",
        "her2_fish_status", "her2_fish_positive", "her2_final",
        "her2_cent17_ratio", "her2_copy_number",
        "er_ihc_status", "er_positive", "pr_ihc_status", "pr_positive",
        "ihc_subtype",
        "stage_pathologic", "stage_simple",
        "histologic_type", "age_at_diagnosis", "menopause_status",
        "vital_status", "os_days", "os_event",
        "days_to_death", "days_to_last_followup",
        "neoadjuvant_tx", "drug_name", "drug_type", "treatment_response",
        "new_tumor_event", "days_to_new_tumor",
        "lymph_nodes_count", "lymph_nodes_positive_he",
        "margin_status", "biopsy_method", "tumor_quadrant",
        "gender", "race", "ethnicity",
        "nte_her2_status", "nte_her2_fish_status", "nte_her2_ihc_score",
        "her2_positivity_method",
    ]
    other_cols = [c for c in df.columns if c not in priority_cols]
    df = df[[c for c in priority_cols if c in df.columns] + other_cols]

    df.to_csv(args.output, index=False)
    print(f"\nGuardado: {args.output}  ({len(df)} pacientes, {len(df.columns)} columnas)")

    # ── Resumen rápido ────────────────────────────────────────────────────
    print("\n── Distribución HER2 IHC status (her2_status_by_ihc) ──")
    print(df["her2_status_by_ihc"].value_counts(dropna=False).to_string())
    print("\n── HER2 IHC score ──")
    print(df["her2_ihc_score"].value_counts(dropna=False).to_string())
    print("\n── HER2 final (ASCO/CAP 2018) ──")
    print(df["her2_final"].value_counts(dropna=False).to_string())
    print("\n── Subtipo IHC ──")
    print(df["ihc_subtype"].value_counts(dropna=False).to_string())


if __name__ == "__main__":
    main()