
# -*- coding: utf-8 -*-
"""
PAM50 + ROR (Parker 2009) con normalización 0–100.
"""

from __future__ import annotations
from pathlib import Path
from typing import Dict, List, Tuple
import math
import pandas as pd


# Configuración básica
PATH_ZSCORES   = Path("zscore1593.xlsx")
PATH_CENTROIDS = Path("Centroids_Parker.xlsx")

# Si es None se usan todas las columnas de muestra (excepto GeneSymbol)
SAMPLE_COL_NAME: str | None = None

# Tamaño tumoral codificado como T (0 o 1)
TUMOR_SIZE_T: int = 1

# Rango de referencia opcional para ROR-S y ROR-C; si es None se usa el rango teórico
COHORT_ROR_S_MINMAX: Tuple[float, float] | None = None
COHORT_ROR_C_MINMAX: Tuple[float, float] | None = None

# Para localizar la columna de genes cuando el nombre no es exactamente GeneSymbol
GENE_COL_HINTS = ["gene", "symbol", "genesymbol"]

OUTPUT_XLSX = "pam50_ror_0_100_2.xlsx"


def _standardize_gene_col(df: pd.DataFrame, hints: List[str]) -> pd.DataFrame:
    if "GeneSymbol" in df.columns:
        return df

    candidates = [c for c in df.columns if any(h in str(c).lower() for h in hints)]
    if candidates:
        df = df.rename(columns={candidates[0]: "GeneSymbol"})
    else:
        df = df.rename(columns={df.columns[0]: "GeneSymbol"})
    return df


def _pick_sample_cols(df: pd.DataFrame, preferred: str | None) -> List[str]:
    if preferred and preferred in df.columns:
        return [preferred]
    return [c for c in df.columns if c != "GeneSymbol"]


def _normalize_centroid_names(df: pd.DataFrame) -> pd.DataFrame:
    rename_map = {}
    for c in df.columns:
        key = str(c).strip().lower().replace("-", "").replace("_", "")
        if key == "basal":
            rename_map[c] = "Basal"
        elif key in ("her2", "her2enriched", "her2enriquecido"):
            rename_map[c] = "Her2"
        elif key in ("luma", "luminala"):
            rename_map[c] = "LumA"
        elif key in ("lumb", "luminalb"):
            rename_map[c] = "LumB"
        elif key in ("normal", "normallike"):
            rename_map[c] = "Normal"
    return df.rename(columns=rename_map)


def _subtype_cols(df: pd.DataFrame) -> List[str]:
    wanted = ["Basal", "Her2", "LumA", "LumB", "Normal"]
    present = [w for w in wanted if w in df.columns]
    if len(present) < 3:
        raise ValueError("No se reconocen suficientes columnas de centroides.")
    return present


def spearman_rho(x: pd.Series, y: pd.Series) -> float:
    """Spearman calculado como Pearson sobre los rangos."""
    xr = x.rank(method="average")
    yr = y.rank(method="average")
    xm = xr - xr.mean()
    ym = yr - yr.mean()
    denom = (xm.pow(2).sum() * ym.pow(2).sum()) ** 0.5
    if denom == 0 or math.isclose(denom, 0.0):
        return float("nan")
    return float((xm * ym).sum() / denom)


def ror_scores(rhos: Dict[str, float], T: float) -> Tuple[float, float]:
    """
    Parker 2009:
      ROR-S =  0.05*Basal + 0.12*Her2  - 0.34*LumA + 0.23*LumB
      ROR-C =  0.05*Basal + 0.11*Her2  - 0.23*LumA + 0.09*LumB + 0.17*T
    """
    ror_s = 0.05 * rhos["Basal"] + 0.12 * rhos["Her2"] - 0.34 * rhos["LumA"] + 0.23 * rhos["LumB"]
    ror_c = 0.05 * rhos["Basal"] + 0.11 * rhos["Her2"] - 0.23 * rhos["LumA"] + 0.09 * rhos["LumB"] + 0.17 * float(T)
    return ror_s, ror_c


def _theoretical_minmax_ror_s() -> Tuple[float, float]:
    rng = abs(0.05) + abs(0.12) + abs(-0.34) + abs(0.23)
    return -rng, +rng


def _theoretical_minmax_ror_c(T: float) -> Tuple[float, float]:
    corr_rng = abs(0.05) + abs(0.11) + abs(-0.23) + abs(0.09)
    return -corr_rng + 0.17 * T, +corr_rng + 0.17 * T


def scale_0_100(value: float, vmin: float, vmax: float) -> float:
    if vmax <= vmin:
        return float("nan")
    s = 100.0 * (value - vmin) / (vmax - vmin)
    if s < 0.0:
        return 0.0
    if s > 100.0:
        return 100.0
    return s


def main():
    zs = pd.read_excel(PATH_ZSCORES)
    cent = pd.read_excel(PATH_CENTROIDS)

    zs = _standardize_gene_col(zs, GENE_COL_HINTS)
    cent = _standardize_gene_col(cent, GENE_COL_HINTS)
    cent = _normalize_centroid_names(cent)

    subtype_cols = _subtype_cols(cent)
    sample_cols = _pick_sample_cols(zs, SAMPLE_COL_NAME)

    zs["GeneSymbol"] = zs["GeneSymbol"].astype(str).str.strip()
    cent["GeneSymbol"] = cent["GeneSymbol"].astype(str).str.strip()
    zs = zs.drop_duplicates(subset=["GeneSymbol"])
    cent = cent.drop_duplicates(subset=["GeneSymbol"])

    merged_base = cent[["GeneSymbol"] + subtype_cols]

    missing_in_sample = sorted(set(cent["GeneSymbol"]) - set(zs["GeneSymbol"]))
    missing_in_centroid = sorted(set(zs["GeneSymbol"]) - set(cent["GeneSymbol"]))

    print("\n=== Alineación de genes ===")
    print(f"Genes en centroides : {cent['GeneSymbol'].nunique()}")
    print(f"Genes en la(s) muestra(s) : {zs['GeneSymbol'].nunique()}")
    print(f"Genes en centroides que faltan en muestras: {len(missing_in_sample)}")
    print(f"Genes en muestras que faltan en centroides: {len(missing_in_centroid)}")

    rows_out = []

    for s_col in sample_cols:
        merged = merged_base.merge(
            zs[["GeneSymbol", s_col]],
            on="GeneSymbol",
            how="inner",
            validate="one_to_one"
        )

        if merged.shape[0] < 30:
            raise ValueError(
                f"La muestra '{s_col}' tiene muy pocos genes alineados para clasificar ({merged.shape[0]})."
            )

        sample = merged[s_col].astype(float)

        rhos: Dict[str, float] = {}
        dists: Dict[str, float] = {}

        for st in subtype_cols:
            rho = spearman_rho(sample, merged[st].astype(float))
            rhos[st] = rho
            dists[st] = 1.0 - rho

        best_st = min(dists.items(), key=lambda kv: kv[1])[0]

        for need in ["Basal", "Her2", "LumA", "LumB"]:
            if need not in rhos or pd.isna(rhos[need]):
                raise ValueError(f"Falta ρ de {need} para calcular ROR.")

        ror_s, ror_c = ror_scores(rhos, TUMOR_SIZE_T)

        if COHORT_ROR_S_MINMAX:
            s_min, s_max = COHORT_ROR_S_MINMAX
        else:
            s_min, s_max = _theoretical_minmax_ror_s()

        if COHORT_ROR_C_MINMAX:
            c_min, c_max = COHORT_ROR_C_MINMAX
        else:
            c_min, c_max = _theoretical_minmax_ror_c(TUMOR_SIZE_T)

        ror_s_0100 = scale_0_100(ror_s, s_min, s_max)
        ror_c_0100 = scale_0_100(ror_c, c_min, c_max)

        print(f"\n=== Resultados para muestra: {s_col} ===")
        print("Correlaciones (ρ) y distancias (1−ρ):")
        for st in sorted(dists.keys(), key=lambda k: dists[k]):
            print(f"  {st:<6}  rho={rhos[st]: .6f}   distancia={dists[st]: .6f}")
        print(f"\nSubtipo asignado: {best_st}")
        print(f"T (tumor ≥2 cm=1, <2 cm=0): {TUMOR_SIZE_T}")
        print(f"ROR-S          : {ror_s:.6f}   | ROR-S (0–100): {ror_s_0100:.2f}")
        print(f"ROR-C          : {ror_c:.6f}   | ROR-C (0–100): {ror_c_0100:.2f}")

        row = {
            "Sample": s_col,
            "Subtype": best_st,
            "T": TUMOR_SIZE_T,
            "ROR_S": ror_s,
            "ROR_S_0_100": ror_s_0100,
            "ROR_C": ror_c,
            "ROR_C_0_100": ror_c_0100,
        }

        for st in ["Basal", "Her2", "LumA", "LumB", "Normal"]:
            if st in rhos:
                row[f"rho_{st}"] = rhos[st]

        for st in ["Basal", "Her2", "LumA", "LumB", "Normal"]:
            if st in dists:
                row[f"dist_{st}"] = dists[st]

        rows_out.append(row)

    out_df = pd.DataFrame(rows_out)
    with pd.ExcelWriter(OUTPUT_XLSX, engine="openpyxl") as xw:
        out_df.to_excel(xw, index=False, sheet_name="Results")

    print(f"\nExcel exportado: {OUTPUT_XLSX}")


if __name__ == "__main__":
    main()
