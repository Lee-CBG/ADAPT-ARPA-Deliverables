from pathlib import Path
import re
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from docx import Document
from docx.shared import Pt, RGBColor, Inches

BASE = Path.cwd()
SOURCE = BASE / "02_data/03_TRUST4"
SCREEN = BASE / "03_results/05_pMHC_TCR_Prediction/02_pMHC_TCR_Patient_Summary.tsv"
OUT = BASE / "03_results/05a_TCR_Repertoire_Reconstruction"
OUT.mkdir(parents=True, exist_ok=True)

screen = pd.read_csv(SCREEN, sep="\t")
files = sorted(SOURCE.glob("*/*_report.tsv"))

assert len(files) == 80
assert screen["patient_id"].nunique() == 80

def get_chain(row):
    for col in ["J", "C", "V"]:
        chains = set(re.findall(r"\b(TR[ABDG])[VDJC]", str(row[col])))
        if len(chains) == 1:
            return next(iter(chains))
        if len(chains) > 1:
            return "AMBIGUOUS"
    return "OTHER"

rows = []

for path in files:
    patient = "-".join(path.parent.name.split("-")[:3])
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    df["chain"] = df.apply(get_chain, axis=1)
    df["valid_CDR3aa"] = (
        df["CDR3aa"].str.fullmatch("[ACDEFGHIKLMNPQRSTVWY]+")
        & df["CDR3nt"].str.fullmatch("[ACGT]+")
        & (df["CDR3nt"].str.len() == 3 * df["CDR3aa"].str.len())
    )

    row = {
        "patient_id": patient,
        "sample_id": path.parent.name
    }

    for chain in ["TRA", "TRB", "TRG", "TRD"]:
        d = df[df["chain"] == chain]
        row[f"{chain}_reported_records"] = len(d)
        row[f"{chain}_unique_CDR3nt"] = d.loc[
            d["CDR3nt"].str.fullmatch("[ACGT]+"), "CDR3nt"
        ].nunique()
        row[f"{chain}_unique_inframe_CDR3aa"] = d.loc[
            d["valid_CDR3aa"], "CDR3aa"
        ].nunique()

    row["ambiguous_chain_records"] = int(
        (df["chain"] == "AMBIGUOUS").sum()
    )
    rows.append(row)

data = pd.DataFrame(rows)

assert data["patient_id"].nunique() == 80
assert set(data["patient_id"]) == set(screen["patient_id"])

data = data.merge(
    screen[[
        "patient_id",
        "subtype",
        "status",
        "unique_TCR_CDR3beta",
        "fraction_peptide_HLA_with_rank_le_001"
    ]],
    on="patient_id",
    validate="one_to_one"
)

data = data.rename(columns={
    "unique_TCR_CDR3beta": "Screened_unique_CDR3beta"
})

data.to_csv(
    OUT / "01_TCR_Patient_Summary.tsv",
    sep="\t", index=False
)

metrics = {
    "TRA_unique_CDR3nt": "TRA unique CDR3nt",
    "TRB_unique_CDR3nt": "TRB unique CDR3nt",
    "TRA_unique_inframe_CDR3aa": "TRA in-frame CDR3aa",
    "TRB_unique_inframe_CDR3aa": "TRB in-frame CDR3aa",
    "TRG_unique_inframe_CDR3aa": "TRG in-frame CDR3aa",
    "TRD_unique_inframe_CDR3aa": "TRD in-frame CDR3aa",
    "Screened_unique_CDR3beta": "Screened CDR3beta"
}

summary = []

for col, label in metrics.items():
    x = data[col]
    summary.append({
        "Metric": label,
        "Patients positive": int((x > 0).sum()),
        "Mean": round(x.mean(), 2),
        "Median": x.median(),
        "Q1": x.quantile(.25),
        "Q3": x.quantile(.75),
        "Min": int(x.min()),
        "Max": int(x.max()),
        "Total": int(x.sum())
    })

summary = pd.DataFrame(summary)

summary.to_csv(
    OUT / "02_TCR_Cohort_Summary.tsv",
    sep="\t", index=False
)

plt.rcParams.update({
    "font.size": 12,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.dpi": 300
})

viridis = plt.get_cmap("viridis")

ordered = data.sort_values(
    "TRB_unique_inframe_CDR3aa",
    ascending=False
).reset_index(drop=True)

x = np.arange(len(ordered))

fig, ax = plt.subplots(figsize=(20, 6.5))

ax.bar(
    x - .2,
    ordered["TRA_unique_inframe_CDR3aa"],
    width=.4, color=viridis(.2), label="TRA"
)

ax.bar(
    x + .2,
    ordered["TRB_unique_inframe_CDR3aa"],
    width=.4, color=viridis(.7), label="TRB"
)

ax.set_xticks(x)
ax.set_xticklabels(
    ordered["patient_id"],
    rotation=90, fontsize=11
)

ax.set_xlabel("Patient", fontsize=18)
ax.set_ylabel("Unique CDR3 amino acid sequences", fontsize=18)
ax.set_title("Reconstructed TCR repertoire richness", fontsize=22)
ax.legend(frameon=False, fontsize=15)

fig.tight_layout()
fig.savefig(OUT / "01_TCR_Repertoire_Richness.png")
plt.close(fig)

s = data[data["status"] == "SCREENED"].copy()

rho = s["Screened_unique_CDR3beta"].rank().corr(
    s["fraction_peptide_HLA_with_rank_le_001"].rank()
)

fig, ax = plt.subplots(figsize=(7, 5.5))

ax.scatter(
    s["Screened_unique_CDR3beta"],
    100 * s["fraction_peptide_HLA_with_rank_le_001"],
    color=viridis(.45),
    s=45, alpha=.85, linewidths=0
)

ax.set_xscale("log")
ax.set_xlabel("Unique CDR3β sequences screened")
ax.set_ylabel("Predicted pMHC recognition coverage (%)")
ax.set_title("TCR richness and predicted recognition")
ax.text(
    .04, .95,
    f"Spearman ρ = {rho:.3f}\nN = {len(s)}",
    transform=ax.transAxes,
    va="top"
)

fig.tight_layout()
fig.savefig(OUT / "02_TCR_Richness_vs_Recognition.png")
plt.close(fig)

doc = Document()
sec = doc.sections[0]
sec.page_width = Inches(11.7)
sec.page_height = Inches(8.3)
sec.left_margin = sec.right_margin = Inches(.5)

doc.styles["Normal"].font.name = "Times New Roman"
doc.styles["Normal"].font.size = Pt(10)
doc.styles["Normal"].font.color.rgb = RGBColor(0, 0, 0)

doc.add_paragraph(
    "Summary of reconstructed TCR repertoires across 80 TCGA-BRCA patients"
).runs[0].bold = True

table = doc.add_table(rows=1, cols=len(summary.columns))
table.style = "Table Grid"

for cell, col in zip(table.rows[0].cells, summary.columns):
    cell.text = col

for values in summary.itertuples(index=False, name=None):
    for cell, value in zip(table.add_row().cells, values):
        cell.text = str(value)

doc.add_paragraph(
    "In-frame CDR3 amino acid sequences contain standard amino acids "
    "without stop codons and have corresponding nucleotide sequences "
    "of matching coding length. Counts represent distinct sequences, "
    "not numbers of T cells or paired alpha-beta receptors. Totals "
    "are sums of patient-specific sequence counts."
)

for row in table.rows:
    for cell in row.cells:
        for paragraph in cell.paragraphs:
            for run in paragraph.runs:
                run.font.name = "Times New Roman"
                run.font.size = Pt(10)
                run.font.color.rgb = RGBColor(0, 0, 0)

doc.save(OUT / "03_TCR_Repertoire_Tables.docx")

print("\nCOHORT SUMMARY")
print(summary.to_string(index=False))

print("\nPATIENTS WITHOUT pMTnet PREDICTIONS")
print(data.loc[
    data["status"] != "SCREENED",
    [
        "patient_id",
        "TRA_unique_inframe_CDR3aa",
        "TRB_unique_inframe_CDR3aa",
        "Screened_unique_CDR3beta"
    ]
].to_string(index=False))

print("\nSpearman correlation:", round(rho, 4))
print("\nAmbiguous chain records:", data["ambiguous_chain_records"].sum())
print("\nResults:", OUT)
