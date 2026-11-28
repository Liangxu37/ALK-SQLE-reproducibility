from pathlib import Path
import json
import pandas as pd

base = Path(__file__).resolve().parent
tables = base / "old/tables"
out = base / "data"
out.mkdir(exist_ok=True)
ledger = pd.read_csv(next(tables.glob("*账本*")), sep="\t", low_memory=False)
ordered = ledger[ledger.biological_rank.notna()].sort_values("biological_rank").copy()
assert (len(ledger), len(ordered)) == (24048, 23633)
cols = [
    "gene_key",
    "biological_rank",
    "priority_tier",
    "n_primary_papers_significant",
    "recurrent_lipid_program_member",
    "independent_primary_recurrence",
]
ordered[cols].to_csv(out / "eligible_genes.csv", index=False)
inprog = ordered.recurrent_lipid_program_member.eq(True)
rep = ordered.independent_primary_recurrence.eq(True)
assert (
    inprog.sum() == 27
    and rep.sum() == 16
    and ordered[inprog & rep].gene_key.tolist() == ["SQLE"]
)
program = ordered[inprog].copy()
assert program.n_primary_papers_significant.value_counts().to_dict() == {
    0.0: 23,
    1.0: 3,
    2.0: 1,
}
program[cols].to_csv(out / "all_27_program_members.csv", index=False)
bg = pd.read_csv(tables / "Review_C_complete_functional_background.csv")
bg = bg[bg.effect.notna() & bg.q.notna()].copy()
assert bg.groupby("study").size().to_dict() == {"Emmer": 21575, "Hamilton": 521}
shared = bg.pivot(index="gene_key", columns="study", values=["effect", "q"])
shared.columns = ["_".join(p) for p in shared.columns]
shared = shared.dropna().join(ordered.set_index("gene_key")[cols[1:]])
assert len(shared) == 487
shared["both_fixed"] = (
    shared.q_Emmer.lt(0.05)
    & shared.q_Hamilton.lt(0.05)
    & (shared.effect_Emmer * shared.effect_Hamilton > 0)
)
shared.to_csv(out / "paired_487_gene_effects.csv")
for q in [
    "Review_C_top27_evidence.csv",
    "Review_C_SQLE_host_all_conditions.csv",
    "Review_C_SQLE_tumour_all_contrasts.csv",
]:
    assert (tables / q).is_file()
s = shared.loc["SQLE"]
assert (
    abs(s.effect_Emmer - 2.836) < 1e-8
    and abs(s.effect_Hamilton - 0.61523) < 1e-6
    and s.both_fixed
)
print(
    "Fixed pair replicated",
    shared.both_fixed.sum(),
    "genes. Sterol and paired",
    shared.recurrent_lipid_program_member.eq(True).sum(),
    "genes.",
)
print(
    shared[shared.recurrent_lipid_program_member.eq(True)]
    .iloc[:, :4]
    .round(4)
    .to_string()
)
