import pandas as pd
import re

tox21 = pd.read_csv(
    "data/raw/invitrodb_v3_3/extracted/INVITRODB_V3_3_SUMMARY/EXPORT_LVL5&6_ASID7_TOX21_200730.csv",
    low_memory=False,
    encoding="latin1",
)
mmp_v33 = tox21[tox21["aeid"] == 1854].copy()
print(f"v3.3 TOX21 export rows for aeid=1854: {len(mmp_v33)}")
assert len(mmp_v33) > 0, "aeid=1854 not found in ASID7 TOX21 export, check assay id"

def norm_cas(x):
    if pd.isna(x):
        return None
    s = str(x).strip()
    s = re.sub(r"[^0-9\-]", "", s)
    return s if s else None

mmp_v33["casn_norm"] = mmp_v33["casn"].apply(norm_cas)
v33_cas_set = set(mmp_v33["casn_norm"].dropna().unique())
print(f"v3.3 unique CAS numbers for aeid=1854: {len(v33_cas_set)}")

chem_map = pd.read_csv("data/processed/mito_chemicals_clean.csv", low_memory=False)
chem_map["casrn_norm"] = chem_map["CASRN"].apply(norm_cas)
dtxsid_to_cas = dict(zip(chem_map["DTXSID"], chem_map["casrn_norm"]))

current = pd.read_csv("data/processed/step2_mmp_dataset.csv", low_memory=False)
current_dtxsids = set(current["DTXSID"].dropna().unique())
print(f"current (v4.3-derived) MMP population: {len(current_dtxsids)}")

unmapped = 0
new_in_v43 = []
already_in_v33 = []
for dtxsid in current_dtxsids:
    cas = dtxsid_to_cas.get(dtxsid)
    if cas is None:
        unmapped += 1
        continue
    if cas in v33_cas_set:
        already_in_v33.append(dtxsid)
    else:
        new_in_v43.append(dtxsid)

print(f"unmapped (no CASRN available for DTXSID): {unmapped}")
print(f"chemicals already present in v3.3 MMP pull (by CAS match): {len(already_in_v33)}")
print(f"chemicals new in v4.3 (not in v3.3 MMP pull, by CAS match): {len(new_in_v43)}")

pd.Series(sorted(new_in_v43), name="DTXSID").to_csv(
    "data/processed/block_e_new_in_v43.csv", index=False
)
pd.Series(sorted(already_in_v33), name="DTXSID").to_csv(
    "data/processed/block_e_already_in_v33.csv", index=False
)
print("wrote data/processed/block_e_new_in_v43.csv and block_e_already_in_v33.csv")
