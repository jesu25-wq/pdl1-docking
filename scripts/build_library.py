import csv
import json
import time
import urllib.request
import urllib.parse

KNOWN_INHIBITORS = [
    ("BMS-202", "BMS-202"),
    ("BMS-8", "BMS-8"),
    ("BMS-37", "BMS-37"),
    ("BMS-200", "BMS-200"),
    ("BMS-1001", "BMS-1001"),
    ("BMS-1166", "BMS-1166"),
    ("INCB086550", "INCB086550"),
]

NEGATIVE_CONTROLS = [
    "aspirin", "ibuprofen", "naproxen", "acetaminophen", "caffeine",
    "metformin", "atorvastatin", "losartan", "omeprazole", "amlodipine",
    "metoprolol", "simvastatin", "fluoxetine", "sertraline", "cetirizine",
    "loratadine", "sildenafil", "diazepam", "warfarin", "furosemide",
]

def fetch_json(url):
    req = urllib.request.Request(url, headers={"User-Agent": "pdl1-docking-study/1.0"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        return json.loads(resp.read().decode("utf-8"))

def get_props_by_name(name):
    q = urllib.parse.quote(name)
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{q}/property/CanonicalSMILES,IsomericSMILES,MolecularWeight/JSON"
    data = fetch_json(url)
    p = data["PropertyTable"]["Properties"][0]
    smi = p.get("IsomericSMILES") or p.get("CanonicalSMILES") or p.get("ConnectivitySMILES")
    return str(p["CID"]), smi, float(p["MolecularWeight"])

def get_similar_cids(cid, threshold=85, max_records=100):
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/fastsimilarity_2d/cid/{cid}/cids/JSON?Threshold={threshold}&MaxRecords={max_records}"
    data = fetch_json(url)
    return [str(c) for c in data.get("IdentifierList", {}).get("CID", [])]

def get_props_by_cids(cids):
    rows = []
    for i in range(0, len(cids), 50):
        batch = ",".join(cids[i:i+50])
        url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{batch}/property/CanonicalSMILES,IsomericSMILES,MolecularWeight/JSON"
        data = fetch_json(url)
        for p in data["PropertyTable"]["Properties"]:
            smi = p.get("IsomericSMILES") or p.get("CanonicalSMILES") or p.get("ConnectivitySMILES")
            mw = float(p.get("MolecularWeight", 0))
            if smi and "." not in smi and 200 <= mw <= 650:
                rows.append((str(p["CID"]), smi, mw))
        time.sleep(0.3)
    return rows

records = []
seen_cids = set()

print("Fetching known PD-L1 inhibitors...")
seed_cids = []
for label, query in KNOWN_INHIBITORS:
    try:
        cid, smi, mw = get_props_by_name(query)
        if cid not in seen_cids:
            seen_cids.add(cid)
            records.append((label, cid, "known_inhibitor", mw, smi))
            if label in ("BMS-202", "BMS-1166"):
                seed_cids.append(cid)
            print(f"  OK: {label} (CID {cid}, MW {mw:.1f})")
    except Exception as e:
        print(f"  WARN: {label} failed ({e})")
    time.sleep(0.25)

print("Fetching negative-control drugs...")
for drug in NEGATIVE_CONTROLS:
    try:
        cid, smi, mw = get_props_by_name(drug)
        if cid not in seen_cids and "." not in smi:
            seen_cids.add(cid)
            records.append((drug, cid, "negative_control", mw, smi))
    except Exception as e:
        print(f"  WARN: {drug} failed ({e})")
    time.sleep(0.25)

print("Fetching PubChem 2D-similarity drug-like analogs...")
candidate_cids = []
for scid in seed_cids:
    try:
        cids = get_similar_cids(scid, threshold=85, max_records=100)
        for c in cids:
            if c not in seen_cids and c not in candidate_cids:
                candidate_cids.append(c)
    except Exception as e:
        print(f"  WARN: similarity search for CID {scid} failed ({e})")
    time.sleep(0.3)

for cid, smi, mw in get_props_by_cids(candidate_cids):
    if cid not in seen_cids:
        seen_cids.add(cid)
        records.append((f"CID_{cid}", cid, "candidate_analog", mw, smi))

with open("ligands/library_metadata.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["name", "pubchem_cid", "category", "mw", "smiles"])
    w.writerows(records)

with open("ligands/library.smi", "w") as f:
    for name, cid, cat, mw, smi in records:
        f.write(f"{smi}\t{name}\n")

from collections import Counter
counts = Counter(r[2] for r in records)
print("\n=== LIBRARY SUMMARY ===")
for k, v in counts.items():
    print(f"  {k}: {v}")
print(f"  TOTAL: {len(records)}")
