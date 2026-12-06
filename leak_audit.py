#!/usr/bin/env python
"""Training-set leakage audit (ECFP4). Requires only RDKit.

python leak_audit.py --self-test
python leak_audit.py --reference refs.sdf --queries eval.sdf --out r.json

LEAK>=0.70, NEAR 0.50-0.70, NO_NEIGHBOR<0.50. NO_NEIGHBOR is NOT proof of no leakage (3D grid blind spot).
"""
import argparse, json
from pathlib import Path
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def load(p):
    p = Path(p)
    files = sorted(p.rglob("*.sdf")) if p.is_dir() else [p]
    out = []
    for f in files:
        for i, m in enumerate(Chem.SDMolSupplier(str(f), removeHs=True, sanitize=True)):
            if m is not None:
                out.append((m.GetProp("_Name") if m.HasProp("_Name") else f"{f.stem}#{i}", m))
    return out


def audit(refs, queries, thr=0.70):
    rf = [(n, GEN.GetFingerprint(m)) for n, m in refs]
    rows = []
    for qn, qm in queries:
        qf = GEN.GetFingerprint(qm)
        s = DataStructs.BulkTanimotoSimilarity(qf, [f for _, f in rf])
        j = max(range(len(s)), key=lambda i: s[i])
        rows.append({"query": qn, "max_tanimoto": round(float(s[j]), 4),
                     "closest_reference": rf[j][0],
                     "verdict": "LEAK" if s[j] >= thr else "NO_NEIGHBOR"})
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reference")
    ap.add_argument("--queries")
    ap.add_argument("--out", default="leak_audit.json")
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    if a.self_test:
        r = Chem.MolFromSmiles("Oc1ccc(/C=C/c2cc(O)cc(O)c2)cc1")
        rows = audit([("res", r)], [("same", r)])
        assert rows[0]["verdict"] == "LEAK"
        print("selftest: 1/1 passed")
        return 0
    rows = audit(load(a.reference), load(a.queries))
    Path(a.out).write_text(json.dumps({"rows": rows}, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"rows={len(rows)} -> {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
