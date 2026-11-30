# Reads "elm_corrected_sorted_filtered.tsv" and fetches missense variants from gnomAD API
# Writes to "gnomad_missense.tsv"

import time
import requests
import pandas as pd

URL = "https://www.ebi.ac.uk/proteins/api/variation"
BATCH = 100     # API maximum accessions per request
RETRIES = 3


def fetch(session, accs):
    params = {"offset": 0, "size": -1, "consequencetype": "missense", "accession": ",".join(accs)}
    for attempt in range(1, RETRIES + 1):
        try:
            r = session.get(URL, params=params, timeout=900)
            r.raise_for_status()
            print(f"  batch {accs[0]} to {accs[-1]}: attempt {attempt} succeeded")
            return r.json()
        except Exception as e:
            print(f"  batch {accs[0]} to {accs[-1]}: attempt {attempt} failed ({e!r})")
            time.sleep(10 * attempt)
    raise RuntimeError(f"batch starting {accs[0]} failed after {RETRIES} attempts")


def parse(entries):
    rows, bad = [], 0
    for entry in entries:
        seq = entry["sequence"]
        for feature in entry["features"]:
            allele_frequency = next((p["frequency"] for p in feature.get("populationFrequencies", [])
                       if p.get("source", "").startswith("gnomAD v4")), None)
            if allele_frequency is None:
                continue
            pos = int(feature["begin"])
            if pos > len(seq) or seq[pos - 1] != feature.get("wildType"):
                bad += 1  # mapped from a non-canonical transcript
                continue
            rows.append((entry["accession"], pos, feature["wildType"], feature["mutatedType"], allele_frequency))
    return rows, bad


def main():
    accs = sorted(pd.read_csv("elm_corrected_sorted_filtered.tsv", sep="\t").UniProtID.unique())
    batches = [accs[i:i + BATCH] for i in range(0, len(accs), BATCH)]

    rows, bads, returned = [], 0, set()
    with requests.Session() as session:
        session.headers["Accept"] = "application/json"
        for i, batch in enumerate(batches, 1):
            entries = fetch(session, batch)
            row, bad = parse(entries)  # parse immediately so raw JSON isn't kept in memory
            rows += row
            bads += bad
            returned |= {entry["accession"] for entry in entries}
            print(f"{i}/{len(batches)} batches done")
            time.sleep(1)

    df = pd.DataFrame(rows, columns=["UniProtID", "position", "wildtype", "mutation", "allele_frequency"]).drop_duplicates()
    df = df.sort_values(["UniProtID", "position", "mutation"])
    df.to_csv("gnomad_missense.tsv", sep="\t", index=False)
    print(f"{len(df)} variants kept from {df.UniProtID.nunique()} proteins; "
          f"{bads} dropped (position/residue mismatch); "
          f"{len(set(accs) - returned)} of {len(accs)} accessions returned no entry")


if __name__ == "__main__":
    main()
