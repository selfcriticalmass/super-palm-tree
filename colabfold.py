import io
import json
import tarfile
import time
import urllib.parse
import urllib.request

def get_colabfold_paired_msa(id1: str, seq1: str, id2: str, seq2: str) -> str:
    """
    Submits a pair of sequences to ColabFold, waits for completion, 
    and returns the contents of the resulting pair.a3m file as a string.
    """
    api_base = "https://api.colabfold.com"
    headers = {"User-Agent": "interactive-ppi-client/0.1"}

    # 1. Submit Job
    query = f">{id1}\n{seq1}\n>{id2}\n{seq2}\n"
    data = urllib.parse.urlencode({"q": query, "mode": "pairgreedy-env"}).encode()
    req = urllib.request.Request(f"{api_base}/ticket/pair", data=data, headers=headers)
    
    with urllib.request.urlopen(req) as response:
        job_id = json.loads(response.read())["id"]
    print(f"Submitted pair {id1}/{id2}. Job ID: {job_id}")

    # 2. Poll for Completion
    while True:
        req = urllib.request.Request(f"{api_base}/ticket/{job_id}", headers=headers)
        with urllib.request.urlopen(req) as response:
            status = json.loads(response.read()).get("status", "unknown")
            
        if status == "COMPLETE":
            print(f"Job {job_id} complete. Downloading results...")
            break
        elif status == "ERROR":
            raise RuntimeError(f"ColabFold job failed for {id1}/{id2}.")
            
        time.sleep(10)

    # 3. Download and Extract pair.a3m
    req = urllib.request.Request(f"{api_base}/result/download/{job_id}", headers=headers)
    with urllib.request.urlopen(req) as response:
        tar_bytes = response.read()

    with tarfile.open(fileobj=io.BytesIO(tar_bytes), mode="r:gz") as archive:
        member = next((m for m in archive.getmembers() if m.name == "pair.a3m"), None)
        if not member:
            raise RuntimeError("pair.a3m not found in the downloaded archive.")
            
        return archive.extractfile(member).read().decode("utf-8", errors="replace")

# Example usage:
# a3m_result = get_colabfold_paired_msa("ProteinA", "MKVLV...", "ProteinB", "MDAQE...")
# print(a3m_result)