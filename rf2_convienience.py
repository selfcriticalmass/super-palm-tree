import io
import json
import tarfile
import time
import urllib.parse
import urllib.request

def parse_a3m_block(lines: list[str]) -> list[list[str]]:
    """Helper to parse a list of a3m lines into [header, sequence] pairs."""
    entries = []
    for line in lines:
        if line.startswith(">"): 
            entries.append([line, ""])
        else: 
            entries[-1][1] += line
    return entries

def get_rf2_paired_msa(id1: str, seq1: str, id2: str, seq2: str) -> str:
    """
    Submits a pair of sequences to ColabFold, waits for completion, 
    and returns an RF2-formatted, interleaved A3M string.
    """
    api_base = "https://api.colabfold.com"
    headers = {"User-Agent": "interactive-ppi-client/0.1"}

    # 1. Submit Job (Using >101 and >102 for internal parsing later)
    query = f">101\n{seq1}\n>102\n{seq2}\n"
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
            print(f"Job {job_id} complete. Formatting for RoseTTAFold2...")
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
        raw_a3m = archive.extractfile(member).read().decode("utf-8", errors="replace").replace("\x00", "")

    # 4. Parse and format for RoseTTAFold2
    blocks = {101: [], 102: []}
    curr = None
    
    # Split raw A3M back into 101 and 102 blocks
    for line in raw_a3m.splitlines():
        if line.startswith(">101"): curr = 101
        elif line.startswith(">102"): curr = 102
        
        if curr is not None:
            blocks[curr].append(line)

    entries_a = parse_a3m_block(blocks[101])
    entries_b = parse_a3m_block(blocks[102])

    if len(entries_a) < 2 or len(entries_b) < 2:
        print(f"Skipping {id1}/{id2}: no alignment hits found.")
        return None

    # Zip blocks into RF2 side-by-side format
    rf2_lines = [f">query\n{entries_a[0][1]}{entries_b[0][1]}"]
    
    for (head_a, seq_a), (head_b, seq_b) in zip(entries_a[1:], entries_b[1:]):
        # Extract clean accession tokens (e.g., >tr|A0A0... -> A0A0...)
        acc_a = head_a[1:].split("\t")[0].split()[0]
        acc_b = head_b[1:].split("\t")[0].split()[0]
        
        rf2_lines.append(f">{acc_a}|{acc_b}\n{seq_a}{seq_b}")

    return "\n".join(rf2_lines) + "\n"