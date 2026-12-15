import csv
import sys

index, ped, n, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
info = {}
with open(ped, encoding="ascii") as fh:
    hdr = fh.readline().split()
    for line in fh:
        d = dict(zip(hdr, line.split()))
        info[d["SampleID"]] = d
rows = []
with open(index, encoding="ascii") as fh:
    for line in fh:
        if line.startswith("##"):
            continue
        f = line.rstrip("\n").split("\t")
        if line.startswith("#"):
            col = {h.lstrip("#"): i for i, h in enumerate(f)}
            continue
        s = f[col["SAMPLE_NAME"]]
        p = info.get(s)
        if p and p["Superpopulation"] == "EUR" and p["Sex"] == "1" and p["FatherID"] == "0" and p["MotherID"] == "0":
            run = f[col["RUN_ID"]]
            rows.append((s, p["Population"], "male", run, f[col["INSTRUMENT_MODEL"]], f[col["READ_COUNT"]], f[col["BASE_COUNT"]],
                         f[col["MD5SUM"]], "https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/data/%s/%s.final.cram" % (run, s),
                         f[col["ENA_FILE_PATH"]]))
rows.sort()
with open(out, "w", encoding="ascii", newline="\n") as fh:
    fh.write("sample\tpopulation\tsex_pedigree\trun\tinstrument\tread_count\tbase_count\tcram_md5\tcram_url_used\tcram_ena_path\n")
    for r in rows[:n]:
        fh.write("\t".join(r) + "\n")
print("eligible: %d; selected: %s" % (len(rows), ", ".join(r[0] for r in rows[:n])))
