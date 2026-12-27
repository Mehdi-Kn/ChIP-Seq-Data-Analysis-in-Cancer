"""Reduce processed ER peak summaries to aggregate overlap statistics."""

import csv, gzip, tarfile, statistics, sys
from pathlib import Path


def load(cache):
    with gzip.open(cache / "ermeta.gz", "rt") as file:
        fields = [
            r[1:]
            for r in csv.reader(file, delimiter="\t")
            if r and r[0] in ("!Sample_geo_accession", "!Sample_characteristics_ch1")
        ]
    tissues = {}
    for sid, condition, tissue, antibody in zip(*fields, strict=True):
        if condition in (
            "condition: Responder",
            "condition: Non-responder",
        ) and antibody.startswith("antibody: anti-ER "):
            tissues.setdefault(tissue, []).append(sid)
    assert len(tissues) == 15 and sum(map(len, tissues.values())) == 18
    return {
        sid: (f"T{i:02}", j)
        for i, ids in enumerate(tissues.values(), 1)
        for j, sid in enumerate(ids, 1)
    }


def prepare(cache, dest):
    selected = load(cache)
    locs = {}
    rows = []
    with tarfile.open(cache / "peaks.tar") as tar:
        for member in sorted(tar.getmembers(), key=lambda m: m.name):
            sid = member.name.split("_")[0]
            if sid not in selected or not member.name.endswith("_peaks.txt.gz"):
                continue
            assert sid not in locs
            text = gzip.decompress(tar.extractfile(member).read()).decode().splitlines()
            peaks = list(
                csv.DictReader(
                    (s for s in text if s and not s.startswith("#")), delimiter="\t"
                )
            )
            sites = [(p["chr"], (int(p["start"]) + int(p["end"])) // 2) for p in peaks]
            locs[sid] = sites
            rows.append(
                [
                    *selected[sid],
                    sid,
                    len(sites),
                    statistics.median(int(p["length"]) for p in peaks),
                ]
            )
    assert set(locs) == set(selected)
    pairs = []
    for width in (500, 1000, 2000):
        bins = {
            sid: {(chrom, x // width) for chrom, x in sites}
            for sid, sites in locs.items()
        }
        for i, u in enumerate(sorted(bins)):
            for v in sorted(bins)[i + 1 :]:
                pairs.append(
                    [width, u, v, len(bins[u]), len(bins[v]), len(bins[u] & bins[v])]
                )
    dest.mkdir(exist_ok=True, parents=True)
    for name, fields, body in [
        ("profiles", "tissue replicate accession peaks median_length", rows),
        ("overlaps", "width first second n_first n_second shared", pairs),
    ]:
        with (dest / (name + ".tsv")).open("w") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(fields.split())
            writer.writerows(body)


if __name__ == "__main__":
    prepare(Path(sys.argv[1]), Path(sys.argv[2]))
