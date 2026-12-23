"""Make the simulated files of docs/tutorial.md. Run inside examples/tutorial.

80 genes with two transcripts each, 4 control and 4 treated samples in two batches. In the
first 10 genes the second transcript, which skips one exon, is used more after treatment.
"""

from pathlib import Path

import numpy as np

from exonara import flatten_annotation

GENES, CHANGED = 80, 10


def main():
    rng = np.random.default_rng(20261223)
    lines, position = [], {"chr1": 1000, "chr2": 1000}
    skipped, previous = {}, {}
    for g in range(1, GENES + 1):
        chrom, strand = ("chr1", "chr2")[g % 2], "+-"[g // 4 % 2]
        gene, exons = f"gene{g:02d}", []
        for _ in range(rng.integers(4, 9)):
            start = position[chrom] + int(rng.integers(200, 2000))
            position[chrom] = start + int(rng.integers(90, 600))
            exons.append((start, position[chrom]))
        position[chrom] += 5000
        # Two pairs of genes overlap, so that they are joined.
        if g in (42, 62):
            exons[0] = (previous[chrom] - 40, exons[0][1])
        previous[chrom] = exons[-1][1]
        out = int(rng.integers(1, len(exons) - 1))
        shorter = [exon for i, exon in enumerate(exons) if i != out]
        shorter[-1] = (shorter[-1][0], shorter[-1][1] - 40)
        skipped[gene] = exons[out]
        for name, parts in ((f"{gene}.1", exons), (f"{gene}.2", shorter)):
            attributes = f'gene_id "{gene}"; transcript_id "{name}";'
            for start, end in parts:
                lines.append(
                    f"{chrom}\tsimulated\texon\t{start}\t{end}\t.\t{strand}\t.\t{attributes}\n"
                )
    Path("genes.gtf").write_text("".join(lines), encoding="utf-8")
    bins = flatten_annotation("genes.gtf")

    treated = np.repeat([0, 1], 4)
    batch = np.tile([0, 1], 4)
    depth = np.array([1.0, 0.8, 1.2, 0.9, 1.1, 0.7, 1.3, 1.0])
    counts = np.empty((len(bins), 8), dtype=int)
    level = {gene: np.exp(rng.normal(0.6, 0.7)) for gene in bins.gene_id.unique()}
    for i, (_, row) in enumerate(bins.iterrows()):
        length = row.end - row.start + 1
        use = np.exp(rng.normal(0, 0.3)) * np.ones(8)
        gene = row.transcripts.split(".")[0]
        number = int(gene.removeprefix("gene"))
        if (row.start, row.end) == skipped[gene]:
            use *= np.where(treated == 1, 0.3, 0.9) if number <= CHANGED else 0.8
        if number % 3 == 0:
            use = use * np.where(treated == 1, 1.7, 1.0)
        if number % 9 == 0 and row.start == bins.start[bins.gene_id == row.gene_id].min():
            use = use * np.where(batch == 1, 1.8, 1.0)
        mean = level[row.gene_id] * length * 0.4 * use * depth + 0.2
        size = 1 / (0.03 + 1 / mean)
        counts[i] = rng.negative_binomial(size, size / (size + mean))
    order = np.argsort(bins.index.str.replace(":E", ":").to_numpy().astype(str), kind="stable")
    Path("counts").mkdir(exist_ok=True)
    samples = ["sample,condition,batch\n"]
    for j in range(8):
        group = "treated" if treated[j] else "control"
        sample = f"{group}{j % 4 + 1}"
        samples.append(f"{sample},{group},{'ab'[batch[j]]}\n")
        text = [f"{bins.index[i].replace(':E', ':')}\t{counts[i, j]}\n" for i in order]
        text += ["_ambiguous\t120\n", "_empty\t5310\n", "_lowaqual\t0\n", "_notaligned\t0\n"]
        Path("counts", f"{sample}.txt").write_text("".join(text), encoding="utf-8")
    Path("samples.csv").write_text("".join(samples), encoding="utf-8")


if __name__ == "__main__":
    main()
