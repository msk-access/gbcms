# Choose Your Mode

gbcms supports two sequencing contexts. Pick the one that matches your data — the rest of the setup follows from there.

```mermaid
flowchart TD
    Start(["What sequencing data?"]):::start

    Start -->|"cfDNA · IMPACT · WGS\nWES · Panel"| DNA(["gbcms dna"]):::dna
    Start -->|"STAR-aligned RNA-seq\ndUTP stranded"| RNA(["gbcms rna"]):::rna
    Start -->|"Unstranded RNA-seq\n(random orientation)"| RNAL(["gbcms rna\n--strandedness unstranded"]):::rnal

    classDef start fill:#9b59b6,color:#fff,stroke:#7d3c98,stroke-width:2px;
    classDef dna fill:#27ae60,color:#fff,stroke:#1e8449,stroke-width:2px;
    classDef rna fill:#3498db,color:#fff,stroke:#2471a3,stroke-width:2px;
    classDef rnal fill:#2471a3,color:#fff,stroke:#1a5276,stroke-width:2px;
```

=== "gbcms dna — DNA / cfDNA"

    **Use for:** cfDNA (MSK-ACCESS, IMPACT), WGS, WES, targeted gene panels

    **Key capabilities:**

    - Windowed indel detection with 3-layer safeguards (±5bp, adaptively extended in repeats)
    - Mutant Fragment Size Distribution (`--mfsd`) for short-fragment enrichment analysis
    - UMI-aware fragment deduplication (`--umi-tag`)
    - Multi-allelic sibling exclusion to prevent REF inflation at complex loci

    **Defaults:** MAPQ 20 · base quality 20 · duplicates filtered · PairHMM standard gap penalties

    → [Quick Start](quickstart.md) | [Full CLI Reference](../cli/dna.md)

=== "gbcms rna — RNA-seq"

    **Use for:** STAR-aligned RNA-seq (dUTP stranded or unstranded)

    **Key capabilities:**

    - `NH:i:1` rescue of uniquely aligned reads whose MAPQ falls below `--min-mapq`; MAPQ 1 default keeps STAR's two-to-four-locus primaries
    - dUTP strandedness filtering (`--strandedness unstranded` for unstranded libraries; `forward` for fr-secondstrand)
    - A-to-I RNA editing site flagging via REDIportal (`--rna-editing-db`)
    - Splice junction tracking (`rna_splice_spanning`)

    **Defaults:** MAPQ 1 · base quality 20 · secondary/supplementary/QC-failed reads filtered · PairHMM relaxed RT gap penalties

    → [Quick Start](quickstart.md) | [Full CLI Reference](../cli/rna.md)

---

## Prerequisites

| Requirement | DNA | RNA |
|:------------|:---:|:---:|
| Python 3.10+ | ✅ | ✅ |
| Coordinate-sorted BAM/CRAM with its own index (`.bai`/`.crai`) | ✅ | ✅ |
| Reference FASTA with `.fai` index | ✅ | ✅ |
| VCF or MAF with variant positions | ✅ | ✅ |
| STAR-aligned BAM (NH tag) | — | ✅ |
| GTF annotation (`--gtf`), the source of each variant's gene strand | — | Needed for strand-aware counting |
| REDIportal TABLE1 file | — | Optional |

!!! tip "BAM Index"
    If your BAM lacks an index: `samtools index sample.bam`

    The BAM/CRAM must be coordinate-sorted and indexed; gbcms detects disorder it reads but
    cannot prove order. A sample whose records it sees out of order fails with an error that
    names the file: `samtools sort -o sample.sorted.bam sample.bam`, then index the sorted file.

!!! tip "FASTA Index"
    If your FASTA lacks an index: `samtools faidx reference.fa`

---

## Related

- [Installation](installation.md) — Install via PyPI, Docker, or from source
- [Quick Start](quickstart.md) — Run your first counting job (DNA and RNA examples)
- [CLI Reference — DNA](../cli/dna.md) — Full option reference for `gbcms dna`
- [Nextflow Pipeline](../nextflow/index.md) — For processing many samples in parallel on HPC
