# Score a single SNV

Run `score_variant.nf` with the annotation resources, containers, and rank models used by the WGS pipeline. The standalone workflow takes one GRCh38 SNV and requires no sample sheet or sequencing reads.

```bash
printf '11\t5227002\t.\tT\tA\t.\t.\t.\n' > snv.vcf
nextflow run score_variant.nf -c configs/nextflow.hopper.config -profile wgs \
    --variant snv.vcf --score_outdir snv-score
```

The Hopper configuration requires access to the cluster's annotation resources and Singularity containers. `genome_file` must point to the uncompressed GRCh38 FASTA and its adjacent `.fai` index.

To enter a GRCh38 coordinate directly, use `--coord CHROM:POS:REF:ALT` with a 1-based position and alleles on the forward strand. The workflow builds the VCF record and checks REF against the configured FASTA.

```bash
nextflow run score_variant.nf -c configs/nextflow.hopper.config -profile wgs \
    --coord 'chr11:5227002:T:A' --score_outdir coordinate-score
```

Use exactly one input option. `--variant` accepts a plain or gzip-compressed VCF containing exactly one record, or a headerless row with the eight tab-separated VCF columns. `--hgvs` resolves a genomic or transcript substitution before scoring.

```bash
nextflow run score_variant.nf -c configs/nextflow.hopper.config -profile wgs \
    --hgvs 'NM_000518.5:c.20A>T' --score_outdir hgvs-score
```

Genomic input can use the GRCh38 chromosome accession, for example `NC_000011.10:g.5227002T>A`. Transcript substitutions can use an Ensembl or RefSeq transcript ID with `c.` or `n.` coordinates. Quote the HGVS string so the shell treats `>` as part of the substitution. The resolved VEP output must contain exactly one biallelic SNV with a matching GRCh38 reference base.

HGVS resolution uses the configured VEP cache and requires the compute node to reach the Ensembl database. The subsequent annotation and scoring use the same steps as VCF input. [VEP HGVS input documentation](https://jun2026.archive.ensembl.org/info/docs/tools/vep/vep_formats.html#hgvs)

- Give a single A/C/G/T REF base and a different single A/C/G/T ALT base.
- The Python step rebuilds the record from its coordinates and alleles, generates a singleton pedigree, and discards input sample columns and existing annotations. The default genotype is `0/1` with unknown sex. Set `--query_genotype 1/1` for a homozygous alternate call and `--query_sex 1` or `2` for male or female, respectively.

The output directory contains `scored.vcf` with annotations and the Genmod `RankScore`, plus `score.tsv` with one row containing chromosome, position, end, alleles, and the numeric score. The default output directory is `variant-score`. Specify a different directory for each query whose results you want to keep.

The workflow evaluates the SNV with the configured singleton rank model (`rank_model_s`) using a synthetic sample. The score omits family context and read-based adjustments. Its value can differ from the full WGS pipeline's score for a patient call.

The standalone scorer declares the `Pathogenicity` INFO field required by Genmod. The standalone workflow omits HmtNote annotation, so this field contributes the model's missing-value score when no upstream annotation supplies a value.

To generate the annotation input VCF and pedigree on their own, run:

```bash
python3 bin/prepare_variant_query.py --variant snv.vcf \
    --reference /path/to/GRCh38.fa --output-dir prepared
```
