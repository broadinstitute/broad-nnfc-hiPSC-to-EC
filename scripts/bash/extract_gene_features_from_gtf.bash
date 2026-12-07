GTF=../../annotations/genes/gencode.v43.primary_assembly.annotation.gtf.gz

extract_pc_bed () {
  feat="$1"
  out="$2"
  gzip -dc "$GTF" | gawk -v FEAT="$feat" 'BEGIN{FS=OFS="\t"}
  $3==FEAT && $9 ~ /gene_type "protein_coding"/ {
    gene_id="NA"; gene_name="NA";

    if ($9 ~ /gene_id "/)   { tmp=$9; sub(/.*gene_id "/,"",tmp);   sub(/".*/,"",tmp); gene_id=tmp }
    if ($9 ~ /gene_name "/) { tmp=$9; sub(/.*gene_name "/,"",tmp); sub(/".*/,"",tmp); gene_name=tmp }

    print $1, $4-1, $5, gene_id "|" gene_name, ".", $7
  }' > "$out"
}

# gene spans (protein coding only)
gzip -dc "$GTF" | gawk 'BEGIN{FS=OFS="\t"}
$3=="gene" && $9 ~ /gene_type "protein_coding"/ {
  gene_id="NA"; gene_name="NA";
  if ($9 ~ /gene_id "/)   { tmp=$9; sub(/.*gene_id "/,"",tmp);   sub(/".*/,"",tmp); gene_id=tmp }
  if ($9 ~ /gene_name "/) { tmp=$9; sub(/.*gene_name "/,"",tmp); sub(/".*/,"",tmp); gene_name=tmp }
  print $1, $4-1, $5, gene_id "|" gene_name, ".", $7
}' > ../../annotations/genes/gencode.v43.pc.genes.bed

extract_pc_bed exon ../../annotations/genes/gencode.v43.pc.exons.bed
extract_pc_bed CDS  ../../annotations/genes/gencode.v43.pc.cds.bed
extract_pc_bed UTR  ../../annotations/genes/gencode.v43.pc.utr.bed
