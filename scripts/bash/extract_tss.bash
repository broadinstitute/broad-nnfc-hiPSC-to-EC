cat genes.longest_tx.gtf \
| gawk -F'\t' 'BEGIN{OFS="\t"}
  $0 !~ /^#/ && $3=="transcript" {
    chr=$1; start=$4; end=$5; strand=$7; attrs=$9;

    # extract transcript_id, gene_id, gene_name from attributes
    tid="."; gid="."; gname=".";
    if (match(attrs,/transcript_id "([^"]+)"/,m)) tid=m[1];
    if (match(attrs,/gene_id "([^"]+)"/,m)) gid=m[1];
    if (match(attrs,/gene_name "([^"]+)"/,m)) gname=m[1];

    # TSS: + uses start, - uses end (GTF is 1-based)
    tss = (strand=="+") ? start : end;

    # BED start is 0-based; for a 1bp interval:
    bed_start = tss - 1;
    bed_end   = bed_start + 1;

    print chr, bed_start, bed_end, tid, ".", strand, gid, gname
  }' > longest_tx.tss.bed
