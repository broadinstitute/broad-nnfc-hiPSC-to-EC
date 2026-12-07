gawk -F'\t' 'BEGIN{OFS="\t"}
{
  if($0 ~ /^#/){print; next}
  a=$9
  if (match(a, /gene_name "([^"]+)"/, m)) {
    g=m[1]
    # add Name if not already present
    if (a !~ /Name "/) $9 = a " Name \"" g "\";"
  }
  print
}' genes.longest_tx.gtf > genes.longest_tx.name.gtf
